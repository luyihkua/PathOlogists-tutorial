function B = po_batch(Y, batch, condition, method, w, o)
%PO_BATCH  Batch effect correction of raw counts for samples with a known batch.
%   Three methods, all written here in MATLAB code; no R library is used.
%   'combat' (default): the algorithm of the function ComBat in sva (Johnson, Li,
%   Rabinovic 2007, Biostatistics 8:118), step by step after its source code
%     1. log2-CPM with TMM library sizes; zero counts are missing values
%     2. linear model per gene: batch + condition; values standardized with the pooled SD
%     3. mean and variance of every batch, shrunken by empirical Bayes: parametric (normal
%        and inverse gamma prior) or non-parametric priors from all genes
%     4. batch means and variances are removed, the values are scaled back and turned into
%        counts, so that normalization and up/down states work as before
%     o.Parametric (default true), o.MeanOnly (the spread is not adjusted), o.Reference
%     (name of a batch that stays as it is, '' = none), as in sva
%   'factors': one factor per gene and batch, estimated without the zeros
%     1. log2-CPM with TMM library sizes; zero counts are left out, as in the up/down model
%     2. weighted linear model per gene: batch + condition (the model of limma's
%        removeBatchEffect; Ritchie et al. 2015, Nucleic Acids Res 43:e47)
%     3. the batch effects are shrunken towards 0 by empirical Bayes: strongly if they
%        are uncertain, hardly if they are clear
%     4. every count is divided by the factor of its gene and batch, and rounded
%   'combat_seq': the published ComBat-seq method (Zhang, Parmigiani, Johnson 2020, NAR
%   Genom Bioinform 2:lqaa078)
%     1. dispersion of the counts within each batch (Cox-Reid adjusted profile
%        likelihood); one common value for a batch with too few samples
%     2. negative binomial model: log mean = library size + gene + batch + condition
%     3. batch-free mean (without the batch term) and dispersion (mean of the batches)
%     4. every count is replaced by the count with the same quantile in the
%        batch-free distribution
%     It also adjusts the spread, but can produce extreme values for genes that are off
%     in part of the samples.
%   In all methods, a count of 0 stays 0 and no other count becomes 0.  Genes for which batch
%   and condition cannot be told apart stay as they are.
%   Y      raw counts, genes x samples;  batch, condition: one name per sample
%          (condition {}: not in the model)
%   w      waitbar with Cancel (PO_WAITBAR) or []
%   B.Counts, B.Factor (batch effect, log2, genes x batches; NaN: not corrected),
%   B.Second (change of the spread, effect before shrinking, or dispersion), B.Keep, B.Levels, B.Method;
%   B is [] after Cancel
    if nargin < 3
        condition = {};
    end
    if nargin < 4 || isempty(method)
        method = 'combat';
    end
    if nargin < 5
        w = [];
    end
    if nargin < 6
        o = struct();
    end
    d = struct('Parametric',true, 'MeanOnly',false, 'Reference','');
    for n = fieldnames(o)'
        d.(n{1}) = o.(n{1});
    end
    o = d;
    if ~any(strcmp(method, {'combat','factors','combat_seq'}))
        error('po:input', 'Methods: combat, factors, combat_seq');
    end
    Y = double(Y);
    [X, lev, con] = po_batchdesign(batch, condition);  %#ok<ASGLU>
    m = numel(lev);
    [q, bi] = ismember(batch(:)', lev);  %#ok<ASGLU>
    ci = ones(1,size(Y,2));
    if ~isempty(condition)
        [q, ci] = ismember(condition(:)', con);  %#ok<ASGLU>
    end
    nc = max(ci);
    if strcmp(method,'factors')
        B = factors(Y, bi, ci, lev);
        return;
    elseif strcmp(method,'combat')
        B = combat(Y, bi, ci, lev, o, w);
        return;
    end
    keep = true(size(Y,1),1);
    for b = 1:m
        keep = keep & any(Y(:,bi == b) > 0, 2);
    end
    Z = Y(keep,:);
    n = size(Z,1);
    if n == 0
        error('po:input', 'No gene has reads in every batch.');
    end
    D = zeros(n,m);
    lib = sum(Z,1);
    B = [];
    if stopped(w, .02)
        return;
    end
    for b = 1:m
        k = bi == b;
        full_ = sum(k) > nc && numel(unique(ci(k))) == nc;
        g = ones(1,sum(k));
        if full_
            g = ci(k);
        end
        D(:,b) = dispersions(Z(:,k), lib(k), g, full_);
        if stopped(w, .02+.6*b/m)
            return;
        end
    end
    phi = D(:,bi);
    [q, mu] = fit_nb(Z, X, log(lib), phi);  %#ok<ASGLU>
    if stopped(w, .72)
        return;
    end
    % a trace of reads keeps the batch terms finite
    tiny = 1e-4*lib/mean(lib);
    beta = fit_nb(bsxfun(@plus,Z,tiny), X, log(lib+2*tiny), phi);
    if stopped(w, .82)
        return;
    end
    share = accumarray(bi(:),1)/numel(bi);
    G = beta(:,1:m);
    G = bsxfun(@minus, G, G*share);
    shift = exp(-G(:,bi));
    free = mu.*shift;
    q = repmat(mean(D,2), 1, size(Z,2));
    k = find(Z > 1);
    p = nb_cdf(Z(k)-1, mu(k), phi(k));
    j = k(p <= 1-1e-4);
    p = p(p <= 1-1e-4);
    out = Z;
    out(j) = 1+nb_quantile(p, free(j), q(j), Z(j).*shift(j));
    stopped(w, 1);
    R = Y;
    R(keep,:) = out;
    F = NaN(size(Y,1),m);
    F(keep,:) = G/log(2);
    P = NaN(size(Y,1),m);
    P(keep,:) = D;
    B = struct('Counts',R, 'Factor',F, 'Second',P, 'Keep',keep, 'Levels',{lev}, 'Method',method);
end

% ------------------------------------------------------------------- ComBat
function B = combat(Y, bi, ci, lev, o, w)
    % ComBat on the log2-CPM values; zero counts are missing values.
    N = po_normcounts(Y);
    on = Y > 0;
    eff = N.Library.*N.Factors;
    ref = 0;
    B = [];
    if ~isempty(o.Reference)
        ref = find(strcmp(lev, o.Reference), 1);
        if isempty(ref)
            error('po:input', 'No batch %s. Batches: %s', o.Reference, ...
                strjoin(reshape(lev,1,[]), ', '));
        end
    end
    [X, g, d, sd, keep] = combat_log(N.LogCPM, on, bi, ci, o, ref, w);
    if isempty(X)
        return;
    end
    Z = Y;
    e = repmat(reshape(eff,1,[]), sum(keep), 1);
    R = max(1, floor(2.^min(X(keep,:),60).*(e+1)/1e6));
    R(~on(keep,:)) = 0;
    Z(keep,:) = R;
    m = numel(lev);
    F = NaN(size(Y,1),m);
    D = F;
    F(keep,:) = g.*repmat(sd(keep),1,m);
    D(keep,:) = sqrt(d);
    B = struct('Counts',Z, 'Factor',F, 'Second',D, 'Keep',keep, 'Levels',{lev}, 'Method','combat');
    stopped(w, 1);
end

function [out, gs, ds, sd, keep] = combat_log(E, on, bi, ci, o, ref, w)
    % The function ComBat of sva: E log expression, on marks the values that are present.
    % Returns the corrected matrix, batch means and variances (standardized scale, after
    % shrinking), the pooled SD and the genes that were corrected; [] after Cancel.
    m = max(bi);
    nc = max(ci);
    ns = numel(bi);
    G = size(E,1);
    E(~on) = 0;
    I = double(repmat(bi(:),1,m) == repmat(1:m,ns,1));
    if ref > 0
        I(:,ref) = 1;
    end
    n = zeros(G,m);
    cell_ = false(G,m*nc);
    flat = false(G,1);
    H = E;
    H(~on) = -Inf;
    L = E;
    L(~on) = Inf;
    % no variance within a batch: not adjusted, as in sva
    for b = 1:m
        k = bi == b;
        n(:,b) = sum(on(:,k),2);
        flat = flat | ~(max(H(:,k),[],2)-min(L(:,k),[],2) > 0);
        for c = 1:nc
            cell_(:,(b-1)*nc+c) = any(on(:,k & ci == c),2);
        end
    end
    share = accumarray(bi(:),1)/ns;
    M = zeros(G,ns);
    sd = ones(G,1);
    keep = false(G,1);
    q = on(~flat,:);
    full_ = all(q(:));
    [u, q, at] = unique(cell_, 'rows');  %#ok<ASGLU>
    for p = 1:size(u,1)
        % genes with values in the same batches and conditions
        T = reshape(u(p,:), nc, m)';
        c = find(any(T,1));
        X = [I, double(repmat(ci(:),1,numel(c)-1) == repmat(c(2:end),ns,1))];
        r = size(X,2);
        k = find(at == p & all(n >= 2,2) & ~flat & sum(n,2) > r);
        if isempty(k) || ~connected(T)
            continue;
        end
        v = double(on(k,:));
        A = zeros(numel(k),r,r);
        for i = 1:r
            for j = 1:r
                A(:,i,j) = v*(X(:,i).*X(:,j));
            end
        end
        beta = solve_all(A, E(k,:)*X);
        R = v.*(E(k,:)-beta*X');
        j = true(1,ns);
        if ref > 0
            j = bi == ref;
        end
        R = R(:,j);
        v = v(:,j);
        a = sum(v,2);
        if full_
            s = sum(R.^2,2)./a;
        else
            s = sum(v.*(R-repmat(sum(R,2)./a,1,size(R,2))).^2,2)./(a-1);
        end
        if ref > 0
            g = beta(:,ref);
        else
            g = beta(:,1:m)*share;
        end
        M(k,:) = repmat(g,1,ns)+beta(:,m+1:end)*X(:,m+1:end)';
        j = s > 1e-12;
        sd(k(j)) = sqrt(s(j));
        keep(k(j)) = true;
    end
    if sum(keep) < 10
        error('po:input', 'Fewer than 10 genes have enough reads in every batch.');
    end
    v = on(keep,:);
    K = sum(keep);
    Z = (E(keep,:)-M(keep,:))./repmat(sd(keep),1,ns);
    Z(~v) = 0;
    nk = n(keep,:);
    g = zeros(K,m);
    d = ones(K,m);
    for b = 1:m
        k = bi == b;
        g(:,b) = sum(Z(:,k),2)./nk(:,b);
        if ~o.MeanOnly
            d(:,b) = sum(v(:,k).*(Z(:,k)-repmat(g(:,b),1,sum(k))).^2,2)./(nk(:,b)-1);
        end
    end
    % the other batches as differences from the reference batch
    if ref > 0
        a = g(:,ref);
        for b = [1:ref-1 ref+1:m]
            g(:,b) = g(:,b)-a;
        end
    end
    gs = zeros(K,m);
    ds = ones(K,m);
    out = [];
    for b = 1:m
        if b == ref
            continue;
        end
        k = bi == b;
        if ~o.Parametric
            [gs(:,b), ds(:,b), ok] = eb_nonparametric(Z(:,k), v(:,k), g(:,b), d(:,b), w, ...
                (b-1)/m, 1/m);
            if ~ok
                return;
            end
        elseif o.MeanOnly
            t = var(g(:,b));
            gs(:,b) = (t*g(:,b)+mean(g(:,b)))/(t+1);
        else
            [gs(:,b), ds(:,b)] = eb_parametric(Z(:,k), v(:,k), g(:,b), d(:,b));
        end
    end
    out = E;
    out(keep,:) = (Z-gs(:,bi))./sqrt(ds(:,bi)).*repmat(sd(keep),1,ns)+M(keep,:);
    if ref > 0
        out(:,bi == ref) = E(:,bi == ref);
    end
end

function [u, v] = eb_parametric(Z, on, g, d)
    % One batch: batch means g and variances d get a normal and an inverse gamma prior
    % estimated from all genes (aprior, bprior, postmean, postvar and it.sol of sva).
    m = mean(g);
    t = var(g);
    e = mean(d);
    s = var(d);
    a = (2*s+e^2)/s;
    b = (e*s+e^3)/s;
    n = sum(on,2);
    u = g;
    v = d;
    c = size(Z,2);
    for i = 1:10000
        x = (t*n.*g+v*m)./(t*n+v);
        y = (.5*sum(on.*(Z-repmat(x,1,c)).^2,2)+b)./(n/2+a-1);
        change = max(max(abs(x-u)./u), max(abs(y-v)./v));
        u = x;
        v = y;
        if change <= 1e-4
            break;
        end
    end
end

function [u, v, ok] = eb_nonparametric(Z, on, g, d, w, from, part)
    % One batch: the prior is the set of means and variances of all other genes, weighted by
    % how well they fit the values of a gene (int.eprior of sva).  The weights are scaled by
    % the largest one, so they cannot all become 0 with many samples.
    n = sum(on,2);
    s1 = sum(on.*Z,2);
    s2 = sum(on.*Z.^2,2);
    K = numel(g);
    u = zeros(K,1);
    v = u;
    % a variance of 0 has no weight, as in sva
    off = d < 1e-12;
    e = d;
    e(off) = 1;
    ok = true;
    for i = 1:500:K
        k = i:min(i+499,K);
        q = numel(k);
        L = -.5*(n(k)*log(e)'+(repmat(s2(k),1,K)-2*s1(k)*g'+n(k)*(g.^2)')./repmat(e',q,1));
        L(:,off) = -Inf;
        L(sub2ind([q K], 1:q, k)) = -Inf;
        L = exp(L-repmat(max(L,[],2),1,K));
        a = sum(L,2);
        u(k) = L*g./a;
        v(k) = L*d./a;
        if stopped(w, from+part*k(end)/K)
            ok = false;
            return;
        end
    end
end

% ------------------------------------------------- factors, zeros left out
function B = factors(Y, bi, ci, lev)
    m = max(bi);
    nc = max(ci);
    N = po_normcounts(Y);
    E = N.LogCPM;
    on = Y > 0;
    W = zeros(size(Y));
    % precision: counting noise plus a biological variance of 0.15
    W(on) = 1./(1./Y(on)+.15);
    G = size(Y,1);
    n = zeros(G,m);
    cell_ = false(G,m*nc);
    for b = 1:m
        n(:,b) = sum(on(:,bi == b),2);
        for c = 1:nc
            cell_(:,(b-1)*nc+c) = any(on(:,bi == b & ci == c),2);
        end
    end
    share = accumarray(bi(:),1)/numel(bi);
    K = eye(m)-repmat(share',m,1);
    raw = NaN(G,m);
    V = raw;
    s2 = zeros(G,1);
    df = s2;
    [u, q, at] = unique(cell_, 'rows');  %#ok<ASGLU>
    for p = 1:size(u,1)
        % genes with reads in the same batches and conditions
        T = reshape(u(p,:), nc, m)';
        k = find(at == p & all(n >= 2,2));
        if isempty(k) || ~connected(T)
            continue;
        end
        c = find(any(T,1));
        X = double([repmat(bi(:),1,m) == repmat(1:m,numel(bi),1), ...
            repmat(ci(:),1,numel(c)-1) == repmat(c(2:end),numel(ci),1)]);
        r = size(X,2);
        A = zeros(numel(k),r,r);
        w = W(k,:);
        for i = 1:r
            for j = 1:r
                A(:,i,j) = w*(X(:,i).*X(:,j));
            end
        end
        beta = solve_all(A, (w.*E(k,:))*X);
        df(k) = max(sum(n(k,:),2)-r, 0);
        s2(k) = sum(w.*(E(k,:)-beta*X').^2,2)./max(df(k),1);
        raw(k,:) = beta(:,1:m)*K';
        for b = 1:m
            f = repmat([K(b,:) zeros(1,r-m)], numel(k), 1);
            V(k,b) = sum(f.*solve_all(A, f), 2);
        end
    end
    keep = isfinite(raw(:,1));
    if sum(keep) < 10
        error('po:input', 'Fewer than 10 genes have enough reads in every batch.');
    end
    g = keep & df >= 3;
    if ~any(g)
        g = keep;
    end
    s0 = median(s2(g));
    V = V.*repmat((df.*s2+4*s0)./(df+4),1,m);
    F = NaN(G,m);
    for b = 1:m
        F(keep,b) = shrink(raw(keep,b), V(keep,b));
    end
    Z = Y;
    R = max(1, floor(Y(keep,:).*2.^(-F(keep,bi))+.5));
    R(~on(keep,:)) = 0;
    Z(keep,:) = R;
    B = struct('Counts',Z, 'Factor',F, 'Second',raw, 'Keep',keep, 'Levels',{lev}, 'Method', ...
        'factors');
end

function tf = connected(T)
    % Can the batches be compared?  T: batches x conditions, true where a gene has reads.
    % Yes if every batch is linked to every other one through shared conditions.
    seen = false(size(T,1),1);
    seen(1) = true;
    for i = 1:size(T,1)
        seen = seen | any(T(:, any(T(seen,:),1)), 2);
    end
    tf = all(seen);
end

function g = shrink(g, v)
    % Empirical Bayes for one batch: effects g with variance v get a normal prior; its mean
    % and variance come from all genes.  The common shift of all genes is a matter of the
    % library size and is left to the normalization.
    a = median(g);
    t = max(var(g,1)-median(v), 1e-3);
    for i = 1:50
        w = 1./(v+t);
        a = sum(w.*g)/sum(w);
        t = max(sum(w.^2.*((g-a).^2-v))/sum(w.^2), 1e-4);
    end
    g = (g-a).*t./(v+t);
end

function tf = stopped(w, v)
    tf = ~isempty(w) && ishghandle(w) && ~po_progress(w, v);
end

% ----------------------------------------------------------------- dispersion
function A = group_means(Y, lib, g, phi, A)
    % Negative binomial means (log rates) when every sample belongs to one group.
    new = isempty(A);
    if new
        A = -Inf(size(Y,1), max(g));
    end
    for j = 1:max(g)
        k = g == j;
        y = Y(:,k);
        n = lib(k);
        s = sum(y,2);
        on = find(s > 0);
        if new
            a = log(s(on)/sum(n));
        else
            a = A(on,j);
        end
        act = (1:numel(on))';
        for t = 1:60
            i = on(act);
            m = exp(a(act))*n;
            f = repmat(phi(i),1,numel(n));
            d = 1+f.*m;
            step = sum((y(i,:)-m)./d,2)./sum(m./d,2);
            step = min(max(step,-2),2);
            a(act) = a(act)+step;
            act = act(abs(step) > 1e-9);
            if isempty(act)
                break;
            end
        end
        A(on,j) = a;
    end
end

function [l, A] = profile(Y, lib, g, phi, A)
    % Cox-Reid adjusted profile log likelihood of the dispersion, one value per gene.
    A = group_means(Y, lib, g, phi, A);
    m = bsxfun(@times, exp(A(:,g)), lib);
    f = repmat(phi,1,numel(g));
    r = 1./f;
    q = f.*m;
    u = zeros(size(Y));
    k = Y > 0;
    u(k) = Y(k).*(log(q(k))-log1p(q(k)));
    l = sum(gammaln(Y+r)-gammaln(r)-r.*log1p(q)+u, 2);
    v = m./(1+q);
    for j = 1:max(g)
        l = l-log(max(sum(v(:,g == j),2), 1e-10))/2;
    end
end

function x = centered(f, x, h, lo, hi)
    % Refine a maximum: the point with equal values h to the left and to the right.
    % Unlike a comparison of nearly equal values, this does not depend on rounding.
    for t = 1:4
        u = f(x-h);
        v = f(x);
        w = f(x+h);
        c = u-2*v+w;
        k = c < 0;
        d = zeros(size(x));
        d(k) = min(max(h/2*(u(k)-w(k))./c(k), -h), h);
        x = min(max(x+d, lo), hi);
    end
end

function [out, common] = dispersions(Y, lib, g, each)
    % Dispersion of every gene in one batch.  The common value of the batch is used for
    % genes with fewer than 5 reads, and for all genes if each is false.
    k = sum(Y,2) >= 5;
    Z = Y(k,:);
    one = ones(size(Z,1),1);
    G = (sqrt(5)-1)/2;
    a = 1e-3;
    b = 4^.25;
    A = [];
    c = b-G*(b-a);
    d = a+G*(b-a);
    [l, A] = profile(Z, lib, g, one*c^4, A);
    fc = sum(l);
    [l, A] = profile(Z, lib, g, one*d^4, A);
    fd = sum(l);
    while b-a > 1e-4
        if fc > fd
            b = d;
            d = c;
            fd = fc;
            c = b-G*(b-a);
            [l, A] = profile(Z, lib, g, one*c^4, A);
            fc = sum(l);
        else
            a = c;
            c = d;
            fc = fd;
            d = a+G*(b-a);
            [l, A] = profile(Z, lib, g, one*d^4, A);
            fd = sum(l);
        end
    end
    common = centered(@(x) sum(profile(Z, lib, g, one*x^4, A)), (a+b)/2, .01, .012, 4^.25)^4;
    out = common*ones(size(Y,1),1);
    if ~each || isempty(Z)
        return;
    end
    grid = linspace(-6,6,11)';
    L = zeros(size(Z,1),11);
    A = [];
    for i = 1:11
        [L(:,i), A] = profile(Z, lib, g, one*common*2^grid(i), A);
    end
    [top, j] = max(L,[],2);
    a = grid(max(j-1,1));
    b = grid(min(j+1,11));
    lo = a;
    hi = b;
    % golden section between the neighbors of the best grid point
    f = @(x) profile(Z, lib, g, common*2.^x, A);
    c = b-G*(b-a);
    d = a+G*(b-a);
    fc = f(c);
    fd = f(d);
    for t = 1:12
        s = fc > fd;
        e = ~s;
        b(s) = d(s);
        a(e) = c(e);
        x = a+G*(b-a);
        y = b-G*(b-a);
        x(s) = y(s);
        v = f(x);
        c2 = d;
        f2 = fd;
        d2 = c;
        g2 = fc;
        d2(e) = x(e);
        g2(e) = v(e);
        c2(s) = x(s);
        f2(s) = v(s);
        c = c2;
        d = d2;
        fc = f2;
        fd = g2;
    end
    x = centered(f, (a+b)/2, .05, lo, hi);
    s = top > f(x);
    y = grid(j);
    x(s) = y(s);
    out(k) = common*2.^x;
end

% ---------------------------------------------------------------- regression
function [beta, mu] = fit_nb(Y, X, offset, phi)
    % Negative binomial regression of all genes at once (Fisher scoring, step halving).
    n = size(Y,1);
    O = repmat(offset, n, 1);
    beta = (X\(log(Y+.5)-O)')';
    [mu, ll] = value(Y, O, phi, X, beta);
    act = (1:n)';
    p = size(X,2);
    for t = 1:200
        m = mu(act,:);
        d = 1+phi(act,:).*m;
        U = ((Y(act,:)-m)./d)*X;
        v = m./d;
        I = zeros(numel(act),p,p);
        for i = 1:p
            for j = i:p
                I(:,i,j) = v*(X(:,i).*X(:,j));
                I(:,j,i) = I(:,i,j);
            end
            I(:,i,i) = I(:,i,i)*(1+1e-10)+1e-12;
        end
        S = solve_all(I, U);
        big = max(abs(S),[],2);
        S = bsxfun(@times, S, min(1, 3./max(big,1e-300)));
        h = ones(numel(act),1);
        todo = (1:numel(act))';
        old = ll(act);
        for s = 1:30
            i = act(todo);
            b = beta(i,:)+bsxfun(@times, S(todo,:), h(todo));
            [m, l] = value(Y(i,:), O(i,:), phi(i,:), X, b);
            ok = l >= old(todo)-1e-9*(1+abs(old(todo)));
            beta(i(ok),:) = b(ok,:);
            mu(i(ok),:) = m(ok,:);
            ll(i(ok)) = l(ok);
            todo = todo(~ok);
            if isempty(todo)
                break;
            end
            h(todo) = h(todo)/2;
        end
        gain = ll(act)-old;
        act = act(gain > 1e-9*(1+abs(old)) | (max(abs(S),[], ...
            2) > 1e-8 & (gain > 1e-12*(1+abs(old)) | max(abs(S),[],2) < .01)));
        if isempty(act)
            break;
        end
    end
end

function [m, l] = value(Y, O, phi, X, b)
    m = exp(min(max(b*X'+O,-60),60));
    q = phi.*m;
    l = sum(Y.*(log(m)-log1p(q))-log1p(q)./phi, 2);
end

function x = solve_all(A, b)
    % Many small systems at once: A genes x p x p (symmetric, positive), b genes x p.
    p = size(b,2);
    x = b;
    for i = 1:p-1
        for j = i+1:p
            f = A(:,j,i)./A(:,i,i);
            for k = i+1:p
                A(:,j,k) = A(:,j,k)-f.*A(:,i,k);
            end
            x(:,j) = x(:,j)-f.*x(:,i);
        end
    end
    for i = p:-1:1
        for k = i+1:p
            x(:,i) = x(:,i)-A(:,i,k).*x(:,k);
        end
        x(:,i) = x(:,i)./A(:,i,i);
    end
end

% ----------------------------------------------------------------- quantiles
function F = nb_cdf(k, mu, phi)
    % P(count <= k)
    r = 1./phi;
    F = zeros(size(k));
    i = k >= 0;
    if any(i)
        F(i) = betainc(r(i)./(r(i)+mu(i)), r(i), k(i)+1);
    end
end

function hi = nb_quantile(p, mu, phi, start)
    % Smallest count k with P(count <= k) >= p, searched from a starting value.
    p = p*(1-1e-12);
    lo = -ones(size(p));
    hi = Inf(size(p));
    k = max(floor(start),0);
    act = (1:numel(p))';
    r = 1./phi;
    for step = 0:199
        x = k(act);
        m = mu(act);
        z = r(act);
        F = nb_cdf(x, m, phi(act));
        ok = F >= p(act);
        hi(act(ok)) = x(ok);
        lo(act(~ok)) = x(~ok);
        s = hi(act)-lo(act) > 1;
        act = act(s);
        if isempty(act)
            break;
        end
        x = x(s);
        m = m(s);
        z = z(s);
        F = F(s);
        f = exp(gammaln(x+z)-gammaln(z)-gammaln(x+1)+z.*log(z./(z+m))+x.*log(m./(z+m)));
        d = min(max((p(act)-F)./max(f,1e-300), -.5*x-5), x+5);
        i = d > 0;
        d(i) = ceil(d(i));
        d(~i) = floor(d(~i));
        new = x+d;
        a = lo(act);
        b = hi(act);
        bad = new <= a | new >= b;
        mid = floor((a+b)/2);
        mid(isinf(b)) = 2*a(isinf(b))+2;
        near = b-1;
        i = p(act) > F | isinf(b);
        near(i) = a(i)+1;
        if mod(step,2) == 0
            mid = near;
        end
        new(bad) = mid(bad);
        k(act) = new;
    end
end
