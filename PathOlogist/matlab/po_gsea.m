function G = po_gsea(stat, genes, names, sets, opt, w)
%PO_GSEA  Gene set enrichment analysis (GSEA) of a ranked gene list.
%   The algorithm and the workflow are those of clusterProfiler, which uses the
%   multilevel method of Korotkevich et al. 2021 (fgsea); written here in MATLAB
%   code, no R library is used:
%     1. the statistic is scaled to whole numbers; the enrichment score (ES) is
%        the largest deviation of the running sum (exponent 1)
%     2. 1,000 random gene sets per set size: normalized score (NES), first p value
%     3. small p values are refined by adaptive multilevel splitting, to 1e-10
%     4. Benjamini-Hochberg adjusted p, q value, leading edge
%   stat   one value per gene;  genes: gene IDs (numbers or text)
%   sets   cell array with the gene IDs of every set
%   opt    MinSize (10), MaxSize (500), Seed (0), Workers ([])
%   w      waitbar of PO_WAITBAR or [];  G is [] if Cancel was pressed
%   Random numbers are drawn in the same order as in gsea.py: the same seed gives
%   the same p values.  Every set size has its own stream, so the result does not
%   depend on the number of workers.
    o = struct('MinSize',10, 'MaxSize',500, 'Seed',0, 'Workers',[], 'Eps',1e-10);
    if nargin < 6
        w = [];
    end
    if nargin > 4 && ~isempty(opt)
        f = fieldnames(opt);
        for k = 1:numel(f)
            o.(f{k}) = opt.(f{k});
        end
    end
    stat = stat(:);
    genes = genes(:);
    k = find(isfinite(stat));
    [v, i] = sort(-stat(k));
    v = -v;
    i = k(i);
    genes = genes(i);
    n = numel(v);
    if n < 20 || ~any(v)
        error('The ranked gene list is too short, or all values are 0.');
    end
    a = abs(v);
    c = 2^30/sum(a);
    if c >= 1
        c = floor(c);
    end
    r = round(a*c);
    m = numel(sets);
    A = cell(m,1);
    P = cell(m,1);
    for j = 1:m
        A{j} = reshape(sets{j}, [], 1);
    end
    sz = cellfun(@numel, A);
    [tf, at] = ismember(vertcat(A{:}), genes);
    e = [0; cumsum(sz)];
    for j = 1:m
        q = at(e(j)+1:e(j+1));
        P{j} = unique(q(tf(e(j)+1:e(j+1))));
    end
    sz = cellfun(@numel, P);
    keep = find(sz >= o.MinSize & sz <= o.MaxSize & sz < n);
    if isempty(keep)
        error('No gene set has between %d and %d genes in the ranked list. Check that the gene IDs of the sets match.', ...
            o.MinSize, o.MaxSize);
    end
    P = P(keep);
    names = names(keep);
    names = names(:);
    sz = sz(keep);
    m = numel(P);
    es = zeros(m,1);
    for j = 1:m
        es(j) = score(P{j}, r, n);
    end
    u = flipud(unique(sz));
    nu = numel(u);
    nes = NaN(m,1);
    p = nes;
    I = cell(1,nu);
    S = cell(1,nu);
    Q = cell(1,nu);
    for j = 1:nu
        I{j} = find(sz == u(j));
        S{j} = es(I{j});
    end
    np = po_parallel(o.Workers);
    step = max(8, 4*np);
    for s = 1:step:nu
        k = s:min(s+step-1,nu);
        nb = numel(k);
        Uk = u(k);
        Sk = S(k);
        Qk = cell(1,nb);
        seed = o.Seed;
        ep = o.Eps;
        parfor (j = 1:nb, np*(np > 1))
            Qk{j} = size_group(r, Uk(j), Sk{j}, seed, ep);
        end
        Q(k) = Qk;
        if ~po_progress(w, k(end)/nu)
            G = [];
            return;
        end
    end
    for j = 1:nu
        nes(I{j}) = Q{j}(:,1);
        p(I{j}) = Q{j}(:,2);
    end
    ok = isfinite(p);
    lost = sum(~ok);
    P = P(ok);
    names = names(ok);
    sz = sz(ok);
    es = es(ok);
    nes = nes(ok);
    p = p(ok);
    m = numel(p);
    rk = zeros(m,1);
    cnt = rk;
    core = cell(m,1);
    lead = cell(m,1);
    for j = 1:m
        % leading edge: genes before (after) the peak of the running sum
        x = P{j};
        k = sz(j);
        y = a(x)/sum(a(x));
        h = cumsum(y);
        d = (x-(1:k)')/(n-k);
        if nes(j) > 0
            [q, i] = max(h-d);  %#ok<ASGLU>
            rk(j) = x(i);
            core{j} = x(1:i);
        else
            [q, i] = min(h-y-d);  %#ok<ASGLU>
            rk(j) = n-x(i)+2;
            core{j} = x(i:end);
        end
        cnt(j) = numel(core{j});
        t = cnt(j)/k;
        l = rk(j)/n;
        lead{j} = sprintf('tags=%d%%, list=%d%%, signal=%d%%', even(100*t), even(100*l), ...
            even(100*t*(1-l)*n/(n-k)));
    end
    [q, i] = sort(-p);
    q = -q;
    b = min(1, cummin(q.*(m./(m:-1:1)')));
    adj = p;
    adj(i) = b;
    pi0 = min(1, mean(p >= .05)/.95);
    qv = NaN(m,1);
    if pi0 > 0
        qv(i) = pi0*b;
    end
    [q, i] = sortrows([-abs(nes) p]);  %#ok<ASGLU>
    G = struct('Names',{names(i)}, 'Cols', ...
        {{'setSize','enrichmentScore','NES','pvalue','p.adjust','qvalue','rank','Count', ...
        'GeneRatio'}}, 'Values', ...
        [sz(i) es(i) nes(i) p(i) adj(i) qv(i) rk(i) cnt(i) cnt(i)./sz(i)], 'Leading',{lead(i)}, ...
        'Core',{core(i)}, 'Members',{P(i)}, 'Stats',v, 'Genes',{genes}, 'NotEstimable',lost);
end

function out = size_group(r, k, es, seed, ep)
    % All gene sets of one size: [NES, p value] for each observed score.
    n = numel(r);
    R = po_rand(mod(seed*1009+k, 2^32-1));
    SI = 1000;
    null = scores(draw(R,n,k,SI), r, n);
    up = null >= 0;
    nu = sum(up);
    nd = SI-nu;
    mu = mean(null(up));
    md = mean(null(~up));
    m = numel(es);
    out = NaN(m,2);
    todo = false(m,1);
    den = NaN(m,1);
    for j = 1:m
        s = es(j);
        ge = sum(null >= s);
        le = sum(null <= s);
        if s >= 0
            side = nu;
        else
            side = nd;
        end
        if s > 0
            more = ge;
        else
            more = le;
        end
        if side < .01*SI
            continue;
        end
        if s > 0
            out(j,1) = s/mu;
        else
            out(j,1) = s/abs(md);
        end
        out(j,2) = min((1+le)/(1+nd), (1+ge)/(1+nu));
        todo(j) = multi_error((more+1)/(SI+1)) < simple_error(more, SI);
        den(j) = (side+1)/(SI+1);
    end
    for sgn = [1 -1]
        w = find(todo & (es >= 0) == (sgn > 0));
        if isempty(w)
            continue;
        end
        q = r;
        if sgn < 0
            q = flipud(r);
        end
        L = ruler(q, k, R, max(abs(es(w))), ep);
        for j = w'
            t = level_p(L, abs(es(j)));
            if ~isnan(t)
                t = max(ep, min(1, t/den(j)));
            end
            out(j,2) = t;
        end
    end
end

function X = draw(R, n, k, m)
    % m random sets (columns) of k different positions out of n, sorted.
    X = sort(floor(R(k,m)*n)+1, 1);
    while true
        d = [false(1,m); X(2:end,:) == X(1:end-1,:)];
        c = sum(d(:));
        if c == 0
            return;
        end
        % repeated positions are drawn again
        X(d) = floor(R(c,1)*n)+1;
        X = sort(X, 1);
    end
end

function s = score(x, r, n)
    s = scores(x(:), r, n);
end

function s = scores(X, r, n)
    % Enrichment score of every column: largest deviation of the running sum from 0.
    k = size(X,1);
    q = reshape(r(X), size(X));
    w = cumsum(q,1);
    t = max(w(end,:),1);
    h = bsxfun(@rdivide, w, t);
    d = bsxfun(@minus, X, (1:k)')/(n-k);
    a = max(max(h-d,[],1),0);
    b = min(min(h-bsxfun(@rdivide,q,t)-d,[],1),0);
    s = a;
    j = a < -b;
    s(j) = b(j);
    s = s';
end

function s = positive(X, r, n, k)
    w = cumsum(reshape(r(X), size(X)),1);
    s = max(max(bsxfun(@rdivide, w, max(w(end,:),1)) - bsxfun(@minus, X, (1:k)')/(n-k),[],1),0)';
end

function L = ruler(r, k, R, target, ep)
    % Adaptive multilevel splitting: random sets with higher and higher scores.
    n = numel(r);
    S = 101;
    key = floor(R(n,1)*2^32);
    X = draw(R,n,k,S);
    L = struct('Bound',{}, 'Low',{}, 'High',{});
    [X, L, ok] = split(X, r, n, k, key, R, L);
    if ~ok
        L = [];
        return;
    end
    lp = 0;
    steps = max(1, floor(k*.1));
    need = S*k;
    while L(end).Bound(1) < target
        lp = lp+psi(size(L(end).High,1)+1)-psi(S+1);
        if lp < log(ep)
            return;
        end
        b = L(end).Bound;
        H = sum(reshape(key(X),size(X)),1)';
        moved = 0;
        rounds = 0;
        while moved < need
            for q = 1:steps
                [X, H, c] = move(X, H, r, n, k, key, b, R, S);
                moved = moved+c;
            end
            rounds = rounds+1;
        end
        for q = 1:rounds*steps
            [X, H] = move(X, H, r, n, k, key, b, R, S);
        end
        [X, L, ok] = split(X, r, n, k, key, R, L);
        if ~ok
            L = [];
            return;
        end
    end
end

function [X, H, c] = move(X, H, r, n, k, key, b, R, S)
    % Replace one gene per set; keep the change if the score stays above the bound.
    u = R(S,2);
    i = floor(u(:,1)*k)+1;
    new = floor(u(:,2)*n)+1;
    at = i+k*(0:S-1)';
    old = X(at);
    there = any(bsxfun(@eq, X, new'),1)';
    Q = X;
    t = ~there;
    Q(at(t)) = new(t);
    Q = sort(Q,1);
    e = positive(Q, r, n, k);
    g = H-key(old)+key(new);
    ok = t & (e > b(1) | (e == b(1) & g > b(2)));
    X(:,ok) = Q(:,ok);
    H(ok) = g(ok);
    c = sum(ok)+sum(there & new == old);
end

function [X, L, ok] = split(X, r, n, k, key, R, L)
    % The upper half of the sets survives; the lower half is replaced by copies.
    S = size(X,2);
    e = positive(X, r, n, k);
    h = sum(reshape(key(X),size(X)),1)';
    pos = scores(X, r, n) >= 0;
    [q, o] = sortrows([e h]);
    e = q(:,1);
    h = q(:,2);
    pos = pos(o);
    c = floor(S/2)+1;
    s = find(e > e(c) | (e == e(c) & h >= h(c)), 1)-1;
    if s == 0
        while s < S && e(s+1) == e(1) && h(s+1) == h(1)
            s = s+1;
        end
    end
    ok = s < S;
    if ~ok
        return;
    end
    z = numel(L)+1;
    L(z).Bound = [e(s) h(s)];
    L(z).Low = [e(1:s) pos(1:s)];
    L(z).High = [e(s+1:S) pos(s+1:S)];
    j = floor(R(s,1)*(S-s))+s+1;
    X = X(:,o([j; (s+1:S)']));
end

function p = level_p(L, es)
    if isempty(L)
        p = NaN;
        return;
    end
    lp = 0;
    S = 101;
    for z = 1:numel(L)
        if es <= L(z).Bound(1)
            c = sum(L(z).High(:,2)) + sum(L(z).Low(:,2) & L(z).Low(:,1) >= es);
            p = exp(lp+psi(max(c,1))-psi(S+1));
            return;
        end
        lp = lp+psi(size(L(z).High,1)+1)-psi(S+1);
    end
    h = L(end).High;
    c = sum(h(:,2) & h(:,1) >= es);
    p = exp(lp+psi(max(c,1))-psi(size(h,1)+1));
end

function e = simple_error(x, m)
    lo = -Inf;
    hi = 0;
    if x > 0
        lo = log2(betainv(.025, x, m-x+1));
    end
    if x < m
        hi = log2(betainv(.975, x+1, m-x));
    end
    c = log2((x+1)/(m+1));
    e = .5*max(c-lo, hi-c);
end

function e = multi_error(p)
    e = sqrt(floor(-log2(p)+1)*(psi(1,51)-psi(1,102)))/log(2);
end

function y = even(x)
    % Round to a whole number; exact halves go to the even number, as in Python.
    y = round(x);
    if abs(x-fix(x)) == .5
        y = 2*round(x/2);
    end
end
