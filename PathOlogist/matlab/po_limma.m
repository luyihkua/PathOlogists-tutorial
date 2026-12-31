function D = po_limma(Y, effective, group, opt)
%PO_LIMMA  Differential gene expression between two groups.
%   The algorithm and the workflow are those of limma-voom, written here in
%   MATLAB code; no R library is used:
%     1. voom: log2-CPM, mean-variance trend, weights   (voom)
%     2. weighted linear model per gene                 (lmFit)
%     3. empirical Bayes moderated t, p value, B        (eBayes)
%     4. Benjamini-Hochberg, ranking by p value         (topTable)
%   The genes and the library sizes come from the normalization step: TMM normalization of all
%   genes, then the gene filter on the normalized counts (PO_GENEFILTER), then voom.  The values
%   tested here are the same as in the sample QC and the gene heatmap.
%   Y          raw counts of the genes that passed the filter, genes x samples
%   effective  library size x TMM factor per sample;  group: 1 or 2 (reference) per sample
%   opt    Span ([] = from the number of genes, as limma 3.66 and
%          later; 0.5 = earlier versions), KeepZero (false; true: zero counts
%          enter the model as 0 of the normalized matrix, which departs from limma; needs
%          its Offset)
%          Batch ({}: not used; one name per sample: the batch enters the linear
%          model, so the groups are compared within the batches; D.E is then shown
%          without the batch effect)
%   D.Rows  rows of Y, best gene first;  D.Values: see D.Cols;  D.E: values tested
    if nargin < 4
        opt = struct();
    end
    o = struct('Span',[], 'KeepZero',false, 'Batch',{{}}, 'Offset',0);
    f = fieldnames(opt);
    for k = 1:numel(f)
        o.(f{k}) = opt.(f{k});
    end
    Y = double(Y);
    group = group(:)';
    a = group == 1;
    b = group == 2;
    N = numel(group);
    if min(sum(a), sum(b)) < 2
        error('Differential expression needs at least 2 samples in each group.');
    end
    keep = any(Y > 0, 2);   % no read in any of the compared samples: nothing to test
    if sum(keep) < 10
        error('Only %d genes can be tested.', sum(keep));
    end
    X = design(a, b, o.Batch);
    rows = find(keep);
    Z = Y(keep,:);
    eff = double(effective(:)');
    E = log2(bsxfun(@rdivide, Z+0.5, eff+1)*1e6);
    n = size(Z,1);
    % ---- voom: weights from the trend of the standard deviation over the count size
    F = fit(E, a, b, ones(n,N), X);
    span = o.Span;
    if isempty(span)
        span = min(.3 + .7*(50/n)^(1/3), 1);
    end
    sx = mean(E,2) + mean(log2(eff+1)) - log2(1e6);
    sy = sqrt(F.Sigma);
    [lx, ly] = lowess_r(sx, sy, span);
    [u, q, at] = unique(lx);  %#ok<ASGLU>
    v = accumarray(at(:), ly(:))./accumarray(at(:), 1);
    M = F.Fitted;
    L = log2(1e-6*bsxfun(@times, 2.^M, eff+1));
    W = 1./reshape(interp1(u, v, min(max(L(:),u(1)),u(end))), n, N).^4;
    if o.KeepZero
        E = E + o.Offset;
        E(Z == 0) = 0;
    end
    F = fit(E, a, b, W, X);
    R = moderate(F);
    A = mean(E,2);
    if ~isempty(X)
        E = E-F.Batch;
    end
    [q, k] = sortrows([R.P -abs(R.T)]);  %#ok<ASGLU>
    adj = R.P;
    s = R.P(k).*(n./(1:n)');
    s = min(1, flipud(cummin(flipud(s))));
    adj(k) = s;
    D.Cols = {'logFC','AveExpr','t','P.Value','adj.P.Val','B','Mean_group1','Mean_group2'};
    V = [F.Diff A R.T R.P adj R.B mean(E(:,a),2) mean(E(:,b),2)];
    D.Values = V(k,:);
    D.Rows = rows(k);
    D.E = E(k,:);
    D.Group = group;
    D.Trend = struct('X',sx, 'Y',sy, 'LineX',u, 'LineY',v, 'Span',span);
    D.DfPrior = R.DfPrior;
    D.S2Prior = R.S2Prior;
    D.KeepZero = o.KeepZero;
    q = {'not used','in the model'};
    D.Batch = q{1+~isempty(X)};
end

function X = design(a, b, batch)
    % Two columns for the groups, one per batch except the first; [] if there is one batch.
    X = [];
    if isempty(batch)
        return;
    end
    [u, q, i] = unique(batch(:));  %#ok<ASGLU>
    m = numel(u);
    n = numel(a);
    if m < 2
        return;
    end
    X = [double(a(:)) double(b(:)) double(repmat(i(:),1,m-1) == repmat(2:m,n,1))];
    if rank(X) < m+1
        error('po:input', 'Batch and group cannot be separated: the two groups share no batch. Compare without the batch and read the result as group plus batch.');
    end
    if n-m-1 < 1
        error('po:input', '%d batches are too many for %d samples.', m, n);
    end
end

function F = fit(E, a, b, W, X)
    % Weighted linear model with one mean per group, or with the batch (X).
    if ~isempty(X)
        [n, N] = size(E);
        p = size(X,2);
        A = zeros(n,p,p);
        for i = 1:p
            for j = 1:p
                A(:,i,j) = W*(X(:,i).*X(:,j));
            end
        end
        B = solve_all(A, (W.*E)*X);
        c = zeros(n,p);
        c(:,1) = 1;
        c(:,2) = -1;
        v = solve_all(A, c);
        F.Fitted = B*X';
        F.Df = N-p;
        F.Diff = B(:,1)-B(:,2);
        F.Unscaled = sqrt(v(:,1)-v(:,2));
        F.Sigma = sqrt(sum(W.*(E-F.Fitted).^2,2)/F.Df);
        k = 1+X(:,3:p)*(1:p-2)';
        c = [zeros(n,1) B(:,3:p)];
        c = c-repmat(mean(c,2),1,p-1);
        F.Batch = c(:,k);
        return
    end
    sa = sum(W(:,a),2);
    sb = sum(W(:,b),2);
    F.Mean1 = sum(W(:,a).*E(:,a),2)./sa;
    F.Mean2 = sum(W(:,b).*E(:,b),2)./sb;
    F.Df = size(E,2)-2;
    r = sum(W(:,a).*bsxfun(@minus,E(:,a),F.Mean1).^2, ...
        2) + sum(W(:,b).*bsxfun(@minus,E(:,b),F.Mean2).^2, 2);
    F.Diff = F.Mean1-F.Mean2;
    F.Unscaled = sqrt(1./sa+1./sb);
    F.Sigma = sqrt(r/F.Df);
    F.Fitted = zeros(size(E));
    F.Fitted(:,a) = repmat(F.Mean1,1,sum(a));
    F.Fitted(:,b) = repmat(F.Mean2,1,sum(b));
end

function x = solve_all(A, b)
    % One small linear system per gene: A genes x p x p (symmetric, positive), b genes x p.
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

function R = moderate(F)
    % Empirical Bayes: prior variance and degrees of freedom, moderated t, p, B.
    df = F.Df;
    s2 = F.Sigma.^2;
    n = numel(s2);
    m = median(s2);
    if m == 0
        m = 1;
    end
    x = max(s2, 1e-5*m);
    g = @(v) log(v)-psi(v);
    e = log(x)+g(df/2);
    v = var(e)-psi(1,df/2);
    if v > 0
        d0 = 2*trigamma_inverse(v);
        s0 = exp(mean(e)-g(d0/2));
        post = (df*s2+d0*s0)/(df+d0);
    else
        d0 = Inf;
        s0 = mean(x);
        post = s0*ones(n,1);
    end
    un = F.Unscaled;
    t = F.Diff./un./sqrt(post);
    tot = min(df+d0, df*n);
    p = 2*tcdf(-abs(t), tot);
    % c: expected share of differential genes
    c = .01;
    k = ceil(c/2*n);
    q = max(k/n, c);
    [T, o] = sort(-abs(t));
    T = -T(1:k);
    v1 = un(o(1:k)).^2;
    p0 = 2*tcdf(-T, tot);
    w = ((((1:k)'-.5)/n)-(1-q)*p0)/q;
    v0 = zeros(k,1);
    i = w > p0;
    v0(i) = v1(i).*((T(i)./-tinv(w(i)/2, tot)).^2-1);
    v0 = mean(min(max(v0, .01/s0), 16/s0));
    r = (un.^2+v0)./un.^2;
    if d0 > 1e6
        h = t.^2.*(1-1./r)/2;
    else
        h = (1+tot)/2*log((t.^2+tot)./(t.^2./r+tot));
    end
    R = struct('T',t, 'P',p, 'B',log(c/(1-c))-log(r)/2+h, 'DfPrior',d0, 'S2Prior',s0);
end

function y = trigamma_inverse(x)
    if x > 1e7
        y = 1/sqrt(x);
        return;
    elseif x < 1e-6
        y = 1/x;
        return;
    end
    y = .5+1/x;
    for k = 1:50
        t = psi(1,y);
        d = t*(1-t/x)/psi(2,y);
        y = y+d;
        if -d/y < 1e-8
            break;
        end
    end
end

function [x, ys] = lowess_r(x, y, f)
    % Cleveland's lowess with three robustness steps and delta = 1% of the range.
    [x, o] = sort(x);
    y = y(o);
    n = numel(x);
    ns = max(2, min(n, floor(f*n+1e-7)));
    range = x(n)-x(1);
    delta = .01*range;
    ys = zeros(n,1);
    rw = ones(n,1);
    for step = 0:3
        % a..b: window of the ns nearest points
        a = 1;
        b = ns;
        last = 0;
        i = 1;
        while true
            while b < n && x(i)-x(a) > x(b+1)-x(i)
                a = a+1;
                b = b+1;
            end
            h = max(x(i)-x(a), x(b)-x(i));
            e = b;
            while e < n && x(e+1)-x(i) <= .999*h
                e = e+1;
            end
            z = x(a:e);
            r = abs(z-x(i));
            w = zeros(size(z));
            k = r <= .999*h;
            if h > 0
                w(k) = (1-(r(k)/h).^3).^3;
            end
            w(r <= .001*h) = 1;
            if step > 0
                w = w.*rw(a:e);
            end
            s = sum(w);
            if s <= 0
                ys(i) = y(i);
            else
                w = w/s;
                if h > 0
                    m = sum(w.*z);
                    c = sum(w.*(z-m).^2);
                    if sqrt(c) > .001*range
                        w = w.*((x(i)-m)/c*(z-m)+1);
                    end
                end
                ys(i) = sum(w.*y(a:e));
            end
            % points in between: straight line
            if last > 0 && last < i-1
                j = (last+1:i-1)';
                q = (x(j)-x(last))/(x(i)-x(last));
                ys(j) = q*ys(i)+(1-q)*ys(last);
            end
            last = i;
            cut = x(last)+delta;
            i = last+1;
            while i <= n && x(i) <= cut
                if x(i) == x(last)
                    ys(i) = ys(last);
                    last = i;
                end
                i = i+1;
            end
            i = max(last+1, i-1);
            if last >= n
                break;
            end
        end
        if step == 3
            break;
        end
        r = abs(y-ys);
        q = sort(r);
        m = floor(n/2)+1;
        if mod(n,2) == 0
            cm = 3*(q(m)+q(n-m+1));
        else
            cm = 6*q(m);
        end
        if cm < 1e-7*mean(r)
            break;
        end
        rw = zeros(n,1);
        k = r <= .999*cm;
        rw(k) = (1-(r(k)/cm).^2).^2;
        rw(r <= .001*cm) = 1;
    end
end
