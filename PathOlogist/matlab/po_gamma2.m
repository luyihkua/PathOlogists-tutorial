function [U, T] = po_gamma2(X, cfg, index, offset)
%PO_GAMMA2  One or two gamma distributions per gene, and the up/down probabilities.
%   X: genes x samples.  U: P(up).  T: fit table (one element per gene).
%   offset: constant contained in X (PO_NORMCOUNTS); the one-state cut-off
%   refers to X - offset.
%
%   Published method (Efroni et al. 2007, 2008): each gene is a mixture of a
%   "down" and an "up" gamma distribution, fitted by EM; BIC decides between
%   one and two distributions; UDP is the posterior of the "up" distribution.
%   Two gamma distributions exist if ALL of these hold:
%     1. BIC: L2 - 5/2 log(n) > L1 - 2/2 log(n), the form in which the largest is best;
%        AIC: L2 - 5 > L1 - 2 (the script asks for both; AIC matters below 8 samples)
%     2. size: each holds at least cfg.MinSize percent of the samples with reads (default 10),
%        or cfg.MinSize samples if cfg.SizeUnit is 'samples', and never fewer than 3 (PO_GROUPSIZE)
%     3. overlap <= cfg.MaxOverlap (default 0.50), with the overlap of the script: the area shared by
%        two normal curves that have the two means and the pooled standard deviation,
%        2*normcdf(-d/2), d = |mean1-mean2|/sqrt((sd1^2+sd2^2)/2).  Two distributions
%        with the same mean have overlap 1, whatever their widths.  0.50 means that the
%        two means are at least 1.35 SD apart (0.30: 2.07 SD).
%   Otherwise ONE gamma distribution is used for all samples of the gene: all get the
%   same state, up (1) if its mean, shape x scale, is at or above cfg.SingleCutoff
%   (default 1.00 log2-CPM, 2 counts per million), else down (0).  T.Shape1, T.Scale1: this gamma.  Uses gampdf-type
%   densities in log space and GAMCDF from Statistics and Machine Learning
%   Toolbox; the toolbox has no gamma-mixture fitter (FITGMDIST is Gaussian).
%   T.Status: 0 two gammas, 1 one gamma (BIC, AIC), 2 one gamma (overlap),
%             3 one value, 4 missing values, 5 all zero (PO_UDP), 6 too few samples
    X = double(X);
    [P, n] = size(X);
    if nargin < 2
        cfg = po_settings();
    end
    if nargin < 3
        index = (0:P-1)';
    end
    if nargin < 4
        offset = 0;
    end
    N1 = NaN(P,1);
    N2 = NaN(P,2);
    U = NaN(P,n);
    T = struct('Status',4*ones(P,1),'Overlap',N1,'BIC1',N1,'BIC2',N1,'AIC1',N1, ...
        'AIC2',N1,'Shape1',N1,'Scale1',N1,'Shape',N2,'Scale',N2,'Weight',N2,'Shift',zeros(P,1));
    ok = all(isfinite(X),2);
    m = min(X,[],2);
    s = ok & m <= 0;
    T.Shift(s) = 1 - m(s);
    Z = bsxfun(@plus, X, T.Shift);
    % one gamma: the maximum-likelihood mean, shape x scale, is the mean of the samples
    U(ok,:) = repmat(double(mean(Z(ok,:),2) - T.Shift(ok) - offset >= cfg.SingleCutoff - 1e-12), ...
        1, n);
    const = ok & (max(Z,[],2)-min(Z,[],2)) <= 1e-9;
    T.Status(const) = 3;
    r = find(ok & ~const);
    T.Status(r) = 1;
    need = po_groupsize(cfg, n);
    if isempty(r)
        return;
    end
    Y = Z(r,:);
    mu = mean(Y,2);
    a = shape_of(log(mu)-mean(log(Y),2));
    b = mu./a;
    l1 = sum(logpdf(Y,a,b),2);
    T.Shape1(r) = a;
    T.Scale1(r) = b;
    T.BIC1(r) = l1 - log(n);
    T.AIC1(r) = l1 - 2;
    if n < 2*need
        T.Status(r) = 6;
        return;
    end
    [a, b, w, ll] = fit_mixture(Y, cfg, index(r), need);
    f = isfinite(ll);
    % larger is better, as published
    T.BIC2(r) = ll - 2.5*log(n);
    T.AIC2(r) = ll - 5;
    T.Shape(r(f),:) = a(f,:);
    T.Scale(r(f),:) = b(f,:);
    T.Weight(r(f),:) = w(f,:);
    q = r(f);
    T.Overlap(q) = overlap(a(f,:), b(f,:));
    two = q(T.BIC2(q) > T.BIC1(q) & T.AIC2(q) > T.AIC1(q));
    sep = T.Overlap(two) <= cfg.MaxOverlap;
    T.Status(two(~sep)) = 2;
    g = two(sep);
    T.Status(g) = 0;
    a = T.Shape(g,:);
    b = T.Scale(g,:);
    w = T.Weight(g,:);
    mu = a.*b;
    % hold the posterior beyond the two means
    y = bsxfun(@min, bsxfun(@max, Z(g,:), mu(:,1)), mu(:,2));
    d = bsxfun(@plus, log(w(:,1)), logpdf(y,a(:,1),b(:,1))) - bsxfun(@plus, log(w(:,2)), ...
        logpdf(y,a(:,2),b(:,2)));
    U(g,:) = 1./(1+exp(d));
end

function L = logpdf(Y, a, b)
    L = bsxfun(@times, a-1, log(Y)) - bsxfun(@rdivide, Y, b);
    L = bsxfun(@minus, L, gammaln(a) + a.*log(b));
end

function a = shape_of(s)
    s = max(s, 1e-12);
    a = (3-s+sqrt((s-3).^2+24*s))./(12*s);
    for k = 1:4
        % Newton; the start is within 1.5 %
        v = a - (log(a)-psi(a)-s)./(1./a-psi(1,a));
        neg = ~(v > 0);
        v(neg) = a(neg)/2;
        a = v;
    end
end

function [A, B, W, best] = fit_mixture(X, cfg, index, need)
    [P, n] = size(X);
    S = sort(X,2);
    C = cumsum(S,2);
    tot = C(:,n);
    C = C(:,1:n-1);
    k = 1:n-1;
    g = bsxfun(@rdivide, C.^2, k) + bsxfun(@rdivide, bsxfun(@minus, tot, C).^2, n-k);
    [v, j] = max(g,[],2);  %#ok<ASGLU>
    cuts = S(sub2ind([P n],(1:P)',j));   % exact 2-means split
    for p = [.5 .25 .75]
        h = (n-1)*p+1;
        lo = floor(h);
        hi = min(lo+1,n);
        cuts(:,end+1) = S(:,lo)+(h-lo)*(S(:,hi)-S(:,lo));
    end
    if cfg.RandomStarts > 0
        % portable generator, as in Python
        M = 2147483647;
        z = mod(mod(cfg.Seed*7919,M)+index*104729+1, M);
        z(z==0) = 1;
        for k = 1:cfg.RandomStarts+3
            z = mod(z*48271, M);
            if k <= 3
                continue;
            end
            i = min(max(floor((.08+.84*z/M)*n),1),n-2)+1;
            cuts(:,end+1) = S(sub2ind([P n],(1:P)',i));
        end
    end
    ns = size(cuts,2);
    best = -Inf(P,1);
    A = NaN(P,2);
    B = A;
    W = A;
    for s = 1:ns
        R = double(bsxfun(@gt, X, cuts(:,s)));
        a = ones(P,2);
        b = a;
        w = a/2;
        ll = -Inf(P,1);
        live = true(P,1);
        bad = false(P,1);
        LX = log(X);
        for it = 1:1000
            i = find(live);
            if isempty(i)
                break;
            end
            for c = 1:2
                if c == 2
                    r = R(i,:);
                else
                    r = 1-R(i,:);
                end
                N = sum(r,2);
                m = max(sum(r.*X(i,:),2)./max(N,1e-300),1e-300);
                a(i,c) = shape_of(log(m)-sum(r.*LX(i,:),2)./max(N,1e-300));
                b(i,c) = m./a(i,c);
                w(i,c) = N/n;
                bad(i(N < need)) = true;
            end
            live(bad) = false;
            i = find(live);
            if isempty(i)
                break;
            end
            L1 = bsxfun(@plus, log(w(i,1)), logpdf(X(i,:),a(i,1),b(i,1)));
            L2 = bsxfun(@plus, log(w(i,2)), logpdf(X(i,:),a(i,2),b(i,2)));
            t = max(L1,L2);
            t = t + log(exp(L1-t)+exp(L2-t));
            R(i,:) = exp(L2-t);
            new = sum(t,2);
            done = abs(new-ll(i)) <= 1e-7*max(1,abs(new));
            ll(i) = new;
            live(i(done)) = false;
        end
        ll(bad) = -Inf;
        u = ll > best;
        best(u) = ll(u);
        A(u,:) = a(u,:);
        B(u,:) = b(u,:);
        W(u,:) = w(u,:);
    end
    f = A(:,1).*B(:,1) > A(:,2).*B(:,2);
    A(f,:) = A(f,[2 1]);
    B(f,:) = B(f,[2 1]);
    W(f,:) = W(f,[2 1]);
end

function v = overlap(a, b)
    % Overlap of the two distributions, as in the original script: 2*normcdf(-d/2).
    mu = a.*b;
    sd = sqrt(a).*b;
    d = abs(mu(:,2)-mu(:,1))./sqrt(mean(sd.^2,2));
    v = erfc(d/sqrt(8));
end
