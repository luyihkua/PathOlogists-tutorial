function N = po_normcounts(Y)
%PO_NORMCOUNTS  Raw counts -> normalized, approximately normal expression.
%   1. library size    sum of counts per sample
%   2. normalization   TMM factors, as edgeR calcNormFactors(method="TMM")
%   3. transformation  log2((count+0.5)/(library size*factor+1)*1e6), as limma voom
%   N.Expression  a count of 0 is 0 and stays 0 in every later step.  All other
%                 values are log2-CPM + N.Offset; the constant puts a zero count of
%                 the deepest library at exactly 0, so every non-zero count lies above
%                 1.5 and differences between samples are unchanged.
%   N.LogCPM      without the offset (identical to limma)
%   N.Zero, N.Library, N.Factors, N.Offset
    Y = double(Y);
    lib = sum(Y,1);
    n = size(Y,2);
    Z = Y(any(Y > 0, 2),:);
    f = ones(1,n);
    q = q75(bsxfun(@rdivide, Z, lib));
    if median(q) < 1e-20
        [d, ref] = max(sum(sqrt(Z),1));  %#ok<ASGLU>
    else
        [d, ref] = min(abs(q - mean(q)));  %#ok<ASGLU>
    end
    r0 = Z(:,ref);
    nR = lib(ref);
    for j = 1:n
        ok = Z(:,j) > 0 & r0 > 0;
        y = Z(ok,j);
        r = r0(ok);
        N1 = lib(j);
        M = log2((y/N1)./(r/nR));
        A = (log2(y/N1) + log2(r/nR))/2;
        if isempty(M) || max(abs(M)) < 1e-6
            continue;
        end
        m = numel(M);
        lo = floor(m*.3)+1;
        ls = floor(m*.05)+1;
        rM = avgrank(M);
        rA = avgrank(A);
        k = rM >= lo & rM <= m+1-lo & rA >= ls & rA <= m+1-ls;
        w = 1./((N1-y)./N1./y + (nR-r)./nR./r);   % inverse variance
        v = sum(w(k).*M(k))/sum(w(k));
        if isfinite(v)
            f(j) = 2^v;
        end
    end
    f = f/exp(mean(log(f)));
    e = lib.*f;
    L = log2(bsxfun(@rdivide, Y+0.5, e+1)*1e6);
    o = log2((max(e)+1)/0.5e6);
    X = L + o;
    X(Y == 0) = 0;
    N = struct('Expression',X, 'LogCPM',L, 'Zero',Y == 0, 'Library',lib, 'Factors',f, 'Offset',o);
end

function q = q75(X)
    S = sort(X,1);
    h = (size(S,1)-1)*.75+1;
    a = floor(h);
    b = min(a+1,size(S,1));
    q = S(a,:) + (h-a)*(S(b,:)-S(a,:));
end

function r = avgrank(v)
    [s, o] = sort(v);
    n = numel(v);
    e = [find(diff(s) ~= 0); n];
    b = [1; e(1:end-1)+1];
    g = cumsum([1; diff(s) ~= 0]);
    r = zeros(n,1);
    m = (b+e)/2;
    r(o) = m(g);
end
