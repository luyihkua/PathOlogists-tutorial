function idx = po_twomeans(x)
%PO_TWOMEANS  Exact 1-D two-group k-means (replaces kmeans(x,2)).
%   Checks every split of the sorted values, so the result is the global
%   optimum and does not depend on a random start.
    x = x(:);
    n = numel(x);
    idx = ones(n,1);
    [s, o] = sort(x);
    c = cumsum(s);
    c = c(1:n-1);
    j = (1:n-1)';
    g = c.^2./j + (c(end)+s(n)-c).^2./(n-j);
    g(s(2:n) == s(1:n-1)) = -Inf;
    [m, b] = max(g);
    if isfinite(m)
        idx(o(b+1:n)) = 2;
    end
end
