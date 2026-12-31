function [d, c] = po_hist(x, c)
%PO_HIST  Histogram as densities; c = number of bins or bin centers.
%   Replaces HIST, which MATLAB no longer recommends.
    x = x(~isnan(x));
    x = x(:);
    if isscalar(c)
        w = (max(x)-min(x))/c;
        if w == 0
            w = 1;
        end
        c = min(x) + w*((1:c)-0.5);
    end
    w = c(2)-c(1);
    k = min(numel(c), max(1, floor((x-c(1))/w + 0.5) + 1));
    d = accumarray(k, 1, [numel(c) 1])'/numel(x)/w;
end
