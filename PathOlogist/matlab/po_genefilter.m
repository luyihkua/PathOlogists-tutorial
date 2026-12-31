function [keep, off] = po_genefilter(N, n, low)
%PO_GENEFILTER  Genes that stay in the gene analysis.
%   N: normalized counts (PO_TMMCOUNTS), genes x samples.  A gene has no or low expression in
%   a sample if it has no read or its normalized count is below low (default 10).  It is left
%   out if this is so in n or more samples; n: the size of the smallest condition, or a number
%   given by the user.  The pathway analysis does not use this filter.
%   keep: true if the gene stays;  off: true where it has no or low expression
    if nargin < 3
        low = 10;
    end
    off = N < low | N == 0;
    keep = sum(off,2) < n;
end
