function N = po_tmmcounts(Y, effective)
%PO_TMMCOUNTS  Normalized counts: TMM-normalized, not transformed.
%   count / effective library size x common library size; the common size is the geometric
%   mean of the effective sizes (library size x TMM factor), as in edgeR. These are counts,
%   not CPM, TPM or RPKM.
    e = double(effective(:)');
    N = bsxfun(@rdivide, double(Y), e)*exp(mean(log(e)));
end
