function [H, T] = po_degtable(D, limit)
%PO_DEGTABLE  Columns and rows (cell) of the differential expression test, best first: chromosome,
%   Ensembl ID, Entrez ID, symbol and description, average expression (log2-CPM), log2 fold
%   change, moderated t, p value and adjusted p value (Benjamini-Hochberg).
%   limit: only the first rows.
    c = {'AveExp','AveExpr'; 'log2FC','logFC'; 'stats','t'; 'p_value','P.Value'; 'p_adj','adj.P.Val'};
    n = size(D.Values,1);
    if nargin > 1
        n = min(n, limit);
    end
    [q, k] = ismember(c(:,2), D.Cols);  %#ok<ASGLU>
    H = [po_genehead() c(:,1)'];
    T = [D.Annot(1:n,:) num2cell(D.Values(1:n,k))];
end
