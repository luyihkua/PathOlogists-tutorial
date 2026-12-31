function u = po_degdirection(D)
%PO_DEGDIRECTION  1 higher, -1 lower, 0 not selected: first group against reference,
%   with the cut-offs D.Fdr (adjusted p below) and D.Lfc (|log2 fold change| at least).
    f = D.Values(:,1);
    s = D.Values(:,5) < D.Fdr & abs(f) >= D.Lfc;
    u = s.*sign(f);
end
