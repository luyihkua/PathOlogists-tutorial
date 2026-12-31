function i = po_topsets(G, sgn, n, by)
%PO_TOPSETS  Rows of the n strongest activated (sgn 1) or suppressed (-1) gene
%   sets, whatever their p value.  by: 'NES' (|NES|) or 'pvalue'.
    if sgn > 0
        i = find(G.Values(:,3) > 0);
    else
        i = find(G.Values(:,3) < 0);
    end
    if strcmp(by,'pvalue')
        [q, k] = sortrows([G.Values(i,4) -abs(G.Values(i,3))]);  %#ok<ASGLU>
    else
        [q, k] = sort(-abs(G.Values(i,3)));  %#ok<ASGLU>
    end
    i = i(k(1:min(n,end)));
end
