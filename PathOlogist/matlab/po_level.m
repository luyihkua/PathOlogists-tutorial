function [names, X, pre, cols, slot] = po_level(S, level)
%PO_LEVEL  Matrices for the pathway tests and for the heatmaps of one level.
%   'pathway': activity and consistency;  'gene': normalized and transformed
%   expression.  X: cell with the matrices that exist, pre: their prefixes, cols:
%   samples, slot: 1 or 2 (first or second metric).
    names = {};
    X = {};
    pre = {};
    slot = [];
    cols = {};
    if strcmp(level,'pathway')
        names = S.Names;
        cols = S.MCols;
        Z = {S.A, S.C};
        p = {'act:','con:'};
    else
        % genes: normalized and transformed expression of the genes that passed the filter
        if ~isempty(po_genes('missing', S))
            return;
        end
        names = S.Rows(S.Genes.Rows);
        cols = S.MCols;
        if isempty(cols)
            cols = S.Cols;
        end
        [tf, k] = ismember(cols, S.Cols);
        Z = {[], S.Genes.Norm.Expression(:,k(tf))};
        p = {'','exp:'};
    end
    slot = find(~cellfun('isempty', Z));
    X = Z(slot);
    pre = p(slot);
    cols = reshape(cols,1,[]);
end
