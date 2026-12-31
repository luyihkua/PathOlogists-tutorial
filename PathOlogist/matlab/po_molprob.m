function [p, q] = po_molprob(M, type, link)
%PO_MOLPROB  Probability that a molecule is present, per sample (get_probs).
%   Compounds and DNA are always present (1).  Otherwise the product of the up/down
%   probabilities of the genes that count, see PO_MOLECULE; NaN if none was measured.
%   q: the genes used ([] for compounds and DNA).
    n = size(M.UDP, 2);
    q = [];
    if any(strcmp(type, {'compound','dna'}))
        p = ones(1,n);
        return;
    end
    q = po_molecule(M, link);
    if isempty(q.Rows)
        p = NaN(1,n);
    else
        V = M.UDP(q.Rows,:);
        V(~q.Mask) = 1;
        p = prod(V, 1);
    end
end
