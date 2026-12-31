function [r, first] = po_firstrank(k)
%PO_FIRSTRANK  Number of every key in the order of its first appearance.
    [u, a, c] = unique(k(:), 'first');
    [first, o] = sort(a(:));
    q = zeros(numel(u),1);
    q(o) = 1:numel(u);
    r = reshape(q(c),[],1);
end
