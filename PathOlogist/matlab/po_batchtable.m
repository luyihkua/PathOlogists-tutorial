function [b, c, T] = po_batchtable(batch, condition)
%PO_BATCHTABLE  Samples per batch (rows) and condition (columns).
    batch = batch(:);
    if nargin < 2 || isempty(condition)
        condition = repmat({'all samples'}, numel(batch), 1);
    end
    [b, q, i] = unique(batch);  %#ok<ASGLU>
    [c, q, j] = unique(condition(:));  %#ok<ASGLU>
    T = accumarray([i(:) j(:)], 1, [numel(b) numel(c)]);
    b = reshape(b,1,[]);
    c = reshape(c,1,[]);
end
