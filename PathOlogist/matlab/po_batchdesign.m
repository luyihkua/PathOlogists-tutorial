function [X, b, c, T] = po_batchdesign(batch, condition, kept)
%PO_BATCHDESIGN  Design matrix of the batch correction: one column per batch, one per
%   condition except the first.  Stops if the batch cannot be separated from the
%   condition, or if a batch has only one sample.  b, c, T: see PO_BATCHTABLE.
%   kept false: the condition is not in the model, and its effect would be removed.
    if nargin < 3
        kept = true;
    end
    batch = batch(:);
    condition = condition(:);
    [b, c, T] = po_batchtable(batch, condition);
    n = numel(batch);
    m = numel(b);
    if m < 2
        error('po:input', 'Batch correction needs at least two batches.');
    end
    if m > n/2
        error('po:input', '%d different batches for %d samples: this column does not look like a batch.', ...
            m, n);
    end
    k = find(sum(T,2) < 2, 1);
    if ~isempty(k)
        error('po:input', 'Batch %s has only one sample. Batch correction needs at least 2 samples per batch.', ...
            b{k});
    end
    [q, i] = ismember(batch, b);  %#ok<ASGLU>
    X = double(repmat(i,1,m) == repmat(1:m,n,1));
    if ~isempty(condition)
        [q, j] = ismember(condition, c);  %#ok<ASGLU>
        X = [X double(repmat(j,1,numel(c)-1) == repmat(2:numel(c),n,1))];
    end
    if rank(X) < size(X,2)
        t = cell(1,min(m,6));
        for k = 1:numel(t)
            t{k} = [b{k} ': ' strjoin(c(T(k,:) > 0), ', ')];
        end
        t = strjoin(t, '; ');
        if m > 6
            t = [t '; ...'];
        end
        w = 'No method can correct this.';
        if ~kept
            w = 'Without the condition in the model, the correction would remove the difference between the conditions as well.';
        end
        error('po:input', 'The batch cannot be separated from the condition (%s). A difference can come from either of them, and the data cannot show which. %s Compare conditions within one batch, or sequence some samples of one condition, or a reference sample, in every batch.', ...
            t, w);
    end
end
