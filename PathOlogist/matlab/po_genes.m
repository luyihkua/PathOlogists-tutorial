function r = po_genes(action, S)
%PO_GENES  The genes of the gene analysis (those that passed the gene filter).
%   po_genes('missing', S)  '' if they are there and fit the conditions, otherwise what to do
%   po_genes('rows', S)     their positions in the count matrix; all genes if only up/down
%                           values were loaded; [] if the normalization is missing
%   po_genes('size', S)     samples in the smallest condition (conditions with one sample do
%                           not count); all samples if there is no condition
    switch action
        case 'size'
            c = condition(S);
            if isempty(c)
                r = numel(S.Cols);
                return;
            end
            [u, q, i] = unique(c(:));  %#ok<ASGLU>
            n = accumarray(i(:), 1);
            n = n(n > 1);
            if isempty(n)
                error('po:input', 'Every condition has only one sample. Enter the number of samples for the gene filter.');
            end
            r = min(n);
        case 'missing'
            G = S.Genes;
            r = '';
            if isempty(G)
                r = 'Normalize the counts first.';
            elseif ~strcmp(G.Rule,'number') && complete(S)
                try
                    n = po_genes('size', S);
                catch
                    n = NaN;
                end
                if n ~= G.Size
                    r = sprintf('The conditions were changed after the gene filter (%d samples). Normalize again (Gene analysis, Normalize and transform).', G.Size);
                end
            end
        case 'rows'
            r = [];
            if isempty(po_genes('missing', S))
                r = S.Genes.Rows;
            elseif isempty(S.Y) && ~isempty(S.U)
                r = (1:numel(S.Rows))';
            end
    end
end

function c = condition(S)
    c = {};
    if complete(S)
        c = S.Smp.Class;
    end
end

function tf = complete(S)
    % The pathway scores in memory can cover some of the samples only.
    tf = isempty(S.MCols) || isequal(reshape(S.MCols,1,[]), reshape(S.Cols,1,[]));
end
