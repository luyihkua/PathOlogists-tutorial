function r = pg_normalize(action, p, level)  %#ok<INUSD>
%PG_NORMALIZE  Gene analysis: TMM normalization, gene filter, voom transformation.
%   Replaces RMA_GUI and TMM_Voom_Normalize.
    r = [];
    switch action
        case 'info'
            r = struct('Title','Normalize and transform', 'Section','normalize', 'Hint', ...
                'TMM normalization of the counts (as edgeR), gene filter on the normalized counts, voom log2 transformation of the genes that are left (as limma). All sections of the Gene analysis use this result. The Pathway analysis uses all genes, without the filter. A count of 0 stays 0.');
        case 'build'
            k = getappdata(p,'Left');
            S = po_ui('state',p);
            po_ui('group', k, '1. Normalize: TMM, all genes');
            po_ui('add', k, NaN, {'text', {'Effective size = library size x TMM factor'; ...
                'Normalized count = count / effective size'; '    x common size (geometric mean)'}});
            po_ui('group', k, '2. Filter: no or low expression');
            v = {'10','auto'};
            if ~isempty(S.Genes)
                v{1} = sprintf('%g', S.Genes.Low);
                if strcmp(S.Genes.Rule,'number')
                    v{2} = sprintf('%d', S.Genes.Size);
                end
            end
            b = po_ui('add', k, 23, {'text','Low: normalized count below'}, {'edit',v{1},-70,[], ...
                'TooltipString','A gene is low in a sample if its normalized count is below this value, or if it has no read. This is a count, not CPM, TPM or RPKM.'});
            h.lw = b(2);
            b = po_ui('add', k, 23, {'text','Left out if low in ... samples'}, {'edit',v{2},-70,[], ...
                'TooltipString','A gene that is low in this many samples or more is left out of the gene analysis. auto: the number of samples in the smallest condition.'});
            h.sz = b(2);
            h.sx = po_ui('add', k, NaN, {'hint',' '});
            po_ui('group', k, '3. Transform: voom, genes that are left');
            po_ui('add', k, NaN, {'text','log2((count + 0.5) / (effective size + 1) x 10^6)'});
            po_ui('group', k);
            h.go = po_ui('add', k, 31, {'go','Normalize, filter, transform',1,@calc});
            h.note = po_ui('add', k, NaN, {'hint',''});
            po_ui('add', k, -1, {'text',''});
            h.p1 = po_ui('tab', p, 'Before and after');
            h.p2 = po_ui('tab', p, 'Normal distribution');
            h.p3 = po_ui('tab', p, 'TMM factors');
            h.t = po_ui('table', po_ui('tab', p, 'Expression table'), [0 0 1 1]);
            h.ft = po_ui('table', po_ui('tab', p, 'Gene filter'), [0 0 1 1]);
            h.shown = false;
            setappdata(p, 'H',h);
        case 'conditions'
            r = conditions(p);
        case 'enter'
            S = po_ui('state',p);
            h = getappdata(p,'H');
            o = {'off','on'};
            set(h.go, 'Enable',o{1+~isempty(S.Y)});
            if isempty(S.Y)
                po_ui('say', p, 'Load raw counts first (Input, Data files).');
            elseif ~isempty(S.Genes) && ~isempty(po_genes('missing', S))
                po_ui('say', p, po_genes('missing', S));
            end
            if isempty(S.Smp.Class)
                t = 'auto: no condition is chosen yet (Input). Without one, only genes that are low in all samples are left out; or enter a number.';
            else
                try
                    t = sprintf('auto: smallest condition, now %d samples.', po_genes('size', S));
                catch e
                    t = e.message;
                end
            end
            set(h.sx, 'String',t);
            po_ui('layout', p);
            if ~isempty(S.Genes) && ~h.shown
                present(p);
            end
            if isempty(S.Genes) && ~isempty(S.Batch)
                set(h.note, 'String', ...
                    'The batch-corrected counts are used (Input, Batch correction).');
            end
            if isempty(S.Genes) && h.shown
                for q = [h.p1 h.p2 h.p3]
                    po_clear(q);
                end
                po_ui('fill', h.t, [], {}, {}, '');
                po_ui('fill', h.ft, [], {}, {}, '');
                if isempty(S.Batch)
                    set(h.note, 'String','');
                end
                h.shown = false;
                setappdata(p, 'H',h);
            end
    end
end

function calc(p)
    S = po_ui('state',p);
    h = getappdata(p,'H');
    low = str2double(get(h.lw,'String'));
    if ~(low >= 0)
        error('po:input', 'The limit for a low normalized count must be 0 or larger.');
    end
    t = strtrim(get(h.sz,'String'));
    n = [];
    if ~isempty(t) && ~strcmpi(t,'auto')
        n = str2double(t);
        if ~(n >= 1 && n == floor(n))
            error('po:input', 'Number of samples: enter a whole number, or auto for the size of the smallest condition.');
        end
    end
    S = po_session('normalize', S, low, n);
    po_ui('state', p, S);
    present(p);
    G = S.Genes;
    po_ui('say', p, sprintf('%d of %d genes stay in the gene analysis; %d are left out (normalized count below %g in %d or more samples). Kept in memory until you save it below. Next: Sample QC.', ...
        numel(G.Rows), numel(S.Rows), numel(S.Rows)-numel(G.Rows), G.Low, G.Size), true);
end

function present(p)
    S = po_ui('state',p);
    h = getappdata(p,'H');
    G = S.Genes;
    N = G.Norm;
    Y = S.Y;
    if ~isempty(S.Batch)
        Y = S.Batch.Counts;
    end
    Z = po_tmmcounts(Y, N.Library.*N.Factors);
    [keep, off] = po_genefilter(Z, G.Size, G.Low);
    r = {'left out','kept'};
    m = min(500, size(Z,1));   % the table shows the first 500 rows
    X = repmat({''}, size(Z,1), 8);
    X(:,1:5) = S.Annot;
    X(1:m,6) = arrayfun(@(v) sprintf('%.4g',v), mean(Z(1:m,:),2), 'UniformOutput', false);
    X(1:m,7) = arrayfun(@(v) sprintf('%d',v), sum(off(1:m,:),2), 'UniformOutput', false);
    X(:,8) = reshape(r(1+keep), [], 1);
    po_ui('fillresult', h.ft, [po_genehead() {'Mean_normalized_count','No_or_low_samples','Result'}], X);
    po_viewnorm(Y(G.Rows,:), N, S.Cols, h.p1, ~isempty(S.Batch));
    po_viewnormal(N, h.p2);
    po_viewfactors(N, S.Cols, h.p3);
    po_ui('fill', h.t, N.Expression, S.Rows(G.Rows), S.Cols, 'Gene');
    h.shown = true;
    setappdata(p, 'H',h);
    set(h.note, 'String', ...
        {sprintf('TMM factors %.3f to %.3f.', min(N.Factors), ...
        max(N.Factors)); sprintf('%.1f%% of the values of these genes are zero counts and stay 0.', ...
        100*mean(N.Zero(:))); sprintf('All other values contain one constant, %.3f, so that they lie above 0. It does not change differences between samples.', ...
        N.Offset)});
    po_ui('layout', p);
end

function t = conditions(p)
    % The data and settings of a step in words, shown while it runs.
    S = po_ui('state',p);
    h = getappdata(p,'H');
    c = {'raw counts','batch-corrected counts'};
    n = strtrim(get(h.sz,'String'));
    if strcmpi(n, 'auto')
        n = 'as many samples as the smallest condition has';
    else
        n = [n ' or more samples'];
    end
    t = {sprintf('%d genes x %d samples', numel(S.Rows), numel(S.Cols)), c{1+~isempty(S.Batch)}, 'TMM normalization', ...
        ['genes left out if the normalized count is below ' get(h.lw,'String') ' in ' n], ...
        'voom log2 transformation'};
end
