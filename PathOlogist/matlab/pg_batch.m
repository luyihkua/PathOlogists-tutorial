function r = pg_batch(action, p, level)  %#ok<INUSD>
%PG_BATCH  Input, optional: correction of a known batch effect (PO_BATCH).
    r = [];
    switch action
        case 'info'
            r = struct('Title','Batch correction (optional)', 'Section','batch', 'Hint', ...
                'For samples from known batches (sequencing run, plate, center, date). The raw counts are corrected before the normalization, so sample QC, up/down states, pathway scores and heatmaps use corrected counts. A count of 0 stays 0. Skip this page if there is no batch.');
        case 'build'
            k = getappdata(p,'Left');
            po_ui('group', k, 'Known batch');
            b = po_ui('add', k, 24, {'text','Batch column',-84}, ...
                {'popup',{'(choose a column)'},1,@choose,'TooltipString', ...
                'Metadata column with the batch of every sample.'});
            h.col = b(2);
            h.keep = po_ui('add', k, 19, {'check','Keep the differences between the conditions', ...
                1,[],'Value',1,'TooltipString', ...
                'The condition is part of the model, so only the batch effect is removed. Off: differences between the conditions that coincide with the batch are removed too.'});
            b = po_ui('add', k, 24, {'text','Method',-50}, ...
                {'popup',{'ComBat','Factor per gene, zeros left out','ComBat-seq'},1,@method, ...
                'TooltipString','ComBat: mean and spread of every batch, stabilized with the information of all genes (algorithm of sva). Zero counts are left out. Factor per gene: only the mean; changes the data least when there are few samples per batch. ComBat-seq: works on the counts themselves, but can give extreme values for genes that are off in part of the samples.'});
            h.me = b(2);
            po_ui('group', k);
            po_ui('group', k, 'ComBat options');
            b = po_ui('add', k, 24, {'text','Priors',-108}, ...
                {'popup',{'Parametric','Non-parametric (slower)'},1,[],'TooltipString', ...
                'Parametric: normal and inverse gamma distribution of the batch effects of all genes. Non-parametric: no assumption about their distribution.'});
            h.pr = b(2);
            b = po_ui('add', k, 24, {'text','Reference batch',-108}, ...
                {'popup',{'(none)'},1,[],'TooltipString', ...
                'This batch stays as it is; the others are adjusted to it.'});
            h.rb = b(2);
            h.mo = po_ui('add', k, 19, {'check','Correct the mean only, not the spread',1,[]});
            po_ui('group', k);
            h.go = po_ui('add', k, 31, {'go','Correct the batch effect',1,@calc});
            h.un = po_ui('add', k, 26, {'button','Use the raw counts again',1,@undo});
            po_ui('group', k, 'P values');
            po_ui('add', k, NaN, {'hint', ...
                'The differential expression test uses the raw counts with the batch in its linear model, as limma recommends (you can change this there). The pathway tests use the corrected values: if the conditions are unevenly spread over the batches, their p values are too small.'});
            po_ui('group', k);
            po_ui('add', k, -1, {'text',''});
            h.pca = po_ui('tab', p, 'PCA before and after');
            t = po_ui('tab', p, 'Batches and conditions');
            h.bars = po_ui('pane', t, [0 .4 1 .6]);
            h.t = po_ui('table', t, [0 0 1 .39]);
            h.res = {-1};
            setappdata(p, 'H',h);
        case 'conditions'
            r = conditions(p);
        case 'enter'
            S = po_ui('state',p);
            present(p);
            if isempty(S.Y) || isempty(S.Meta.Names)
                po_ui('say', p, 'Load the raw counts and the sample metadata first (Input, Data files).');
            elseif changed(S)
                po_ui('say', p, 'The batch or the condition was changed after the correction. Correct again.');
            end
    end
end

function tf = changed(S)
    B = S.Batch;
    tf = false;
    if isempty(B)
        return;
    end
    j = find(strcmp(S.Meta.Names, B.Column), 1);
    tf = isempty(j) || ~isequal(S.Meta.Values{j}(:), B.Batch) || ~isempty(B.Condition) ...
        && ~isequal(S.Smp.Class(:), B.Condition);
end

function choose(p)
    S = po_ui('state',p);
    h = getappdata(p,'H');
    i = get(h.col,'Value')-1;
    n = '';
    if i > 0
        n = S.Meta.Names{i};
    end
    try
        S = po_session('batchcolumn', S, n);
    catch ME
        S.BatchCol = '';
        po_ui('state', p, S);
        present(p);
        rethrow(ME);
    end
    po_ui('state', p, S);
    present(p);
    if i == 0
        return;
    end
    po_batchdesign(S.Meta.Values{i}, S.Smp.Class, get(h.keep,'Value') > 0);
    [b, q, T] = po_batchtable(S.Meta.Values{i}, S.Smp.Class);  %#ok<ASGLU>
    t = arrayfun(@(j) sprintf('%s (%d)', b{j}, sum(T(j,:))), 1:min(6,numel(b)), 'UniformOutput', ...
        false);
    m = '';
    if isempty(S.Smp.Class)
        m = ' No condition is set: choose it first, or its differences may be removed too.';
    end
    po_ui('say', p, sprintf('%d batches: %s.%s', numel(b), strjoin(t, ', '), m), isempty(m));
end

function calc(p)
    S = po_ui('state',p);
    h = getappdata(p,'H');
    i = get(h.col,'Value')-1;
    if isempty(S.Y) || i == 0
        error('po:input', 'Load the raw counts and choose the batch column first.');
    end
    m = {'combat','factors','combat_seq'};
    o = struct('Parametric',get(h.pr,'Value') == 1, 'MeanOnly',get(h.mo,'Value') > 0, ...
        'Reference','');
    if get(h.rb,'Value') > 1
        c = get(h.rb,'String');
        o.Reference = c{get(h.rb,'Value')};
    end
    w = po_waitbar('Correcting the batch effect...');
    done = onCleanup(@() po_closebar(w));
    S = po_session('batch', S, S.Meta.Names{i}, get(h.keep,'Value') > 0 ...
        && ~isempty(S.Smp.Class), m{get(h.me,'Value')}, w, o);
    clear done;
    if isempty(S)
        po_ui('cancel');
    end
    po_ui('state', p, S);
    present(p);
    B = S.Batch;
    t = '';
    if B.Unchanged > 0
        t = sprintf(', %d unchanged (too few reads in a batch)', B.Unchanged);
    end
    m = '';
    if isempty(B.Condition)
        m = 'The condition was not in the model. ';
    end
    po_ui('say', p, sprintf('%d genes corrected%s. Variance explained by the batch: %.0f%% before, %.0f%% after. %sNext: Normalize.', ...
        B.Corrected, t, 100*B.Share(1,1:2), m), true);
end

function method(p)
    h = getappdata(p,'H');
    o = {'off','on'};
    set([h.pr h.rb h.mo], 'Enable',o{1+(get(h.me,'Value') == 1)});
end

function undo(p)
    S = po_ui('state',p);
    t = 'The raw counts are in use.';
    if ~isempty(S.Batch)
        t = 'The raw counts are used again. Next: Normalize.';
    end
    po_ui('state', p, po_session('unbatch', S));
    present(p);
    po_ui('say', p, t, true);
end

function present(p)
    S = po_ui('state',p);
    h = getappdata(p,'H');
    B = S.Batch;
    n = S.Meta.Names;
    j = find(strcmp(n, S.BatchCol), 1);
    if isempty(j)
        j = 0;
    end
    set(h.col, 'Value',1);
    set(h.col, 'String',[{'(choose a column)'}; reshape(n,[],1)], 'Value',1+j);
    o = {'off','on'};
    set(h.go, 'Enable',o{1+(~isempty(S.Y) && ~isempty(n))});
    set(h.un, 'Enable',o{1+~isempty(B)});
    v = {};
    if ~isempty(B)
        v = B.Batch;
    elseif j > 0
        v = S.Meta.Values{j}(:);
    end
    k = {isempty(B), v, S.Smp.Class(:)};
    if ~isempty(B)
        k{4} = B.Share;
        k{5} = B.Column;
    end
    if isequal(k, h.res)
        return;
    end
    h.res = k;
    setappdata(p, 'H',h);
    c = get(h.rb,'String');
    c = c{get(h.rb,'Value')};
    u = [{'(none)'}; reshape(unique(v(~cellfun('isempty',v))),[],1)];
    i = find(strcmp(u, c), 1);
    if isempty(i)
        i = 1;
    end
    set(h.rb, 'Value',1);
    set(h.rb, 'String',u, 'Value',i);
    if isempty(v)
        po_ui('fill', h.t, [], {}, {}, '');
    else
        [b, c, T] = po_batchtable(v, S.Smp.Class);
        po_ui('fill', h.t, [T sum(T,2)], b, [c {'Samples'}], 'Batch');
    end
    if isempty(B)
        po_clear(h.pca);
        po_clear(h.bars);
    else
        po_viewbatch(B, 'pca', S.Smp.Class(:), h.pca);
        po_viewbatch(B, 'explained', {}, h.bars);
    end
end

function t = conditions(p)
    % The data and settings of a step in words, shown while it runs.
    S = po_ui('state',p);
    h = getappdata(p,'H');
    m = 'the condition is not in the model';
    if get(h.keep,'Value') > 0 && ~isempty(S.Smp.Class)
        m = 'differences between the conditions are kept';
    end
    t = {sprintf('%d genes x %d samples', numel(S.Rows), numel(S.Cols)), ['batch column: ' po_ui('chosen', h.col)], ['method: ' po_ui('chosen', h.me)], m};
    if get(h.me,'Value') == 1
        w = {'mean and spread','mean only'};
        t = [t {['priors: ' lower(po_ui('chosen', h.pr))], ...
            ['reference batch: ' po_ui('chosen', h.rb)], w{1+(get(h.mo,'Value') > 0)}}];
    end
end
