function r = pg_scores(action, p, level)  %#ok<INUSD>
%PG_SCORES  Pathway analysis: activity and consistency.
%   Replaces CALCPW_GUI, SELECTPW_GUI and SELECTSAMPLE_GUI.
    r = [];
    switch action
        case 'info'
            r = struct('Title','Activity and consistency', 'Section','scores', 'Hint', ...
                'Activity: how likely the interactions of a pathway are to occur. Consistency: whether the outputs agree with that activity. Both are averaged over all interactions that can be scored.');
        case 'build'
            k = getappdata(p,'Left');
            po_ui('group', k, 'Pathways');
            h.src = po_ui('add', k, 24, ...
                {'popup',{'All sources','NCI/NATURE','BIOCARTA','KEGG','REACTOME'},1,@by_source});
            h.pw = po_ui('picker', k, true, -3);
            po_ui('group', k, 'Samples');
            h.sm = po_ui('picker', k, true, -2);
            po_ui('group', k);
            h.go = po_ui('add', k, 31, {'go','Calculate metrics',1,@calc});
            po_ui('group', k, 'Check the calculation');
            h.one = po_ui('add', k, 26, {'button','Selected pathway, step by step',1,@steps,'work', ...
                'TooltipString','The first chosen pathway in the first chosen sample: genes used, activity and consistency of every interaction side by side.'});
            po_ui('add', k, 26, {'button','Worked examples',1,@cases,'work','TooltipString', ...
                'Single protein, complex, gene family, activation, inhibition, genes without data: result by hand and result of the program.'});
            po_ui('group', k);
            h.plot = po_ui('tab', p, 'Overview');
            n = {'Activity','Consistency','Coverage','Calculation'};
            for i = 1:4
                h.t(i) = po_ui('table', po_ui('tab', p, n{i}), [0 0 1 1]);
            end
            h.key = {};
            h.shown = {};
            setappdata(p, 'H',h);
        case 'conditions'
            r = conditions(p);
        case 'enter'
            S = po_ui('state',p);
            h = getappdata(p,'H');
            k = {S.Db.Label, numel(S.Db.Names), S.Cols};
            if ~isequal(k, h.key)
                h.key = k;
                setappdata(p, 'H',h);
                po_ui('pickset', h.pw, S.Db.Names, 1:numel(S.Db.Names));
                po_ui('pickset', h.sm, S.Cols, 1:numel(S.Cols));
            end
            ok = ~isempty(S.U) && ~isempty(S.Links);
            o = {'off','on'};
            set([h.go h.one], 'Enable',o{1+ok});
            q = {S.Names, S.MCols, isempty(S.A), isempty(S.C), S.FromFile};
            if ~isequal(q, h.shown)
                show(p);
            end
            if ~ok && isempty(S.U)
                po_ui('say', p, 'Calculate the gene up/down states first, or load them (Input).');
            elseif ~ok
                po_ui('say', p, 'No gene could be linked to the pathways: check the gene annotation (Input).');
            end
    end
end

function by_source(p)
    h = getappdata(p,'H');
    n = getappdata(h.pw,'Items');
    t = lower(get(h.src,'String'));
    v = get(h.src,'Value');
    k = 1:numel(n);
    if v > 1
        k = find(~cellfun('isempty', strfind(n, ['(' t{v} ')'])))';
    end
    po_ui('pickset', h.pw, n, k);  %#ok<STRCL1>
end

function calc(p)
    S = po_ui('state',p);
    h = getappdata(p,'H');
    a = po_ui('picked', h.pw);
    k = po_ui('picked', h.sm);
    if isempty(a) || isempty(k)
        error('po:input', 'Choose at least one pathway and one sample.');
    end
    w = po_waitbar('Calculating pathway metrics...');
    done = onCleanup(@() po_closebar(w));
    S = po_session('pathways', S, a, k, w);
    clear done;
    if isempty(S)
        po_ui('cancel');
    end
    po_ui('state', p, S);
    show(p);
    po_ui('say', p, sprintf('%d pathways, %d samples. Kept in memory until you save it below.', ...
        numel(a), numel(k)), true);
end

function steps(p)
    S = po_ui('state',p);
    h = getappdata(p,'H');
    a = po_ui('picked', h.pw);
    k = po_ui('picked', h.sm);
    if isempty(a) || isempty(k)
        error('po:input', 'Choose at least one pathway and one sample.');
    end
    [R, d, H] = po_session('explain', S, a(1), k(1));
    table_(h.t(4), H, R, {102 264 90 348 102 276 276 240 276});
    po_ui('showtab', p, 5);
    po_ui('say', p, sprintf('%s, sample %s: %d interactions. Largest difference between these steps and the program: %.1g.', ...
        S.Db.Names{a(1)}, S.Cols{k(1)}, size(R,1)-1, d), true);
end

function cases(p)
    h = getappdata(p,'H');
    [R, bad, H] = po_session('examples', po_ui('state',p));
    table_(h.t(4), H, R, {348 156 120 126 270 138 144 72 120 96 96 108 276});
    po_ui('showtab', p, 5);
    t = 'all equal to the results by hand.';
    if bad > 0
        t = sprintf('%d are different.', bad);
    end
    po_ui('say', p, sprintf('%d examples: %s', size(R,1), t), bad == 0);
end

function table_(t, H, R, w)
    k = cellfun(@isnumeric, R);
    R(k) = cellfun(@(v) strrep(sprintf('%.6g',v),'NaN','NA'), R(k), 'UniformOutput', false);
    set(t, 'ColumnName',strrep(H,'_',' '), 'ColumnWidth',w, 'RowName',{}, 'Data',R);
end

function show(p)
    S = po_ui('state',p);
    h = getappdata(p,'H');
    h.shown = {S.Names, S.MCols, isempty(S.A), isempty(S.C), S.FromFile};
    setappdata(p, 'H',h);
    po_clear(h.plot);
    po_ui('fill', h.t(1), S.A, S.Names, S.MCols, 'Pathway');
    po_ui('fill', h.t(2), S.C, S.Names, S.MCols, 'Pathway');
    po_ui('fill', h.t(3), [], {}, {}, '');
    if ~isempty(S.R)
        po_viewmetrics(S.R, h.plot);
        po_ui('fill', h.t(3), S.R.Coverage, S.Names, ...
            {'Interactions','Scored (activity)','Scored (consistency)','Scored, genes skipped'}, 'Pathway');
    end
end

function t = conditions(p)
    % The data and settings of a step in words, shown while it runs.
    h = getappdata(p,'H');
    t = {sprintf('%d pathways x %d samples', numel(po_ui('picked', h.pw)), ...
        numel(po_ui('picked', h.sm))), ['source: ' po_ui('chosen', h.src)], ...
        'activity and consistency from the up/down probabilities', 'genes without data are skipped'};
end
