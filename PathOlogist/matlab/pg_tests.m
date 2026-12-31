function r = pg_tests(action, p, level)  %#ok<INUSD>
%PG_TESTS  Pathway analysis: group, correlation and survival tests.
%   Replaces ANALYZEPWS_GUI (its tests, plot, write, send to heatmap).
    r = [];
    switch action
        case 'info'
            r = struct('Title','Pathway tests', 'Section','pathway_tests', 'Hint', ...
                'Two conditions, correlation, survival (Kaplan-Meier, Cox): ranks the pathways by their relation to the sample data. P values are adjusted (Benjamini-Hochberg) separately for each metric. State: active or consistent in significantly more (or fewer) samples of group 1 than of group 2.');
        case 'build'
            k = getappdata(p,'Left');
            po_ui('group', k, 'Test');
            h.kind = po_ui('add', k, 24, ...
                {'popup',{'Two conditions','Correlation with Value','Survival'},1,@switch_});
            a = po_ui('add', k, 15, {'text','Group 1'}, {'text','Group 2'});
            b = po_ui('add', k, 85, {'list',''}, {'list',''});
            h.g1 = b(1);
            h.g2 = b(2);
            h.tt = po_ui('add', k, 24, {'popup',{'t-test (script)','rank-sum (paper)'}});
            h.set{1} = [a b h.tt];
            s = 'Contingency test (Fisher''s exact test): a sample counts as active or consistent if its score is at or above this value.';
            a = po_ui('add', k, 15, {'text','Active from'}, {'text','Consistent from'});
            b = po_ui('add', k, 23, {'edit','0.5',1,[],'TooltipString',s}, ...
                {'edit','0.5',1,[],'TooltipString',s});
            h.cut = b;
            h.own = po_ui('add', k, 19, {'check','Own cut-off for every pathway',1,[], ...
                'TooltipString','The scores of a pathway over both conditions are divided into a low and a high group (two-means); the cut-off is the middle of the gap between them. "Active" then means: high for this pathway.'});
            h.set{1} = [h.set{1} a b h.own];
            h.set{2} = po_ui('add', k, NaN, ...
                {'hint','Pearson correlation of each score with the sample Value.'});
            a = po_ui('add', k, NaN, ...
                {'hint','Samples are split into a high- and a low-scoring group (2-means). Log-rank test between the groups, Cox model on the score. Very small groups give unreliable p values.'});
            b = po_ui('add', k, 23, {'text','Smallest group'}, {'edit','5',-60});
            h.min = b(2);
            h.rand = po_ui('add', k, 19, {'check','Random k-means start (uses the seed)'});
            h.set{3} = [a b h.rand];
            po_ui('group', k, 'Conditions to include');
            h.inc = po_ui('add', k, 70, {'list',''});
            po_ui('group', k);
            h.go = po_ui('add', k, 31, {'go','Run test',1,@run_test});
            po_ui('group', k, 'Send to heatmap');
            b = po_ui('add', k, 26, {'text','Top',-28}, {'edit','20',-46}, {'text','rows',-32}, ...
                {'button','Show in heatmap',1,@to_heat,'work'});
            h.n = b(2);
            h.send = b(4);
            po_ui('group', k);
            po_ui('add', k, -1, {'text',''});
            t = po_ui('tab', p, 'Ranking');
            h.t = po_ui('table', t, [0 .56 1 .44]);
            h.plot = po_ui('pane', t, [0 0 1 .55]);
            set(h.t, 'CellSelectionCallback',@(o,e) row(p,e));
            h.ts = [po_ui('table', po_ui('tab', p, 'Activity'), [0 0 1 1]) ...
                po_ui('table', po_ui('tab', p, 'Consistency'), [0 0 1 1])];
            h.res = [];
            h.on = false(1,3);
            h.classes = {-1};
            setappdata(p, 'H',h);
        case 'conditions'
            r = conditions(p);
        case 'enter'
            enter(p);
    end
end

function enter(p)
    S = po_ui('state',p);
    h = getappdata(p,'H');
    [n, X] = po_level(S, 'pathway');  %#ok<ASGLU>
    ok = ~isempty(X);
    Q = S.Smp;
    c = unique(Q.Class(:));
    if isempty(c)
        c = {};
    end
    h.on = [ok && numel(c) > 1, ok && ~isempty(Q.Value), ok && ~isempty(Q.Survival) ...
        && ~isempty(Q.Censor)];
    if ~isequal(h.classes, c)
        h.classes = c;
        for q = [h.g1 h.g2 h.inc]
            set(q, 'Value',[]);
            set(q, 'String',c);
        end
        if numel(c) > 1
            set(h.g1, 'Value',1);
            set(h.g2, 'Value',2);
            set(h.inc, 'Value',1:numel(c));
        end
    end
    i = get(h.kind,'Value');
    if any(h.on) && ~h.on(i)
        set(h.kind, 'Value',find(h.on,1));
    end
    setappdata(p, 'H',h);
    switch_(p);
    if ~ok
        po_ui('say', p, 'Calculate activity and consistency first, or load them (Input).');
    elseif ~any(h.on)
        po_ui('say', p, 'Enter sample data (Input, Sample metadata).');
    end
end

function k = key(p)
    h = getappdata(p,'H');
    t = {'binary','correlation','survival'};
    k = ['top_pathways_' t{get(h.kind,'Value')}];
end

function switch_(p)
    % Only the controls of the chosen test are shown, with its last result.
    S = po_ui('state',p);
    h = getappdata(p,'H');
    i = get(h.kind,'Value');
    o = {'off','on'};
    for j = 1:3
        set(h.set{j}, 'Visible',o{1+(i == j)});
    end
    set(h.inc, 'Visible',o{1+(i > 1 && ~isempty(h.classes))});
    set(h.go, 'Enable',o{1+h.on(i)});
    po_ui('layout', p);
    R = [];
    k = key(p);
    if isfield(S.Results, k)
        R = S.Results.(k);
    end
    if ~isequal(R, h.res)
        present(p, R);
    end
    set(h.send, 'Enable',o{1+~isempty(R)});
end

function run_test(p)
    S = po_ui('state',p);
    h = getappdata(p,'H');
    i = get(h.kind,'Value');
    t = {'class','value','survival'};
    m = {'ttest','ranksum'};
    c = h.classes(:);
    a = c(get(h.g1,'Value'));
    b = c(get(h.g2,'Value'));
    if i == 1 && (isempty(a) || isempty(b))
        error('po:input', 'Choose at least one condition for each group.');
    end
    n = round(str2double(get(h.min,'String')));
    if ~(n >= 2)
        error('po:input', 'The smallest group must have at least 2 samples.');
    end
    inc = {};
    if ~isempty(c)
        inc = c(get(h.inc,'Value'));
        if i > 1 && isempty(inc)
            error('po:input', 'Choose at least one condition to include.');
        end
    end
    o = struct('Group1',{a}, 'Group2',{b}, 'Test',m{get(h.tt,'Value')}, 'Include',{inc}, ...
        'MinGroup',n, 'Random',get(h.rand,'Value') > 0);
    o.Cutoffs = [];
    if ~get(h.own,'Value')
        o.Cutoffs = [str2double(get(h.cut(1),'String')) str2double(get(h.cut(2),'String'))];
        if ~all(o.Cutoffs >= 0 & o.Cutoffs <= 1)
            error('po:input', 'The cut-offs for active and consistent must be between 0 and 1.');
        end
    end
    S = po_session('test', S, t{i}, o);
    po_ui('state', p, S);
    R = S.Results.(key(p));
    present(p, R);
    set(h.send, 'Enable','on');
    q = R.Values(:,find(strncmp(R.Cols,'Adj_P',5),1));
    s = '';
    k = strcmp(R.Cols,'State_adj_P_BH');
    if any(k)
        s = sprintf(', %d in the contingency test', sum(R.Values(:,k) < .05));
    end
    po_ui('say', p, sprintf('%d of %d rows have an adjusted p value (BH) below 0.05%s. Kept in memory until you save it below.', ...
        sum(q < .05), sum(~isnan(q)), s), true);
end

function present(p, R)
    h = getappdata(p,'H');
    h.res = R;
    m = {'act:','con:'};
    for i = 1:numel(h.ts)
        if ~isempty(R) && isfield(R,'States')
            [H, T] = po_resulttable(R, m{i});
            po_ui('fillresult', h.ts(i), H, T);
        else
            po_ui('fill', h.ts(i), [], {}, {}, '');
        end
    end
    if isempty(R)
        setappdata(p, 'H',h);
        po_ui('fill', h.t, [], {}, {}, '');
        po_clear(h.plot);
        return;
    end
    setappdata(p, 'H',h);
    [H, T] = po_resulttable(R);
    po_ui('fillresult', h.t, H, T);
    po_viewresult(R, 1, R.Names{1}, h.plot);
end

function row(p, e)
    h = getappdata(p,'H');
    if isempty(e.Indices) || isempty(h.res)
        return;
    end
    r = e.Indices(1,1);
    if r <= min(500, numel(h.res.Names))
        po_viewresult(h.res, r, h.res.Names{r}, h.plot);
    end
end

function to_heat(p)
    % The best rows of this ranking, in the heatmap section of the same layout.
    S = po_ui('state',p);
    h = getappdata(p,'H');
    R = h.res;
    n = round(str2double(get(h.n,'String')));
    if ~(n >= 1)
        error('po:input', 'Enter a whole number of rows.');
    end
    t = regexprep(R.Names(1:min(n,end)), '^(act:|con:)', '');
    rows = po_level(S, 'pathway');
    [tf, k] = ismember(lower(t), lower(rows));
    k = unique(k(tf));
    if isempty(k)
        error('po:input', 'None of these rows has scores.');
    end
    f = ancestor(p,'figure');
    o = getappdata(f,'Open');
    q = o(f, 'pathway_heatmap');
    pg_heatmap('rows', q, 'pathway', k);
end

function t = conditions(p)
    % The data and settings of a step in words, shown while it runs.
    S = po_ui('state',p);
    h = getappdata(p,'H');
    i = get(h.kind,'Value');
    t = {sprintf('%d pathways x %d samples', numel(S.Names), numel(S.MCols)), ...
        lower(po_ui('chosen', h.kind))};
    if i == 1
        c = 'cut-off of its own for every pathway';
        if ~get(h.own,'Value')
            c = sprintf('active from %s, consistent from %s', get(h.cut(1),'String'), ...
                get(h.cut(2),'String'));
        end
        t = [t {po_ui('versus', S, h.classes, h.g1, h.g2), po_ui('chosen', h.tt), c, ...
            'Fisher''s exact test for the states'}];
    elseif i == 2
        t{end+1} = 'Pearson correlation';
    else
        t = [t {'log-rank test and Cox model', ['smallest group ' get(h.min,'String')]}];
    end
    t{end+1} = 'adjustment: Benjamini-Hochberg';
end
