function r = pg_samples(action, p, level)  %#ok<INUSD>
%PG_SAMPLES  Input: sample metadata, the condition of every sample.
%   Replaces SAMPLEDATA_GUI and ENTERSAMPLEDATA_GUI.
    r = [];
    switch action
        case 'info'
            r = struct('Title','Sample metadata', 'Section','samples', 'Hint', ...
                'Load the metadata of your samples and choose which column is the condition, or select samples in the table and type a condition name. The condition is used in all later steps: sample QC, the differential expression test, pathway tests, enrichment and heatmaps.');
        case 'build'
            build(p);
        case 'conditions'
            r = conditions(p);
        case 'enter'
            enter(p);
    end
end

function [f, t] = roles()
    f = {'Class','Label','Value','Survival','Censor'};
    t = {'Condition','Label','Value','Survival','Censor'};
end

function build(p)
    k = getappdata(p,'Left');
    [f, t] = roles();
    tip = {'Name of the condition or group of every sample. Needed for pathway tests and the differential expression test.', ...
        'Name shown in the pictures instead of the sample name.', ...
        'A number per sample, for the correlation test.','Time, for the survival tests.', ...
        '1 = censored, 0 = event.'};
    po_ui('group', k, 'Metadata table');
    po_ui('add', k, 29, {'go','Load sample metadata...',1,@load_all,'TooltipString', ...
        'A table with a header line. One column holds the sample names of the count matrix (samples in any order); all other columns are kept.'});
    po_ui('group', k, 'Which column is what?');
    for i = 1:5
        b = po_ui('add', k, 22, {'text',t{i},-70}, {'popup',{'(none)'},1,@(p) designate(p,i), ...
            'TooltipString',tip{i}});
        h.des(i) = b(2);
    end
    po_ui('group', k, 'Name conditions by hand');
    po_ui('add', k, NaN, {'hint','Select samples in the table, type a name:'});
    b = po_ui('add', k, 26, {'edit',''}, {'button','Name selected',-104,@name_selected});
    h.name = b(1);
    po_ui('group', k, 'Fill one column');
    h.col = po_ui('add', k, 23, {'popup',t});
    po_ui('add', k, 25, {'button','From file...',1,@load_column,'TooltipString', ...
        'Two columns: sample name and value, in any order; or one value per line.'}, ...
        {'button','Paste',1,@paste_column,'TooltipString', ...
        'One value per sample from the clipboard, in the order of the table.'}, ...
        {'button','Clear',1,@clear_column});
    po_ui('group', k);
    po_ui('add', k, 26, {'button','Use the table as edited',1,@apply_});
    po_ui('group', k);
    po_ui('add', k, -1, {'text',''});
    q = po_ui('tab', p, 'Samples');
    h.table = po_ui('table', q, [0 .40 1 .60]);
    h.plot = po_ui('pane', q, [0 0 1 .39]);
    set(h.table, 'CellSelectionCallback',@(o,e) setappdata(o,'Cell',e.Indices), 'KeyPressFcn', ...
        @(o,e) key(p,e));
    h.names = {};
    h.key = {};
    h.roles = f;
    setappdata(p, 'H',h);
end

function c = ids(S)
    c = S.MCols;
    if isempty(c)
        c = S.Cols;
    end
    c = reshape(c,1,[]);
end

function enter(p)
    S = po_ui('state',p);
    h = getappdata(p,'H');
    if ~isequal(h.key, {ids(S), S.Meta.Names}) || ~any(structfun(@(x) ~isempty(x), S.Smp))
        fill_(p);
    end
    popups(p);
    if ~isempty(S.MetaWait)
        po_ui('say', p, 'The metadata file is read; the samples are matched when the counts are loaded (Input, Data files).', ...
            true);
    elseif isempty(ids(S))
        po_ui('say', p, 'Load data first (Input, Data files).');
    end
end

function fill_(p)
    % The designated columns first, then all other metadata.
    S = po_ui('state',p);
    h = getappdata(p,'H');
    c = ids(S);
    m = numel(S.Meta.Names);
    D = repmat({''}, numel(c), 6+m);
    D(:,1) = c';
    [f, t] = roles();
    for j = 1:5
        D(:,j+1) = shown(S.Smp.(f{j}), numel(c));
    end
    for j = 1:m
        D(:,6+j) = S.Meta.Values{j}(:);
    end
    set(h.table, 'Data',{});
    set(h.table, 'ColumnName',[{'Sample'} t S.Meta.Names], 'ColumnEditable',[false true(1,5+m)], ...
        'ColumnFormat',repmat({'char'},1,6+m));
    set(h.table, 'Data',D);
    setappdata(h.table, 'Cell',[]);
    h.names = c;
    h.key = {c, S.Meta.Names};
    setappdata(p, 'H',h);
    po_viewsamples(S.Smp, h.plot);
end

function v = shown(v, n)
    if isempty(v)
        v = repmat({''}, n, 1);
        return;
    end
    if ~iscell(v)
        v = arrayfun(@(x) num(x), v(:), 'UniformOutput', false);
    end
    v = v(:);
end

function s = num(x)
    s = '';
    if ~isnan(x)
        s = sprintf('%g', x);
    end
end

function popups(p)
    S = po_ui('state',p);
    h = getappdata(p,'H');
    f = roles();
    for i = 1:5
        t = [{'(none)'} S.Meta.Names];
        v = 1;
        if isfield(S.Role, f{i})
            v = 1+find(strcmp(S.Meta.Names, S.Role.(f{i})), 1);
        elseif ~isempty(S.Smp.(f{i}))
            t{end+1} = '(typed in the table)';
            v = numel(t);
        end
        set(h.des(i), 'Value',1);
        set(h.des(i), 'String',t(:), 'Value',v);
    end
end

function designate(p, i)
    S = po_ui('state',p);
    h = getappdata(p,'H');
    [f, t] = roles();
    v = get(h.des(i),'Value');
    if v > 1+numel(S.Meta.Names)
        return;
    end
    c = '';
    if v > 1
        c = S.Meta.Names{v-1};
    end
    try
        S = po_session('designate', S, f{i}, c);
    catch ME
        popups(p);
        rethrow(ME);
    end
    po_ui('state', p, S);
    popups(p);
    fill_(p);
    q = 'none';
    if v > 1
        q = sprintf('column "%s"', c);
        if i == 1
            u = unique(S.Smp.Class);
            q = sprintf('%s, %d conditions: %s', q, numel(u), ...
                strjoin(reshape(u(1:min(8,end)),1,[]), ', '));
        end
    end
    po_ui('say', p, sprintf('%s: %s.', t{i}, q), true);
end

function name_selected(p)
    h = getappdata(p,'H');
    a = getappdata(h.table,'Cell');
    n = strtrim(get(h.name,'String'));
    if isempty(a) || isempty(n)
        error('po:input', 'Select samples in the table and type a condition name.');
    end
    D = get(h.table,'Data');
    r = unique(a(:,1));
    D(r,2) = {n};
    set(h.table, 'Data',D);
    m = sum(cellfun('isempty', strtrim(D(:,2))));
    if m > 0
        po_ui('say', p, sprintf('%d samples named "%s". %d samples still have no condition.', ...
            numel(r), n, m), true);
        return;
    end
    apply_(p);
    po_ui('say', p, sprintf('%d samples named "%s". Every sample has a condition now.', ...
        numel(r), n), true);
end

function put(p, j, v)
    h = getappdata(p,'H');
    D = get(h.table,'Data');
    if numel(v) ~= size(D,1)
        error('po:input', '%d values for %d samples: enter one value per sample.', numel(v), ...
            size(D,1));
    end
    D(:,j+1) = v(:);
    set(h.table, 'Data',D);
end

function v = clip()
    v = regexp(regexprep(clipboard('paste'), '\r', ''), '\n', 'split');
    while ~isempty(v) && isempty(strtrim(v{end}))
        v(end) = [];
    end
end

function paste_column(p)
    h = getappdata(p,'H');
    put(p, get(h.col,'Value'), strtrim(clip()));
    apply_(p);
end

function key(p, e)
    % Ctrl+V: paste at the selected cell, also several columns.
    h = getappdata(p,'H');
    if ~strcmp(e.Key,'v') || ~any(ismember(e.Modifier, {'control','command'}))
        return;
    end
    a = getappdata(h.table,'Cell');
    D = get(h.table,'Data');
    r = 1;
    c = 2;
    if ~isempty(a)
        r = a(1,1);
        c = max(2,a(1,2));
    end
    L = clip();
    for i = 1:numel(L)
        q = regexp(L{i}, '\t', 'split');
        for j = 1:numel(q)
            if r+i-1 <= size(D,1) && c+j-1 <= size(D,2)
                D{r+i-1,c+j-1} = strtrim(q{j});
            end
        end
    end
    set(h.table, 'Data',D);
end

function load_column(p)
    % Two columns (sample name and value, any order), or values in sample order.
    C = strtrim(po_readcells(po_ui('file', {'*.txt;*.tsv','Text files'; '*.*','All files'}, ...
        'Sample name and value, or values only')));
    h = getappdata(p,'H');
    if size(C,2) > 1
        [tf, k] = ismember(h.names(:), C(:,1));
        if ~all(tf)
            error('po:input', 'No value for %d sample(s), e.g. %s', sum(~tf), h.names{find(~tf,1)});
        end
        C = C(k,2);
    end
    put(p, get(h.col,'Value'), C(:,1));
    apply_(p);
end

function clear_column(p)
    h = getappdata(p,'H');
    put(p, get(h.col,'Value'), repmat({''}, numel(h.names), 1));
    apply_(p);
end

function apply_(p)
    % Store the table.  A designated column that was edited counts as typed in.
    S = po_ui('state',p);
    h = getappdata(p,'H');
    D = get(h.table,'Data');
    k = cellfun(@isnumeric, D);
    D(k) = cellfun(@num, D(k), 'UniformOutput', false);
    D = strtrim(D);
    [f, t] = roles();
    T = struct();
    M = S.Meta;
    for j = 1:numel(M.Names)
        M.Values{j} = D(:,6+j);
    end
    link = S.Role;
    for j = 1:5
        if ~isequal(D(:,j+1), shown(S.Smp.(f{j}), size(D,1)))
            T.(f{j}) = D(:,j+1);
            if isfield(link, f{j})
                link = rmfield(link, f{j});
            end
        end
    end
    T.Meta = M;
    old = S.Meta;
    S = po_session('samples', S, T);
    for j = fieldnames(link)'
        i = strcmp(M.Names, link.(j{1}));
        if ~isequal(M.Values{i}, old.Values{i})
            S = po_session('designate', S, j{1}, link.(j{1}));
        end
    end
    po_ui('state', p, S);
    fill_(p);
    popups(p);
    bad = '';
    for j = 3:5
        n = sum(isnan(S.Smp.(f{j})));
        if n > 0
            bad = sprintf('%s %s: %d not numeric, ignored in tests.', bad, t{j}, n);
        end
    end
    po_ui('say', p, ['Sample metadata stored.' bad], true);
end

function load_all(p)
    S = po_session('samples', po_ui('state',p), ...
        po_ui('file', {'*.txt;*.tsv;*.csv;*.tab','Tables'; '*.*','All files'}, 'Sample metadata'));
    po_ui('state', p, S);
    fill_(p);
    popups(p);
    if ~isempty(S.MetaWait)
        po_ui('say', p, 'Metadata read. The samples are matched when the counts are loaded (Input, Data files).', ...
            true);
        return;
    end
    [f, t] = roles();
    q = {};
    for j = 1:5
        if isfield(S.Role, f{j})
            q{end+1} = t{j};
            if ~strcmpi(t{j}, S.Role.(f{j}))
                q{end} = [t{j} ' = ' S.Role.(f{j})];
            end
        end
    end
    a = '';
    if ~isempty(q)
        a = ['Recognized: ' strjoin(q, ', ') '. '];
    end
    if isempty(S.Smp.Class)
        a = [a 'Now choose which column is the condition.'];
    end
    po_ui('say', p, sprintf('%d metadata columns for %d samples. %s', numel(S.Meta.Names), ...
        numel(ids(S)), a), true);
end

function t = conditions(p)
    % The data and settings of a step in words, shown while it runs.
    S = po_ui('state',p);
    t = {sprintf('%d genes x %d samples', numel(S.Rows), numel(S.Cols)), sprintf('%d metadata columns', numel(S.Meta.Names)), ...
        'samples are matched by name'};
end
