function r = pg_heatmap(action, p, level, rows)
%PG_HEATMAP  Clustered heatmap of pathways or genes.
%   Replaces VIEW_HEATMAPS and VIEW_PWS.  pg_heatmap('rows', p, level, rows) draws the
%   given rows (used by "Show in heatmap" of the test sections).
    r = [];
    switch action
        case 'info'
            t = {'Pathway heatmap','Gene heatmap'; '','Normalized expression of the genes. '};
            i = 1+strcmp(level,'gene');
            r = struct('Title',t{1,i}, 'Section',[level '_heatmap'], 'Hint',[t{2,i} ...
                'Rows and samples are clustered by similarity (average linkage, Euclidean distance). Colors run from blue (low) to red (high) in 255 levels.']);
        case 'build'
            g = strcmp(level,'gene');
            d = {'5','1'};
            k = getappdata(p,'Left');
            po_ui('group', k, 'Rows');
            q = po_ui('add', k, 24, {'popup',{'Most variable','Selected in the list','All'}}, ...
                {'text','top %',-34}, {'edit',d{1+g},-42});
            h.mode = q(1);
            h.pct = q(3);
            h.pw = po_ui('picker', k, true, -3);
            q = po_ui('add', k, 19, {'check','Activity'}, {'check','Consistency'});
            if g
                % the heatmap of the genes shows the expression
                po_ui('show', p, q, false);
            end
            h.a = q(1);
            h.c = q(2);
            setappdata(h.pw, 'Fcn',@picked);
            po_ui('group', k, 'Samples');
            h.by = po_ui('add', k, 24, ...
                {'popup',{'All samples','By condition','Selected in the list'},1,@samples_});
            h.sm = po_ui('add', k, -1.4, {'list',''});
            po_ui('group', k, 'Look');
            q = po_ui('add', k, 19, {'check','Cluster',1,[],'Value',1}, ...
                {'check','Standardize rows (z-score)',1.9});
            h.cl = q(1);
            h.z = q(2);
            po_ui('group', k);
            po_ui('add', k, 31, {'go','Draw heatmap',1,@draw});
            h.plot = po_ui('tab', p, 'Heatmap');
            h.key = {};
            h.quiet = false;
            setappdata(p, 'H',h);
        case 'conditions'
            r = conditions(p);
        case 'enter'
            enter(p);
        case 'rows'
            h = getappdata(p,'H');
            po_ui('pickset', h.pw, getappdata(h.pw,'Items'), rows);
            set(h.mode, 'Value',2);
            draw(p);
    end
end

function enter(p)
    S = po_ui('state',p);
    h = getappdata(p,'H');
    v = getappdata(p,'Level');
    g = strcmp(v,'gene');
    [names, X, pre, cols, slot] = po_level(S, v);
    if g
        X = X(strcmp(pre,'exp:'));
    end
    k = {names, cols, slot(~g | slot == 2)};
    b = [h.a h.c];
    o = {'off','on'};
    if ~isequal(k, h.key)
        h.key = k;
        h.quiet = true;
        setappdata(p, 'H',h);
        n = names;
        if g && ~isempty(n)
            n = po_genelabel(names, S.Symbols(S.Genes.Rows));
        end
        po_ui('pickset', h.pw, n, []);
        for i = 1:2
            set(b(i), 'Enable',o{1+any(slot == i)}, 'Value',any(slot == i));
        end
        set(h.mode, 'Value',1);
        h.quiet = false;
        setappdata(p, 'H',h);
        samples_(p);
        f = ['heatmap_' v 's'];
        if isfield(S.Heat, f)
            po_heatmap(S.Heat.(f), h.plot);
        else
            po_clear(h.plot);
        end
    end
    if isempty(X)
        t = {'Calculate activity and consistency first, or load them (Input).', ...
            po_genes('missing', S)};
        po_ui('say', p, t{1+g});
    end
end

function picked(p)
    h = getappdata(p,'H');
    if ~h.quiet && ~isempty(po_ui('picked', h.pw))
        set(h.mode, 'Value',2);
    end
end

function samples_(p)
    S = po_ui('state',p);
    h = getappdata(p,'H');
    i = get(h.by,'Value');
    [n, X, a, c] = po_level(S, getappdata(p,'Level'));  %#ok<ASGLU>
    if i == 2
        c = unique(S.Smp.Class(:));
    end
    o = {'on','off'};
    set(h.sm, 'Value',[]);
    set(h.sm, 'String',c(:));
    set(h.sm, 'Value',1:numel(c), 'Enable',o{1+(i == 1)});
end

function draw(p)
    S = po_ui('state',p);
    h = getappdata(p,'H');
    v = getappdata(p,'Level');
    i = get(h.by,'Value');
    q = get(h.sm,'Value');
    m = {'variable','selected','all'};
    m = m{get(h.mode,'Value')};
    sel = po_ui('picked', h.pw);
    k = [];
    if i == 2
        if isempty(S.Smp.Class)
            error('po:input', 'Enter the condition first (Input, Sample metadata).');
        end
        u = unique(S.Smp.Class(:));
        k = find(ismember(S.Smp.Class(:), u(q)))';
    elseif i == 3
        k = q(:)';
    end
    if i > 1 && isempty(k)
        error('po:input', 'Choose at least one sample.');
    end
    if strcmp(m,'selected') && isempty(sel)
        error('po:input', 'Choose rows in the list.');
    end
    pct = str2double(get(h.pct,'String'));
    if ~(pct > 0 && pct <= 100)
        error('po:input', 'The percentage must lie between 0 and 100.');
    end
    S = po_session('heatmap', S, v, struct('Use',[get(h.a,'Value') get(h.c,'Value')] > 0, ...
        'Mode',m, 'Percent',pct, 'Rows',sel, 'Columns',k, 'Standardize',get(h.z,'Value') > 0, ...
        'Cluster',get(h.cl,'Value') > 0));
    po_ui('state', p, S);
    H = S.Heat.(['heatmap_' v 's']);
    po_heatmap(H, h.plot);
    po_ui('say', p, sprintf('%d rows x %d samples. Kept in memory until you save it below.', ...
        size(H.X)), true);
end

function t = conditions(p)
    % The data and settings of a step in words, shown while it runs.
    h = getappdata(p,'H');
    w = {['the most variable ' get(h.pct,'String') '% of the rows'], ...
        sprintf('%d selected rows', numel(po_ui('picked', h.pw))), 'all rows'};
    if strcmp(getappdata(p,'Level'), 'gene')
        m = 'normalized expression';
    else
        m = {'activity','consistency'};
        m = strjoin(m([get(h.a,'Value') get(h.c,'Value')] > 0), ' and ');
    end
    n = lower(po_ui('chosen', h.by));
    if get(h.by,'Value') > 1
        n = sprintf('%d chosen in the list of samples', numel(get(h.sm,'Value')));
    end
    c = {'not clustered','clustered'};
    z = {'','z-score per row'};
    t = {m, w{get(h.mode,'Value')}, n, c{1+(get(h.cl,'Value') > 0)}, z{1+(get(h.z,'Value') > 0)}};
end
