function r = pg_network(action, p, level)  %#ok<INUSD>
%PG_NETWORK  Pathway analysis: drawing of one pathway with the values of one sample.
%   Replaces DRAWPW_GUI (pw_draw, nodeclick, text output) and calls CREATE_PW.
    r = [];
    switch action
        case 'info'
            r = struct('Title','Pathway network', 'Section','network', 'Hint', ...
                'Boxes are molecules (white = down, turquoise = up, grey = unknown). Circles are interactions (larger = more active). Arrows to outputs: blue = consistent, dark green = inconsistent, yellow = unknown. Click a node for its values; double-click a molecule for its genes.');
        case 'build'
            k = getappdata(p,'Left');
            po_ui('group', k, 'Choose one');
            h.pw = po_ui('picker', k, false, -1);
            po_ui('group', k, 'Network');
            h.ac = po_ui('add', k, 19, {'check','Activity and consistency'});
            h.fr = po_ui('add', k, 19, {'check','Add pathway friends',1,[],'TooltipString', ...
                'Adds every interaction, from any pathway, that shares a molecule. Can be very large.'});
            po_ui('group', k);
            po_ui('add', k, 31, {'go','Draw pathway',1,@draw});
            po_ui('add', k, 26, {'button','Keep text files for saving',1,@text_,'TooltipString', ...
                'Molecule probabilities, interaction scores and network structure.'});
            po_ui('add', k, 26, {'button','Graph from a gene list...',1,@genes});
            t = po_ui('tab', p, 'Network');
            a = {'Parent',t, 'Units','normalized', 'FontSize',11};
            uicontrol(a{:}, 'Style','text', 'String','Sample', 'BackgroundColor','w', ...
                'HorizontalAlignment','right', 'Position',[.36 .945 .12 .04]);
            h.pick = uicontrol(a{:}, 'Style','popupmenu', 'String',{'structure only'}, ...
                'BackgroundColor','w', 'Position',[.49 .94 .22 .05], 'Callback', ...
                @(o,e) po_ui('call', p, @redraw));
            h.second = uicontrol(a{:}, 'Style','pushbutton', 'String','Compare in new window', ...
                'Position',[.73 .945 .26 .045], 'Callback',@(o,e) po_ui('call', p, @second));
            h.plot = po_ui('pane', t, [0 0 1 .93]);
            h.N = [];
            h.key = {};
            h.was = -1;
            setappdata(p, 'H',h);
        case 'conditions'
            r = conditions(p);
        case 'enter'
            S = po_ui('state',p);
            h = getappdata(p,'H');
            k = {S.Db.Label, numel(S.Db.Names)};
            if ~isequal(k, h.key)
                h.key = k;
                setappdata(p, 'H',h);
                po_ui('pickset', h.pw, S.Db.Names, 1);
            end
            on = ~isempty(S.U) && ~isempty(S.Links);
            o = {'off','on'};
            if h.was ~= on
                set(h.ac, 'Enable',o{1+on}, 'Value',on);
            end
            h.was = double(on);
            setappdata(p, 'H',h);
    end
end

function [N, name] = make(p, limit)
    S = po_ui('state',p);
    h = getappdata(p,'H');
    i = po_ui('picked', h.pw);
    if isempty(i)
        error('po:input', 'Choose one pathway.');
    end
    fr = get(h.fr,'Value');
    name = S.Db.Names{i(1)};
    A = po_addlevels(S.Db, S.Db.Nums(i(1)), 1+fr);
    n = numel(unique(A(:,11)));
    if limit && n > 1500
        error('po:input', '%d interactions are too many to draw clearly. Switch off "Add pathway friends" or use "Keep text files for saving".', ...
            n);
    end
    M = [];
    c = {};
    if get(h.ac,'Value')
        M = po_model(S.U, S.Rows, S.Links, S.X);
        c = S.Cols;
    end
    t = name;
    if fr
        t = [name ' + friends'];
    end
    N = po_network(A, t, M, c);
end

function draw(p)
    h = getappdata(p,'H');
    h.N = make(p, true);
    setappdata(p, 'H',h);
    show(p);
end

function show(p)
    h = getappdata(p,'H');
    c = h.N.Samples;
    if isempty(c)
        c = {'structure only'};
    end
    set(h.pick, 'String',c(:), 'Value',min(get(h.pick,'Value'), numel(c)));
    redraw(p);
end

function s = sample(h)
    s = 0;
    if ~isempty(h.N.Samples)
        s = get(h.pick,'Value');
    end
end

function redraw(p)
    h = getappdata(p,'H');
    if ~isempty(h.N)
        po_drawnetwork(h.N, sample(h), h.plot);
    end
end

function second(p)
    h = getappdata(p,'H');
    if isempty(h.N)
        error('po:input', 'Draw a pathway first.');
    end
    po_drawnetwork(h.N, sample(h));
end

function text_(p)
    h = getappdata(p,'H');
    [N, name] = make(p, false);
    s = min(1, numel(N.Samples));
    if ~isempty(h.N) && numel(h.N.Samples) == numel(N.Samples)
        s = sample(h);
    end
    po_session('network', po_ui('state',p), N, name, get(h.fr,'Value') > 0, s);
    po_ui('say', p, 'Kept in memory until you save them below.', true);
end

function genes(p)
    % Names as in the annotation, one per line; optional second column: value to shade by.
    a = inputdlg('Molecule names as in the pathway annotation, one per line. Optional second column (tab): a value to shade by.', ...
        'Graph from a gene list', 12);
    if isempty(a)
        po_ui('cancel');
    end
    L = regexp(strjoin(cellstr(a{1})', sprintf('\n')), '\n', 'split');
    L = strtrim(L);
    L = L(~cellfun('isempty', L));
    if isempty(L)
        po_ui('cancel');
    end
    q = regexp(L, '\t', 'split');
    n = strtrim(cellfun(@(x) x{1}, q, 'UniformOutput', false));
    k = cellfun(@numel, q) > 1;
    v = str2double(cellfun(@(x) x{end}, q(k), 'UniformOutput', false));
    S = po_ui('state',p);
    h = getappdata(p,'H');
    [a, b, c, d, N] = create_pw(n(:), v(:), n(k), S.Db, h.plot);  %#ok<ASGLU>
    h.N = N;
    setappdata(p, 'H',h);
    set(h.pick, 'String',N.Samples(:), 'Value',1);
end

function t = conditions(p)
    % The data and settings of a step in words, shown while it runs.
    S = po_ui('state',p);
    h = getappdata(p,'H');
    i = po_ui('picked', h.pw);
    t = {'','',''};
    if ~isempty(i)
        t{1} = ['pathway: ' S.Db.Names{i(1)}];
    end
    if get(h.ac,'Value') > 0
        t{2} = 'with activity and consistency';
    end
    if get(h.fr,'Value') > 0
        t{3} = 'with pathway friends';
    end
end
