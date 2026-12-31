function fig = PathOlogist(varargin)
%PATHOLOGIST  Main window of the PathOlogist. Type PathOlogist to start.
%   One window with three layouts, each with its own sections:
%     Input              data files, sample metadata and conditions, batch correction,
%                        pathway databases, project file
%     Gene analysis      normalization, sample QC, single gene, heatmap, differential
%                        expression test, enrichment (GSEA)
%     Pathway analysis   gene up/down states, activity and consistency, network, heatmap, tests
%   The calculations are in PO_SESSION, which also works without the window; the
%   sections are in the PG_ files; PO_UI builds and places the controls.  Results
%   stay in memory; every section saves its own results.
%   The panel below the page shows the step that is running, its settings and its time.
%   fig = PathOlogist('page', section) opens a section, e.g. 'deg'.
    fig = findall(0, 'Type','figure', 'Tag','PathOlogistMain');
    if isempty(fig)
        fig = open_window();
    else
        fig = fig(1);
        figure(fig);
    end
    if nargin > 1 && strcmp(varargin{1},'page')
        open_section(fig, varargin{2});
    end
end

function T = sections()
    % Layout, page file, level, title.
    T = {1,@pg_files,'','Data files'; 1,@pg_samples,'','Sample metadata'; 1,@pg_batch,'', ...
        'Batch correction (optional)'; 1,@pg_databases,'','Pathway databases'; 1,@pg_project, ...
        '','Project file'; 2,@pg_normalize,'','Normalize and transform'; 2,@pg_qc,'', ...
        'Sample QC'; 2,@pg_gene,'','Single gene'; 2,@pg_heatmap,'gene','Gene heatmap'; 2, ...
        @pg_deg,'','Differential expression test'; 2,@pg_gsea,'', ...
        'Enrichment (GSEA)'; 3,@pg_updown,'','Gene up/down states'; 3,@pg_scores,'', ...
        'Activity and consistency'; 3,@pg_network,'','Pathway network'; 3,@pg_heatmap, ...
        'pathway','Pathway heatmap'; 3,@pg_tests,'pathway','Pathway tests'};
end

function a = first_()
    % The first section of every layout.
    T = sections();
    [q, a] = unique([T{:,1}], 'first');  %#ok<ASGLU>
    a = reshape(a,1,[]);
end

function fig = open_window()
    c = po_ui('colors');
    s = get(0,'ScreenSize');
    w = min(1760, round(.96*s(3)));
    h = min(1060, round(.88*s(4)));
    fig = figure('Name','PathOlogist', 'NumberTitle','off', 'Tag','PathOlogistMain', 'MenuBar', ...
        'none', 'ToolBar','figure', 'Color',c.Page, 'Units','pixels', 'Position', ...
        [max(1,round((s(3)-w)/2)) max(1,round((s(4)-h)/2)) w h], 'IntegerHandle','off', ...
        'Visible','off');
    a = {'Parent',fig, 'Units','pixels', 'XTick',[], 'YTick',[], 'Box','off', 'HitTest','on'};
    setappdata(fig, 'Top', axes(a{:}, 'Color',c.Top, 'XColor',c.Top, 'YColor',c.Top));
    setappdata(fig, 'Side', axes(a{:}, 'Color',c.Side, 'XColor',c.Side, 'YColor',c.Side));
    b = {'Parent',fig, 'Units','pixels', 'FontSize',11};
    setappdata(fig, 'SeedText', uicontrol(b{:}, 'Style','text', 'String','Random seed', ...
        'BackgroundColor',c.Side, 'ForegroundColor',c.Light, 'HorizontalAlignment','left'));
    setappdata(fig, 'Seed', uicontrol(b{:}, 'Style','edit', 'String','1234', 'BackgroundColor','w', ...
        'Tag','seed', 'TooltipString', ...
        'Set when the program starts and again before every calculation, so a run can be repeated exactly. Default: 1234.', ...
        'Callback',@(o,e) new_seed(fig)));
    setappdata(fig, 'Memory', uicontrol(b{:}, 'Style','text', 'String','', 'BackgroundColor', ...
        c.Side, 'ForegroundColor',[.62 .70 .78], 'HorizontalAlignment','left'));
    setappdata(fig, 'Status', uicontrol(b{:}, 'Style','text', 'String','', 'BackgroundColor', ...
        [.894 .914 .933], 'ForegroundColor',c.Text, 'HorizontalAlignment','left'));
    f = {'Save project...','Load project...'};
    g = {@save_project, @load_project};
    for i = 1:2
        q(i) = uicontrol(b{:}, 'Style','pushbutton', 'String',f{i}, 'TooltipString', ...
            'All inputs and results in one file', 'Callback',@(o,e) project(fig, g{i}, ...
            strrep(f{i},'...','')));  %#ok<AGROW>
    end
    setappdata(fig, 'Files',q);
    setappdata(fig, 'Pages', cell(size(sections(),1),1));
    setappdata(fig, 'At', first_());
    setappdata(fig, 'Project','');
    setappdata(fig, 'Folder','');
    setappdata(fig, 'Renew', @renew);
    setappdata(fig, 'Layout', 1);
    setappdata(fig, 'Refresh', @refresh);
    setappdata(fig, 'Open', @open_section);
    set(fig, 'CloseRequestFcn',@(o,e) close_window(fig));
    set(fig, 'Visible','on', 'Pointer','watch');
    drawnow;
    setappdata(fig, 'S', po_session('new'));
    r = 'SizeChangedFcn';
    if ~isprop(fig, r)
        r = 'ResizeFcn';
    end
    open_page(fig, 1);
    set(fig, r,@(o,e) place(fig), 'Pointer','arrow');
end

function new_seed(fig)
    e = getappdata(fig,'Seed');
    v = str2double(get(e,'String'));
    if ~(v >= 0 && v == floor(v))
        v = 1234;
        set(e, 'String','1234');
    end
    setappdata(fig, 'S', po_session('seed', getappdata(fig,'S'), v));
end

function close_window(fig)
    % Results that exist only in memory are lost when the window closes.
    n = po_output('unsaved');
    if n > 0 && ~strcmp(questdlg(sprintf('%d result(s) are in memory only and will be lost.', ...
        n), 'Results not saved', 'Close without saving', 'Cancel', 'Cancel'), ...
        'Close without saving')
        return;
    end
    r = po_output('list');
    po_output('forget', {r.Key});
    delete(fig);
end

% ----------------------------------------------------------------- project file
function project(fig, f, step)
    % The two buttons of the header do what those of the section "Project file" do.
    p = open_section(fig, 'project');
    po_ui('call', p, f, step);
end

function save_project(p)
    pg_project('save', p);
end

function load_project(p)
    pg_project('load', p);
end

function renew(fig)
    % After a project was loaded: all other pages are built again and show what is in memory.
    S = getappdata(fig,'S');
    set(getappdata(fig,'Seed'), 'String',sprintf('%d',S.Seed));
    P = getappdata(fig,'Pages');
    now_ = getappdata(fig,'Page');
    for i = 1:numel(P)
        if ~isempty(P{i}) && P{i} ~= now_
            delete(P{i});
            P{i} = [];
        end
    end
    setappdata(fig, 'Pages',P);
    a = first_();
    a(1) = getappdata(now_,'Index');
    setappdata(fig, 'At',a);
end

% ------------------------------------------------------------------- navigation
function open_layout(fig, l)
    a = getappdata(fig,'At');
    open_page(fig, a(l));
end

function p = open_section(fig, name)
    % Open a section by its name, whatever layout it is in; returns the page.
    T = sections();
    P = getappdata(fig,'Pages');
    for i = 1:size(T,1)
        if isempty(P{i})
            q = T{i,2}('info', [], T{i,3});
            q = q.Section;
        else
            q = getappdata(P{i},'Info');
            q = q.Section;
        end
        if strcmp(q, name)
            p = open_page(fig, i);
            return;
        end
    end
    error('No section %s', name);
end

function p = open_page(fig, i)
    % Pages are built when they are opened for the first time.
    T = sections();
    P = getappdata(fig,'Pages');
    a = getappdata(fig,'At');
    l = T{i,1};
    a(l) = i;
    setappdata(fig, 'At',a);
    setappdata(fig, 'Layout',l);
    if isempty(P{i})
        info = T{i,2}('info', [], T{i,3});
        if ~isfield(info,'Wide')
            info.Wide = false;
        end
        p = po_ui('page', fig, info);
        setappdata(p, 'Level',T{i,3});
        setappdata(p, 'Index',i);
        setappdata(p, 'Fcn',T{i,2});
        T{i,2}('build', p, T{i,3});
        po_ui('savebox', p);
        P{i} = p;
        setappdata(fig, 'Pages',P);
    end
    p = P{i};
    for j = find(~cellfun('isempty', P))'
        if j ~= i
            set(P{j}, 'Visible','off');
        end
    end
    set(p, 'Visible','on');
    setappdata(fig, 'Page',p);
    place(fig);
    po_ui('say', p);
    try
        T{i,2}('enter', p, T{i,3});
    catch ME
        po_ui('say', p, ME.message);
    end
    refresh(fig);
end

function place(fig)
    % Header, sidebar, status line and the open page.
    q = get(fig,'Position');
    w = max(700,q(3));
    h = max(420,q(4));
    set(getappdata(fig,'Top'), 'Position',[1 h-55 w 56], 'XLim',[0 w], 'YLim',[0 56]);
    set(getappdata(fig,'Side'), 'Position',[1 27 280 h-82], 'XLim',[0 280], 'YLim',[0 h-82], ...
        'YDir','reverse');
    set(getappdata(fig,'Status'), 'Position',[1 1 w 25]);
    set(getappdata(fig,'SeedText'), 'Position',[12 70 108 21]);
    set(getappdata(fig,'Seed'), 'Position',[124 68 140 27]);
    set(getappdata(fig,'Memory'), 'Position',[12 36 260 22]);
    q = getappdata(fig,'Files');
    for i = 1:2
        set(q(i), 'Position',[w-430+140*(i-1) h-43 132 31]);
    end
    po_ui('work', fig, 'place', [281 27 w-281 68]);
    p = getappdata(fig,'Page');
    if ~isempty(p)
        set(p, 'Position',[281 95 w-281 h-150]);
        po_ui('layout', p);
    end
    navigation(fig);
end

function navigation(fig)
    % Tabs of the layouts, and the sections of the open layout with check marks.
    c = po_ui('colors');
    T = sections();
    l = getappdata(fig,'Layout');
    a = getappdata(fig,'At');
    t = getappdata(fig,'Top');
    s = getappdata(fig,'Side');
    delete(get(t,'Children'));
    delete(get(s,'Children'));
    w = get(t,'XLim');
    n = {'Input','Gene analysis','Pathway analysis'};
    x = 280;
    none = {'Interpreter','none', 'HitTest','off'};
    try
        none = [none {'PickableParts','none'}];
        set(text(0,0,'','Parent',t), none{:});
    catch
        none = none(1:4);
    end
    text(18, 28, 'PathOlogist', 'Parent',t, 'Color','w', 'FontSize',17, 'FontWeight','bold', ...
        none{:});
    text(w(2)-14, 28, 'version 2026.19', 'Parent',t, 'Color',[.62 .7 .78], 'FontSize',11, ...
        'HorizontalAlignment','right', none{:});
    for i = 1:3
        d = 60+10.2*numel(n{i});
        k = c.Top;
        if i == l
            k = c.Go;
        end
        patch(x+[0 d d 0], [0 0 56 56], k, 'EdgeColor','none', 'Parent',t, 'ButtonDownFcn', ...
            @(o,e) open_layout(fig,i));
        text(x+d/2, 28, n{i}, 'Parent',t, 'Color','w', 'FontSize',13, 'FontWeight','bold', ...
            'HorizontalAlignment','center', none{:});
        x = x+d;
    end
    y = 10;
    j = 0;
    r = find([T{:,1}] == l);
    S = getappdata(fig,'S');
    for i = r
        j = j+1;
        k = c.Side;
        if i == a(l)
            k = c.Go;
        end
        patch([0 280 280 0], y+[0 0 46 46], k, 'EdgeColor','none', 'Parent',s, 'ButtonDownFcn', ...
            @(o,e) open_page(fig,i));
        if done(S, func2str(T{i,2}), T{i,3})
            patch([11.5 13.5 17 24.5 26.5 17], y+[23.5 21.5 25.5 16.5 18.5 29.5], 'w', ...
                'EdgeColor','none', 'Parent',s, 'HitTest','off');
        else
            text(14, y+23, sprintf('%d', j), 'Parent',s, 'Color','w', 'FontSize',12, none{:});
        end
        text(38, y+23, T{i,4}, 'Parent',s, 'Color','w', 'FontSize',12.5, none{:});
        y = y+47;
    end
end

function tf = done(S, f, level)
    if isempty(S)
        tf = false;
        return;
    end
    h = @(n) ~isempty(po_output('section', n));
    switch regexprep(f, '^@', '')
        case 'pg_files'
            tf = ~isempty(S.Y) || ~isempty(S.U) || ~isempty(S.Names);
        case 'pg_samples'
            tf = any(structfun(@(x) ~isempty(x), S.Smp)) || ~isempty(S.Meta.Names);
        case 'pg_batch'
            tf = ~isempty(S.Batch);
        case 'pg_databases'
            tf = ~isempty(S.Db.Files) || ~strcmp(S.Db.Source, 'all');
        case 'pg_project'
            f = findall(0, 'Type','figure', 'Tag','PathOlogistMain');
            tf = ~isempty(f) && ~isempty(getappdata(f(1),'Project'));
        case 'pg_normalize'
            tf = isempty(po_genes('missing', S));
        case 'pg_updown'
            tf = ~isempty(S.U);
        case 'pg_scores'
            tf = ~isempty(S.Names);
        case 'pg_heatmap'
            tf = h([level '_heatmap']);
        case 'pg_tests'
            tf = h([level '_tests']);
        otherwise
            tf = h(regexprep(f, '^@?pg_', ''));
    end
end

function refresh(fig)
    % After every step: check marks, results in memory, status line, save box.
    S = getappdata(fig,'S');
    n = po_output('unsaved');
    t = '';
    if n > 0
        t = sprintf('%d result(s) in memory, not saved', n);
    elseif ~isempty(po_output('list'))
        t = 'All results saved';
    end
    set(getappdata(fig,'Memory'), 'String',t);
    q = {};
    if ~isempty(S.Rows)
        q{end+1} = sprintf('%d genes, %d samples', numel(S.Rows), numel(S.Cols));
        q{end+1} = pg_files('kind', [], S.Kind);
        q{end+1} = S.Db.Species;
    else
        q{end+1} = 'No data';
    end
    if ~isempty(S.Batch)
        q{end+1} = 'batch-corrected';
    end
    if ~isempty(S.Genes)
        q{end+1} = sprintf('%d in the gene analysis', numel(S.Genes.Rows));
    end
    if ~isempty(S.U)
        q{end+1} = 'UDP ready';
    end
    if ~isempty(S.Names)
        q{end+1} = sprintf('%d pathway scores', numel(S.Names));
    end
    if ~isempty(S.Deg)
        q{end+1} = sprintf('%d genes tested', size(S.Deg.Values,1));
    end
    if ~isempty(S.Gsea)
        q{end+1} = sprintf('%d gene sets', numel(S.Gsea.Names));
    end
    b = {'own annotation','built-in'};
    q{end+1} = sprintf('%d pathways (%s)', numel(S.Db.Names), b{1+isempty(S.Db.Files)});
    set(getappdata(fig,'Status'), 'String',['  ' strjoin(q, ';   ')]);
    p = getappdata(fig,'Page');
    if ~isempty(p)
        po_ui('fillsave', p);
    end
    navigation(fig);
end
