function varargout = po_ui(action, varargin)
%PO_UI  Pages, controls and layout of the PathOlogist window.
%   The window is one classic figure (no .fig file, no App Designer), so it opens in
%   every MATLAB release from R2014b.  Pages are written with a few commands:
%     p = po_ui('page', fig, info)            page: Title, Hint, Section, Wide, Save (false:
%                                             no box to save results)
%     k = getappdata(p,'Left')                column with the controls ("stack")
%     po_ui('group', k, title) ... po_ui('group', k)      frame around controls
%     h = po_ui('add', k, height, c1, c2...)  one row of controls; every c is
%            {style, text, width, callback, property, value ...}; width: weight, or
%            pixels if negative; height: pixels, NaN = as the text needs, or
%            -1, -2... = share of the space that is left
%            styles: text hint bold button go check edit popup list table;
%            'work' as the first property of a button: its step is shown in the panel
%     w = po_ui('work', fig, what, ...)       the panel below the page: name of the step, its
%                                             settings, progress and time; what: 'start' (name,
%                                             settings), 'restart' (text), 'step' (share),
%                                             'cancel' (true or false), 'finish' (state)
%     l = po_ui('picker', k, multi, share)    list with search box and count
%     t = po_ui('chosen', popup), po_ui('versus', S, classes, list1, list2)   texts for the
%                                             settings of a step
%     t = po_ui('tab', p, name)               tab on the right; returns its panel
%   Callbacks are functions of the page: f(p).  Errors are shown on the page.
    varargout = cell(1, nargout);
    switch action
        case 'page'
            varargout{1} = new_page(varargin{:});
        case 'stack'
            varargout{1} = stack(varargin{:});
        case 'group'
            group(varargin{:});
        case 'add'
            varargout{1} = add(varargin{:});
        case 'picker'
            varargout{1} = picker(varargin{:});
        case 'chosen'
            % text of the chosen line of a popup menu
            q = cellstr(get(varargin{1},'String'));
            varargout{1} = q{get(varargin{1},'Value')};
        case 'versus'
            varargout{1} = versus(varargin{:});
        case 'pickset'
            pick_set(varargin{:});
        case 'picked'
            varargout{1} = find(getappdata(varargin{1},'Chosen'));
        case 'savebox'
            save_box(varargin{:});
        case 'fillsave'
            fill_save(varargin{:});
        case 'tab'
            varargout{1} = tab(varargin{:});
        case 'showtab'
            show_tab(varargin{:});
        case 'tabname'
            b = getappdata(varargin{1},'TabBtn');
            set(b{varargin{2}}, 'String',varargin{3});
        case 'pane'
            varargout{1} = uipanel('Parent',varargin{1}, 'Units','normalized', 'Position', ...
                varargin{2}, 'BorderType','none', 'BackgroundColor','w');
        case 'table'
            varargout{1} = uitable('Parent',varargin{1}, 'Units','normalized', 'Position', ...
                varargin{2}, 'RowName',[], 'ColumnName',{}, 'Data',cell(0,1), 'FontSize',10.5);
        case 'fill'
            fill_table(varargin{:});
        case 'fillresult'
            fill_result(varargin{:});
        case 'show'
            set(varargin{2}, 'Visible',onoff(varargin{3}));
            if strcmp(get(varargin{1},'Visible'),'on')
                layout(varargin{1});
            end
        case 'say'
            say(varargin{:});
        case 'call'
            call(varargin{:});
        case 'work'
            varargout{1} = work(varargin{:});
        case 'state'
            f = ancestor(varargin{1},'figure');
            if nargin > 2
                setappdata(f, 'S', varargin{2});
            else
                varargout{1} = getappdata(f, 'S');
            end
        case 'layout'
            layout(varargin{:});
        case 'frame'
            varargout{1} = frame(varargin{:});
        case 'layoutstack'
            layout_stack(varargin{:});
        case 'file'
            varargout{1} = ask_file(varargin{:});
        case 'cancel'
            error('po:cancel', 'Cancelled.');
        case 'colors'
            varargout{1} = colors();
    end
end

function c = colors()
    c = struct('Page',[.957 .965 .973], 'Side',[.141 .231 .325], 'Top',[.106 .184 .271], 'Go', ...
        [.184 .427 .710], 'Text',[.122 .161 .2], 'Hint',[.322 .376 .427], 'Head',[.2 .306 .408], ...
        'Line',[.835 .863 .890], 'Good',[.10 .498 .216], 'Bad',[.706 .137 .094], 'Light', ...
        [.851 .886 .925], 'Run',[.706 .325 .035]);
end

function s = onoff(tf)
    s = 'off';
    if tf
        s = 'on';
    end
end

% ------------------------------------------------------------------------ pages
function p = new_page(fig, info)
    c = colors();
    p = uipanel('Parent',fig, 'Units','pixels', 'BorderType','none', 'BackgroundColor',c.Page, ...
        'Visible','off', 'Tag',['page_' info.Section]);
    setappdata(p, 'Info',info);
    setappdata(p, 'Head', uicontrol('Parent',p, 'Style','text', 'Units','pixels', 'String', ...
        info.Title, 'FontSize',16, 'FontWeight','bold', 'HorizontalAlignment','left', ...
        'BackgroundColor',c.Page, 'ForegroundColor',c.Text));
    setappdata(p, 'Hint', uicontrol('Parent',p, 'Style','text', 'Units','pixels', 'String', ...
        info.Hint, 'FontSize',11, 'HorizontalAlignment','left', 'BackgroundColor',c.Page, ...
        'ForegroundColor',c.Hint));
    k = stack(p, c.Page);
    setappdata(k, 'Page', p);
    setappdata(p, 'Left', k);
    setappdata(p, 'TabBtn', {});
    setappdata(p, 'TabPane', {});
    setappdata(p, 'Tab', 1);
    if ~info.Wide
        setappdata(p, 'Right', uipanel('Parent',p, 'Units','pixels', 'BorderType','none', ...
            'BackgroundColor',c.Page));
    end
end

function k = stack(parent, color)
    k = uipanel('Parent',parent, 'Units','pixels', 'BorderType','none', 'BackgroundColor',color);
    setappdata(k, 'Items', struct('H',{}, 'Cells',{}, 'W',{}, 'G',{}));
    setappdata(k, 'Groups', {});
    setappdata(k, 'G', 0);
    q = getappdata(parent,'Page');
    if ~isempty(q)
        setappdata(k, 'Page', q);
    end
end

function group(k, name)
    % Start a frame with a title; without a name: end it.
    if nargin < 2
        setappdata(k, 'G', 0);
        return;
    end
    c = colors();
    q = getappdata(k,'Groups');
    q{end+1} = {uicontrol('Parent',k, 'Style','text', 'Units','pixels', 'String',name, ...
        'FontSize',11, 'FontWeight','bold', 'HorizontalAlignment','left', 'BackgroundColor', ...
        get(k,'BackgroundColor'), 'ForegroundColor',c.Head), frame(k)};
    setappdata(k, 'Groups', q);
    setappdata(k, 'G', numel(q));
end

function b = frame(parent)
    c = colors();
    b = uipanel('Parent',parent, 'Units','pixels', 'BorderType','line', 'BackgroundColor','w');
    line_color(b);
end

function line_color(b)
    % Color of the frame; the property was renamed in newer releases.
    c = colors();
    for q = {'HighlightColor','BorderColor'}
        try
            set(b, q{1}, c.Line);
        catch
        end
    end
end

function h = add(k, height, varargin)
    c = colors();
    g = getappdata(k,'G');
    box = k;
    if g > 0
        q = getappdata(k,'Groups');
        box = q{g}{2};
    end
    bg = get(box,'BackgroundColor');
    page = getappdata(k,'Page');
    h = [];
    w = ones(1,numel(varargin));
    for j = 1:numel(varargin)
        s = varargin{j};
        if numel(s) < 2
            s{2} = '';
        end
        if numel(s) > 2 && ~isempty(s{3})
            w(j) = s{3};
        end
        f = [];
        if numel(s) > 3
            f = s{4};
        end
        a = {'Parent',box, 'Units','pixels', 'FontSize',11};
        t = [a {'String',s{2}}];
        switch s{1}
            case 'text'
                x = uicontrol(t{:}, 'Style','text', 'HorizontalAlignment','left', ...
                    'BackgroundColor',bg, 'ForegroundColor',c.Text);
            case 'hint'
                x = uicontrol(t{:}, 'Style','text', 'HorizontalAlignment','left', ...
                    'BackgroundColor',bg, 'ForegroundColor',c.Hint);
            case 'bold'
                x = uicontrol(t{:}, 'Style','text', 'HorizontalAlignment','left', ...
                    'BackgroundColor',bg, 'ForegroundColor',c.Head, 'FontSize',13, ...
                    'FontWeight','bold');
            case 'button'
                x = uicontrol(t{:}, 'Style','pushbutton');
            case 'go'
                x = uicontrol(t{:}, 'Style','pushbutton', 'FontWeight','bold');
                % older macOS versions do not color buttons
                if ~ismac
                    set(x, 'BackgroundColor',c.Go, 'ForegroundColor','w');
                end
            case 'check'
                x = uicontrol(t{:}, 'Style','checkbox', 'BackgroundColor',bg);
            case 'edit'
                x = uicontrol(t{:}, 'Style','edit', 'BackgroundColor','w', ...
                    'HorizontalAlignment','left');
            case 'popup'
                x = uicontrol(t{:}, 'Style','popupmenu', 'BackgroundColor','w');
            case 'list'
                x = uicontrol(t{:}, 'Style','listbox', 'BackgroundColor','w', 'Min',0, 'Max',2, ...
                    'Value',[]);
            case 'table'
                x = uitable(a{:}, 'RowName',[], 'ColumnName',[], 'Data',cell(0,2));
        end
        step = '';
        if strcmp(s{1},'go') || (strcmp(s{1},'button') && ~isempty(po_runtime(s{2})))
            step = s{2};
        end
        if numel(s) > 4
            if strcmp(s{5},'work')
                step = s{2};
                s(5) = [];
            end
        end
        if numel(s) > 4
            set(x, s{5:end});
        end
        if ~isempty(f)
            if ~isempty(step)
                step = regexprep(step, '\.+$', '');
            end
            set(x, 'Callback', @(o,e) po_ui('call', page, f, step));
        end
        if any(strcmp(s{1}, {'button','go'})) && ~isempty(po_runtime(s{2}))
            set(x, 'TooltipString',strtrim([get(x,'TooltipString') ' ' po_runtime(s{2})]));
        end
        h = [h x];  %#ok<AGROW>
    end
    % sizes are given for a font of 9 points; the window uses 11 points
    if height > 0
        height = round(1.22*height)+2*(height < 17);
    end
    w(w < 0) = round(1.22*w(w < 0));
    I = getappdata(k,'Items');
    I(end+1) = struct('H',height, 'Cells',h, 'W',w, 'G',g);
    setappdata(k, 'Items', I);
end

% --------------------------------------------------------------- list with search
function l = picker(k, multi, share)
    if nargin < 3
        share = -1;
    end
    e = add(k, 23, {'text','Search',-44}, {'edit',''});
    l = add(k, share, {'list',''});
    if multi
        h = add(k, 22, {'hint',''}, {'button','All shown',-72}, {'button','None',-50});
        set(h(2), 'Callback',@(o,ev) pick_all(l,true));
        set(h(3), 'Callback',@(o,ev) pick_all(l,false));
    else
        h = add(k, 16, {'hint',''});
    end
    set(e(2), 'Callback',@(o,ev) pick_filter(l), 'TooltipString','Part of the name, then Enter');
    set(l, 'Callback',@(o,ev) pick_click(l));
    setappdata(l, 'Search',e(2));
    setappdata(l, 'Count',h(1));
    setappdata(l, 'Multi',multi);
    setappdata(l, 'Page',getappdata(k,'Page'));
    setappdata(l, 'Items',{});
    setappdata(l, 'Chosen',false(0,1));
    setappdata(l, 'Shown',[]);
    setappdata(l, 'Fcn',[]);
end

function pick_set(l, items, chosen)
    n = numel(items);
    c = false(n,1);
    chosen = chosen(chosen >= 1 & chosen <= n);
    c(chosen) = true;
    setappdata(l, 'Items',items(:));
    setappdata(l, 'Chosen',c);
    pick_filter(l);
    if ~isempty(chosen)
        s = find(getappdata(l,'Shown') >= min(chosen), 1);
        if ~isempty(s)
            set(l, 'ListboxTop',s);
        end
    end
    changed(l);
end

function pick_filter(l)
    t = getappdata(l,'Items');
    w = regexp(strtrim(lower(get(getappdata(l,'Search'),'String'))), '\s+', 'split');
    k = true(numel(t),1);
    q = lower(t);
    for i = 1:numel(w)
        if ~isempty(w{i})
            k = k & ~cellfun('isempty', strfind(q, w{i}));
        end
    end
    s = find(k);
    c = getappdata(l,'Chosen');
    setappdata(l, 'Shown',s);
    set(l, 'Value',[], 'ListboxTop',1);
    set(l, 'String',t(s));
    set(l, 'Value',find(c(s)));
    pick_count(l);
end

function pick_click(l)
    s = getappdata(l,'Shown');
    c = getappdata(l,'Chosen');
    v = get(l,'Value');
    if getappdata(l,'Multi')
        c(s) = false;
    else
        new = v(~c(s(v)));
        if ~isempty(new)
            v = new(1);
        else
            v = v(1:min(1,end));
        end
        c(:) = false;
        set(l, 'Value',v);
    end
    c(s(v)) = true;
    setappdata(l, 'Chosen',c);
    pick_count(l);
    changed(l);
end

function pick_all(l, on)
    s = getappdata(l,'Shown');
    c = false(numel(getappdata(l,'Items')),1);
    if on
        c(s) = true;
    end
    setappdata(l, 'Chosen',c);
    set(l, 'Value',find(c(s)));
    pick_count(l);
    changed(l);
end

function pick_count(l)
    set(getappdata(l,'Count'), 'String', ...
        sprintf('%d of %d selected', sum(getappdata(l,'Chosen')), numel(getappdata(l,'Items'))));
end

function changed(l)
    f = getappdata(l,'Fcn');
    if ~isempty(f)
        p = getappdata(l,'Page');
        try
            f(p);
        catch ME
            say(p, ME.message);
        end
    end
end

% ------------------------------------------------- saving, only for this section
function save_box(p)
    % The results of this section, with check marks and file names, the folder, and the
    % button that writes them.  It stays below the controls when these are scrolled.
    i = getappdata(p,'Info');
    if i.Wide
        k = getappdata(p,'Left');
    else
        c = colors();
        k = stack(p, c.Page);
        setappdata(k, 'Page',p);
        setappdata(p, 'Below',k);
    end
    setappdata(p, 'Msg', add(k, NaN, {'text',''}));
    if isfield(i,'Save') && ~i.Save
        return;
    end
    s = {'button','Save ticked results',1,@write_files,'work','TooltipString', ...
        'Tables are tab-delimited text files (.txt), pictures are PNG files with 300 dpi.'};
    group(k, 'Save the results of this section');
    t = add(k, 52+30*~i.Wide, {'table','',1,[],'TooltipString', ...
        'Click a file name to change it. Tables end in .txt, pictures in .png.'});
    d = {{'text','Folder',-44}, {'edit','',1,@typed_folder,'TooltipString', ...
        'Folder for the files'}, {'button','Choose...',-68,@choose_folder}};
    if i.Wide
        s{3} = -150;
        h = add(k, 25, d{:}, s);
    else
        h = add(k, 25, d{:});
        w = add(k, 26, s, {'text','Pictures',-50}, {'edit','usual size',1,@picture_width,'TooltipString', ...
            'Width of the saved pictures in inches (PNG, 300 dpi). Fonts and lines are scaled with the picture. Usual size: 8 to 13 inches. One journal page: about 7 inches.'});
        setappdata(p, 'Width',w(2:3));
    end
    group(k);
    set(t, 'ColumnEditable',[true false true], 'ColumnFormat',{'logical','char','char'}, ...
        'ColumnName',{'','Result','File name'}, 'CellEditCallback', ...
        @(o,e) renamed(p, e));
    setappdata(p, 'Folder',h(2));
    setappdata(p, 'SaveTable',t);
    setappdata(p, 'SaveKeys',{});
    setappdata(p, 'SaveText',{});
    setappdata(p, 'Typed',cell(0,3));
end

function fill_save(p)
    i = getappdata(p,'Info');
    t = getappdata(p,'SaveTable');
    if isempty(t)
        return;
    end
    set(getappdata(p,'Folder'), 'String',getappdata(ancestor(p,'figure'),'Folder'));
    r = po_output('section', i.Section);
    s = {'','   (saved)'};
    txt = arrayfun(@(x) [x.Text s{1+x.Saved}], r(:), 'UniformOutput', false);
    file = reshape({r.File},[],1);
    if isempty(txt)
        txt = cell(0,1);
        file = txt;
    end
    old = getappdata(p,'SaveKeys');
    keys = {r.Key};
    w = getappdata(p,'Width');
    if ~isempty(w)
        q = any(~cellfun('isempty', regexp({r.File}, '\.png$', 'once'))) ...
            || any(strncmp(keys,'top_',4)) || any(strncmp(keys,'network:',8));
        v = po_output('width');
        if isempty(v)
            v = 'usual size';
        else
            v = sprintf('%g', v);
        end
        set(w(2), 'String',v);
        if ~strcmp(get(w(1),'Visible'), onoff(q))
            set(w, 'Visible',onoff(q));
            layout(p);
        end
    end
    if isequal([txt file], getappdata(p,'SaveText')) && isequal(keys, old)
        return;
    end
    on = true(numel(keys),1);
    d = get(t,'Data');
    for j = 1:min(numel(old), size(d,1))
        if ~d{j,1}
            on(strcmp(keys, old{j})) = false;
        end
    end
    setappdata(p, 'SaveText',[txt file]);
    % names that were typed stay as long as the usual name is the same
    T = getappdata(p,'Typed');
    for j = 1:numel(keys)
        q = find(strcmp(T(:,1), keys{j}), 1);
        if ~isempty(q) && strcmp(T{q,2}, file{j})
            file{j} = T{q,3};
        end
    end
    file = regexprep(file, '^single_pathways/', '');
    set(t, 'Data',[num2cell(on) txt file]);
    setappdata(p, 'SaveKeys',keys);
end

function renamed(p, e)
    % A file name was typed: complete it, or go back to the former one.
    if isempty(e.Indices) || e.Indices(2) ~= 3
        return;
    end
    i = e.Indices(1);
    t = getappdata(p,'SaveTable');
    k = getappdata(p,'SaveKeys');
    q = getappdata(p,'SaveText');
    T = getappdata(p,'Typed');
    j = strcmp(T(:,1), k{i}) & strcmp(T(:,2), q{i,2});
    d = get(t,'Data');
    try
        n = po_output('target', k{i}, d{i,3});
        say(p);
        T = [T(~j,:); {k{i}, q{i,2}, n}];
        setappdata(p, 'Typed',T);
    catch ME
        n = q{i,2};
        if any(j)
            n = T{find(j,1),3};
        end
        say(p, ME.message);
    end
    d{i,3} = regexprep(n, '^single_pathways/', '');
    set(t, 'Data',d);
end

function typed_folder(p)
    d = strtrim(get(getappdata(p,'Folder'),'String'));
    setappdata(ancestor(p,'figure'), 'Folder',d);
end

function choose_folder(p)
    fig = ancestor(p,'figure');
    f = getappdata(fig,'Folder');
    if isempty(f) || ~exist(f,'dir')
        f = pwd;
    end
    f = uigetdir(f, 'Folder for the saved results');
    if isequal(f,0)
        po_ui('cancel');
    end
    setappdata(fig, 'Folder',f);
    set(getappdata(p,'Folder'), 'String',f);
end

function picture_width(p)
    w = getappdata(p,'Width');
    v = str2double(get(w(2),'String'));
    if ~(v >= 1 && v <= 40)
        v = [];
    end
    po_output('width', v);
    if isempty(v)
        set(w(2), 'String','usual size');
    end
end

function write_files(p)
    k = getappdata(p,'SaveKeys');
    d = get(getappdata(p,'SaveTable'),'Data');
    if isempty(k)
        error('po:input', 'There are no results in this section yet.');
    end
    on = cellfun(@(x) logical(x), d(1:numel(k),1));
    if ~any(on)
        error('po:input', 'Tick at least one result.');
    end
    n = [k(on)' d(on,3)];
    to = po_output('targets', k(on), n);
    fig = ancestor(p,'figure');
    if isempty(getappdata(fig,'Folder'))
        choose_folder(p);
    end
    f = getappdata(fig,'Folder');
    there = to(cellfun(@(x) exist(fullfile(f,x),'file') > 0, to));
    if ~isempty(there)
        t = sprintf('%d file(s) are already in %s: %s. Replace them?', numel(there), f, ...
            strjoin(there(1:min(8,end)), ', '));
        if ~strcmp(questdlg(t, 'Replace files?', 'Replace', 'Cancel', 'Cancel'), 'Replace')
            po_ui('cancel');
        end
    end
    work(fig, 'restart', sprintf('%d result(s) to %s', sum(on), f));
    q = po_output('save', k(on), f, n);
    say(p, sprintf('%d result(s) saved in %s: %s.', numel(q), f, strjoin(q, ', ')), true);
end

% ------------------------------------------------------------- what the program is doing
function w = work(fig, what, varargin)
    % The panel below the page.  It stays and shows the last step until the next one starts.
    w = getappdata(fig,'Work');
    c = colors();
    if isempty(w)
        a = {'Units','pixels', 'FontSize',11, 'HorizontalAlignment','left', 'BackgroundColor','w'};
        w = uipanel('Parent',fig, 'Units','pixels', 'BorderType','line', 'BackgroundColor','w', ...
            'Tag','work');
        line_color(w);
        h.State = uicontrol(a{:}, 'Parent',w, 'Style','text', 'String','Ready', 'FontSize',13, ...
            'FontWeight','bold', 'ForegroundColor',c.Hint);
        h.Name = uicontrol(a{:}, 'Parent',w, 'Style','text', 'String','No step is running', ...
            'FontSize',12, 'FontWeight','bold', 'ForegroundColor',c.Head);
        h.Info = uicontrol(a{:}, 'Parent',w, 'Style','text', 'ForegroundColor',c.Hint, 'String', ...
            'Press a button to start. The step and its settings are shown here.');
        h.Bar = uipanel('Parent',w, 'Units','pixels', 'BorderType','line', 'BackgroundColor',c.Light, ...
            'Visible','off');
        h.Fill = uipanel('Parent',h.Bar, 'Units','normalized', 'Position',[0 0 .001 1], ...
            'BorderType','none', 'BackgroundColor',c.Go);
        h.Time = uicontrol(a{:}, 'Parent',w, 'Style','text', 'String','');
        h.Stop = uicontrol('Parent',w, 'Units','pixels', 'FontSize',11, 'Style','pushbutton', ...
            'String','Cancel', 'Visible','off', 'Callback',@(o,e) setappdata(w,'canceling',1));
        h.Clock = tic;
        h.Now = 'Ready';
        h.Text = get(h.Info,'String');
        setappdata(w, 'H',h);
        setappdata(fig, 'Work',w);
    end
    h = getappdata(w,'H');
    switch what
        case 'state'
            w = h.Now;
        case 'place'
            q = varargin{1};
            set(w, 'Position',q);
            W = q(3);
            r = 390;
            set(h.State, 'Position',[14 20 118 26]);
            set(h.Name, 'Position',[136 40 max(50,W-r-150) 22]);
            set(h.Info, 'Position',[136 2 max(50,W-r-150) 38]);
            set(h.Bar, 'Position',[W-r 24 200 18]);
            set(h.Time, 'Position',[W-r+210 22 90 21]);
            set(h.Stop, 'Position',[W-88 19 78 28]);
            show_info(h);
        case 'start'
            set(h.State, 'String','Running', 'ForegroundColor',c.Run);
            set(h.Name, 'String',varargin{1});
            h.Now = 'Running';
            h.Text = varargin{2};
            h.Clock = tic;
            setappdata(w, 'H',h);
            show_info(h);
            set(h.Time, 'String','');
            set(h.Fill, 'Position',[0 0 .001 1]);
            drawnow;
        case 'restart'
            % a file was chosen, now the work begins
            if strcmp(h.Now,'Running')
                if ~isempty(h.Text)
                    h.Text = ['; ' h.Text];
                end
                h.Text = [varargin{1} h.Text];
                h.Clock = tic;
                setappdata(w, 'H',h);
                show_info(h);
                drawnow;
            end
        case 'cancel'
            setappdata(w, 'canceling',[]);
            set([h.Bar h.Stop], 'Visible',onoff(varargin{1}));
            drawnow;
        case 'step'
            set(h.Fill, 'Position',[0 0 max(.001,min(1,varargin{1})) 1]);
            set(h.Time, 'String',seconds_(toc(h.Clock)));
        case 'finish'
            q = struct('Finished',c.Good, 'Cancelled',c.Hint, 'NotFinished',c.Bad);
            set(h.State, 'String',varargin{1}, 'ForegroundColor',q.(strrep(varargin{1},' f','F')));
            set(h.Time, 'String',seconds_(toc(h.Clock)));
            set([h.Bar h.Stop], 'Visible','off');
            h.Now = varargin{1};
            setappdata(w, 'H',h);
    end
end

function show_info(h)
    % The settings in two lines; what does not fit is in the tip.
    q = get(h.Info,'Position');
    t = wrap(h.Text, q(3));
    if numel(t) > 2
        t = [t(1); {[t{2} ' ...']}];
    end
    set(h.Info, 'String',t, 'TooltipString',h.Text);
end

function t = seconds_(s)
    t = sprintf('%.1f s', s);
    if s >= 60
        t = sprintf('%d min %d s', floor(s/60), floor(mod(s,60)));
    end
end

function t = versus(S, classes, a, b)
    % 'treated (n=30) against control (n=30)': the groups chosen in two lists.
    t = cell(1,2);
    q = {a, b};
    for i = 1:2
        c = classes(get(q{i},'Value'));
        t{i} = sprintf('%s (n=%d)', strjoin(reshape(c,1,[]),' + '), sum(ismember(S.Smp.Class, c)));
    end
    t = strjoin(t, ' against ');
end

function t = settings(p)
    % The data and settings of the page in words, from its file ('conditions').
    t = '';
    f = getappdata(p,'Fcn');
    if isempty(f)
        return;
    end
    try
        q = f('conditions', p, getappdata(p,'Level'));
        q = q(~cellfun('isempty', q));
        t = strjoin(reshape(q,1,[]), '; ');
    catch
        % a setting that cannot be read is reported by the step itself
    end
end

% ---------------------------------------------------------------- tabs and tables
function t = tab(p, name)
    r = getappdata(p,'Right');
    b = getappdata(p,'TabBtn');
    q = getappdata(p,'TabPane');
    n = numel(b)+1;
    b{n} = uicontrol('Parent',r, 'Style','togglebutton', 'Units','pixels', 'String',name, ...
        'FontSize',11, 'Callback',@(o,e) show_tab(p, n));
    q{n} = frame(r);
    setappdata(p, 'TabBtn',b);
    setappdata(p, 'TabPane',q);
    t = uipanel('Parent',q{n}, 'Units','normalized', 'Position',[.005 .005 .99 .99], ...
        'BorderType','none', 'BackgroundColor','w');
    show_tab(p, 1);
end

function show_tab(p, n)
    c = colors();
    b = getappdata(p,'TabBtn');
    q = getappdata(p,'TabPane');
    setappdata(p, 'Tab', n);
    for i = 1:numel(b)
        on = i == n;
        set(q{i}, 'Visible',onoff(on));
        if on
            set(b{i}, 'Value',1, 'FontWeight','bold', 'BackgroundColor','w', 'ForegroundColor', ...
                c.Go);
        else
            set(b{i}, 'Value',0, 'FontWeight','normal', 'BackgroundColor',c.Page, ...
                'ForegroundColor',c.Text);
        end
    end
end

function fill_table(t, X, rows, cols, first, limit)
    % Show a matrix or cell array; long tables are cut (the saved file is complete).
    if nargin < 6
        limit = 500;
    end
    if isempty(X)
        set(t, 'Data',cell(0,1), 'ColumnName',{});
        return;
    end
    m = size(X,1);
    n = size(X,2);
    r = 1:min(m,limit);
    k = 1:min(n,60);
    X = X(r,k);
    if isnumeric(X)
        s = regexp(sprintf('%.4g\n', X), '\n', 'split');
        X = reshape(s(1:end-1), numel(r), numel(k));
    end
    D = [reshape(rows(r),[],1) X];
    if m > limit
        D(end+1,:) = [{sprintf('... %d more rows in the saved file', m-limit)} repmat({''},1, ...
            numel(k))];
    end
    w = 8.6*max([cellfun(@numel, D(1:min(end,100),1)); 8])+14;
    set(t, 'Data',{});
    set(t, 'ColumnName',[{first} reshape(cols(k),1,[])], 'ColumnWidth', ...
        [{min(510,w)} widths(cols(k), D(1:min(end,100),2:end))], 'Data',D);
end

function fill_result(t, H, T)
    % A result table as in its file; only the lines that are shown are turned into text.
    m = size(T,1);
    r = min(m,500);
    X = repmat({''}, m, size(T,2));
    X(1:r,:) = po_celltext(H, T(1:r,:), '%.4g', '%.4g');
    fill_table(t, X, arrayfun(@(k) sprintf('%d',k), (1:m)', 'UniformOutput', false), H, 'No.');
    % long texts get a limited width
    w = get(t, 'ColumnWidth');
    c = {'Pathway_name',290; 'Pathway_category',170; 'gene_description',170; 'Chr',56};
    if iscell(w) && m > 0
        for i = 1:size(c,1)
            k = find(strcmp(H, c{i,1}))+1;
            for j = k(k <= numel(w))
                w{j} = min(w{j}, c{i,2});
            end
        end
        w{1} = 56;
        j = find(strcmp(H, 'ensgene'))+1;
        if ~isempty(j) && j <= numel(w)
            w{j} = 180;
        end
        set(t, 'ColumnWidth',w);
    end
end

function w = widths(heads, D)
    % Every column is as wide as its longest text.
    w = cell(1,numel(heads));
    for j = 1:numel(heads)
        n = numel(heads{j});
        q = D(:,j);
        k = cellfun(@ischar, q);
        if any(k)
            n = max(n, max(cellfun(@numel, q(k))));
        end
        w{j} = min(420, max(78, 8.4*n+18));
    end
end

% ------------------------------------------------------------- messages and calls
function say(p, text, good)
    if nargin < 2
        text = '';
    end
    if nargin < 3
        good = false;
    end
    c = colors();
    m = getappdata(p,'Msg');
    if good
        c = c.Good;
    else
        c = c.Bad;
    end
    set(m, 'String',text, 'ForegroundColor',c);
    layout(p);
end

function call(p, f, step)
    % Runs a button: one at a time, errors are shown on the page.
    % step: name of a processing step, shown with its settings in the panel below the page.
    if nargin < 3
        step = '';
    end
    fig = ancestor(p,'figure');
    if ~isempty(getappdata(fig,'Busy'))
        return;
    end
    setappdata(fig, 'Busy',1);
    say(p);
    set(fig, 'Pointer','watch');
    if ~isempty(step)
        i = getappdata(p,'Info');
        work(fig, 'start', [i.Title ': ' step], settings(p));
    end
    drawnow;
    state = 'Finished';
    try
        f(p);
    catch ME
        state = 'Not finished';
        if strcmp(ME.identifier, 'po:cancel')
            state = 'Cancelled';
        end
        if ishghandle(p)
            say(p, ME.message);
            if isempty(regexp(ME.identifier, '^(po:|$)', 'once'))
                setappdata(fig, 'LastError',ME);
            end
        end
    end
    if ishghandle(fig)
        if ~isempty(step)
            work(fig, 'finish', state);
        end
        setappdata(fig, 'Busy',[]);
        set(fig, 'Pointer','arrow');
        f = getappdata(fig,'Refresh');
        f(fig);
    end
end

function f = ask_file(filter, name, multi)
    % One file name, or a cell array with multi = true.
    if nargin < 3
        multi = false;
    end
    m = {'off','on'};
    [f, d] = uigetfile(filter, name, 'MultiSelect',m{1+multi});
    if isequal(f,0)
        po_ui('cancel');
    end
    if ischar(f)
        f = {f};
    end
    q = findall(0, 'Type','figure', 'Tag','PathOlogistMain');
    if ~isempty(q)
        work(q(1), 'restart', ['File: ' strjoin(f, ', ')]);
    end
    f = cellfun(@(x) fullfile(d,x), f, 'UniformOutput', false);
    if ~multi
        f = f{1};
    end
end

% ------------------------------------------------------------------------- layout
function layout(p)
    % Place everything on a page for its present size (pixels).
    q = get(p,'Position');
    w = q(3);
    h = q(4);
    if w < 50 || h < 50
        return;
    end
    i = getappdata(p,'Info');
    t = getappdata(p,'Hint');
    n = 20*fit_text(t, w-40);
    set(getappdata(p,'Head'), 'Position',[18 h-40 w-36 30]);
    set(t, 'Position',[18 max(1,h-44-n) w-36 n]);
    y = h-50-n;
    k = getappdata(p,'Left');
    if i.Wide
        f = getappdata(p,'Place');
        f(p, w, y);
        return;
    end
    l = min(430, round(.36*w));
    % the save box below the controls
    v = getappdata(p,'Below');
    b = 0;
    if ~isempty(v)
        set(v, 'Position',[16 8 l 100]);
        b = min(need(v), round(.6*(y-8)));
        set(v, 'Position',[16 8 l max(20,b)]);
        layout_stack(v);
        b = b+6;
    end
    set(k, 'Position',[16 8+b l max(20,y-8-b)]);
    layout_stack(k);
    r = getappdata(p,'Right');
    W = max(50,w-l-40);
    H = max(50,y-8);
    set(r, 'Position',[l+26 8 W H]);
    b = getappdata(p,'TabBtn');
    u = getappdata(p,'TabPane');
    x = 1;
    d = cellfun(@(z) 8.8*numel(get(z,'String'))+32, b);
    d = min(d, d*(W-2)/max(sum(d),1));
    for j = 1:numel(b)
        set(b{j}, 'Position',[x H-31 max(10,floor(d(j))-2) 30]);
        x = x+floor(d(j));
        set(u{j}, 'Position',[1 1 W-2 H-33]);
    end
    po_fitfonts(findall(r, 'Type','uipanel'));
end

function t = wrap(s, w)
    % Text broken into lines that fit a field of w pixels.
    if ischar(s)
        s = cellstr(s);
    end
    if isempty(s)
        t = {};
        return;
    end
    n = max(12, floor(w/7.7));
    t = {};
    for i = 1:numel(s)
        l = '';
        q = regexp(s{i}, '\s+', 'split');
        for j = 1:numel(q)
            if isempty(l)
                l = q{j};
            elseif numel(l)+1+numel(q{j}) <= n
                l = [l ' ' q{j}];  %#ok<AGROW>
            else
                t{end+1,1} = l;
                l = q{j};
            end
        end
        t{end+1,1} = l;
    end
    if numel(t) == 1 && isempty(t{1})
        t = {};
    end
end

function n = fit_text(h, w)
    % Break the text of a label to its width; returns the number of lines.
    % a new text was set
    if ~isappdata(h,'Full') || ~isequal(get(h,'String'), getappdata(h,'Broken'))
        setappdata(h, 'Full', get(h,'String'));
    end
    t = wrap(getappdata(h,'Full'), w);
    n = numel(t);
    if n == 0
        t = '';
    end
    set(h, 'String',t);
    setappdata(h, 'Broken',get(h,'String'));
end

function H = need(k)
    % Height that the rows of a stack need (rows of a fixed height or as high as their text).
    q = get(k,'Position');
    I = getappdata(k,'Items');
    H = 0;
    g = [];
    for i = 1:numel(I)
        if ~strcmp(get(I(i).Cells(1),'Visible'),'on')
            continue;
        end
        h = I(i).H;
        if isnan(h)
            h = fit_text(I(i).Cells(1), q(3)-8-14*(I(i).G > 0));
            if h == 0
                continue;
            end
            h = 2+20*h;
        end
        H = H+h+5;
        g(end+1) = I(i).G;  %#ok<AGROW>
    end
    H = H+37*numel(unique(g(g > 0)))+2;
end

function layout_stack(k, narrow)
    % Rows from top to bottom.  If they do not fit into the window, a scroll bar appears
    % (narrow: its place is kept free).
    if nargin < 2
        narrow = false;
    end
    q = get(k,'Position');
    w = q(3)-20*narrow;
    H = q(4);
    bar_ = getappdata(k,'Bar');
    I = getappdata(k,'Items');
    G = getappdata(k,'Groups');
    n = numel(I);
    if n == 0
        return;
    end
    gap = 5;
    see = false(1,n);
    ht = zeros(1,n);
    g = [I.G];
    for i = 1:n
        see(i) = strcmp(get(I(i).Cells(1),'Visible'),'on');
        ht(i) = I(i).H;
        if isnan(ht(i))
            ht(i) = 2+20*fit_text(I(i).Cells(1), w-8-14*(g(i) > 0));
            see(i) = see(i) && ht(i) > 0;
        end
    end
    u = unique(g(see & g > 0));
    % small window
    if sum(ht(see & ht > 0))+gap*sum(see)+37*numel(u) > H
        gap = 2;
    end
    used = sum(ht(see & ht > 0)) + gap*sum(see) + 37*numel(u);
    s = -sum(ht(see & ht < 0));
    low = 55*ones(1,n);
    for i = find(see & ht < 0)
        if strcmp(get(I(i).Cells(1),'Type'),'uicontrol') ...
            && strcmp(get(I(i).Cells(1),'Style'),'text')
            low(i) = 0;
        end
    end
    left = max(sum(low(see & ht < 0)), H-used);
    for i = find(see & ht < 0)
        ht(i) = -ht(i)*left/s;
    end
    over = sum(ht(see))+gap*sum(see)+37*numel(u)-H;
    if over > 2 && ~narrow
        layout_stack(k, true);
        return;
    end
    up = 0;
    if over > 2
        if isempty(bar_)
            bar_ = uicontrol('Parent',k, 'Style','slider', 'Units','pixels', 'Value',1, ...
                'Callback',@(o,e) layout_stack(k));
            setappdata(k, 'Bar',bar_);
        end
        set(bar_, 'Position',[w+4 1 15 H-2], 'Visible','on', 'SliderStep', ...
            min(1, [.2 .8]*H/over));
        up = (1-get(bar_,'Value'))*over;
    elseif ~isempty(bar_)
        set(bar_, 'Value',1, 'Visible','off');
    end
    for j = 1:numel(G)
        on = any(u == j);
        set(G{j}{1}, 'Visible',onoff(on));
        set(G{j}{2}, 'Visible',onoff(on));
    end
    y = H+up;
    i = 1;
    while i <= n
        if ~see(i)
            i = i+1;
            continue;
        end
        if g(i) == 0
            y = y-ht(i);
            row(I(i), 0, y, w, ht(i));
            y = y-gap;
            i = i+1;
            continue;
        end
        m = find(see & g == g(i));
        b = sum(ht(m))+gap*(numel(m)-1)+10;
        set(G{g(i)}{1}, 'Position',[3 y-21 w-6 20]);
        set(G{g(i)}{2}, 'Position',[1 y-24-b w-1 max(4,b)]);
        z = b-5;
        for j = m
            z = z-ht(j);
            row(I(j), 7, z, w-15, ht(j));
            z = z-gap;
        end
        y = y-24-b-gap-3;
        i = max(m)+1;
    end
end

function row(r, x, y, w, h)
    % One row of controls next to each other.
    f = r.W < 0;
    n = numel(r.W);
    W = zeros(1,n);
    W(f) = -r.W(f);
    W(~f) = max(10, (w-6*(n-1)-sum(W(f)))*r.W(~f)/max(sum(r.W(~f)),eps));
    for j = 1:n
        d = 0;
        if n > 1 && strcmp(get(r.Cells(j),'Type'),'uicontrol') ...
            && strcmp(get(r.Cells(j),'Style'),'text')
            d = 4;
        end
        set(r.Cells(j), 'Position',[x y max(4,W(j)) max(4,h-d)]);
        if strcmp(get(r.Cells(j),'Type'),'uitable') && size(get(r.Cells(j),'ColumnEditable'),2) == 3
            u = max(50, floor((W(j)-78)/2));
            set(r.Cells(j), 'ColumnWidth',{30 u u});
        end
        x = x+W(j)+6;
    end
end
