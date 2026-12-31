function r = pg_project(action, p, level)  %#ok<INUSD>
%PG_PROJECT  Input: one file with all inputs and results (PO_PROJECT).
%   Shows what is in memory, what can be calculated now, and what is missing first.
%   The buttons "Save project" and "Load project" of the header use this section.
    r = [];
    switch action
        case 'info'
            r = struct('Title','Project file', 'Section','project', 'Wide',true, 'Save',false, 'Hint', ...
                'Saves everything of this analysis in one file: the loaded inputs, all processed data and results that are in memory, the settings and the random seed. Load the file later, also on another computer or in the Python version, and continue where you stopped.');
        case 'build'
            k = getappdata(p,'Left');
            po_ui('add', k, 31, {'go','Save project...',-140,@save_}, ...
                {'go','Load project...',-140,@load_}, {'text','',1});
            h.now = po_ui('add', k, NaN, {'hint',' '});
            h.t = po_ui('add', k, -1, {'table',''});
            set(h.t, 'ColumnName',{'Layout','Data','State','Contents'}, 'ColumnWidth', ...
                {150 420 130 620});
            setappdata(p, 'H',h);
            setappdata(p, 'Place',@place);
        case 'conditions'
            r = conditions(p);
        case 'enter'
            show(p);
        case 'save'
            save_(p);
        case 'load'
            load_(p);
    end
end

function place(p, w, y)
    k = getappdata(p,'Left');
    set(k, 'Position',[16 8 w-32 max(60,y-8)]);
    po_ui('layoutstack', k);
end

function show(p)
    h = getappdata(p,'H');
    f = getappdata(ancestor(p,'figure'),'Project');
    t = 'No project file yet.';
    if ~isempty(f)
        t = ['Project file: ' f '.'];
    end
    n = po_output('unsaved');
    if n > 0
        t = sprintf('%s %d new result(s) since the last save.', t, n);
    end
    set(h.now, 'String',t);
    set(h.t, 'Data',po_project('contents', po_ui('state',p)));
    po_ui('layout', p);
end

function save_(p)
    fig = ancestor(p,'figure');
    f = getappdata(fig,'Project');
    if isempty(f)
        f = 'PathOlogist_project.mat';
    end
    [n, d] = uiputfile({'*.mat','PathOlogist project (*.mat)'}, ...
        'Save the project: all inputs and results in one file', f);
    if isequal(n,0)
        po_ui('cancel');
    end
    po_ui('work', fig, 'restart', ['File: ' n]);
    f = po_project('save', po_ui('state',p), fullfile(d,n));
    setappdata(fig, 'Project',f);
    show(p);
    q = dir(f);
    po_ui('say', p, sprintf('Project saved: %s (%.1f MB).', f, q.bytes/1e6), true);
end

function load_(p)
    n = po_output('unsaved');
    if n > 0 && ~strcmp(questdlg(sprintf('%d result(s) are in memory only and will be lost.', ...
        n), 'Results not saved', 'Load', 'Cancel', 'Cancel'), 'Load')
        po_ui('cancel');
    end
    f = po_ui('file', {'*.mat','PathOlogist project (*.mat)'; '*.*','All files'}, ...
        'Load a project');
    po_ui('state', p, po_project('load', po_ui('state',p), f));
    fig = ancestor(p,'figure');
    setappdata(fig, 'Project',f);
    g = getappdata(fig,'Renew');
    g(fig);
    show(p);
    T = po_project('contents', po_ui('state',p));
    S = po_ui('state',p);
    r = S.Remarks(strncmp(S.Remarks,'This project was made before',28));
    if isempty(r)
        r = {'Continue with any section.'};
    end
    po_ui('say', p, sprintf('Project loaded: %s. %d kinds of data are in memory (list above). %s', ...
        f, sum(strcmp(T(:,3),'in memory')), r{1}), true);
end

function t = conditions(p)
    % The data and settings of a step in words, shown while it runs.
    S = po_ui('state',p);
    n = 'no expression data in memory';
    if ~isempty(S.Rows)
        n = sprintf('%d genes x %d samples', numel(S.Rows), numel(S.Cols));
    end
    t = {n, sprintf('%d results in memory', numel(po_output('list'))), sprintf('seed %d', S.Seed)};
end
