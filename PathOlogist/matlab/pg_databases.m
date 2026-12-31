function r = pg_databases(action, p, level)  %#ok<INUSD>
%PG_DATABASES  Input: pathway databases and own pathway files (PO_LOADDB).
    r = [];
    switch action
        case 'info'
            r = struct('Title','Pathway databases', 'Section','databases', 'Hint', ...
                'Choose the database that comes with the program, or load pathway files. Every interaction needs its inputs, its enzymes or regulators (activating or inhibiting) and its outputs with their genes; the tab "Completeness" shows whether a file provides them.');
        case 'build'
            build(p);
        case 'conditions'
            r = conditions(p);
        case 'enter'
            show(p);
        case 'files'
            r = read_files(p);   % the button on the page "Data files"
        case 'use'
            r = use(p, level{:});
    end
end

function build(p)
    k = getappdata(p,'Left');
    B = po_loaddb('sources');
    po_ui('group', k, 'Built-in database');
    h.db = po_ui('add', k, 24, {'popup',B(:,2),1,@change});
    h.repair = po_ui('add', k, 19, {'check','Repair typing errors (original database)',1, ...
        @change,'TooltipString', ...
        '90 rows of the original database: 15 misspelled roles and 75 malformed gene links. Off = database exactly as supplied.'});
    h.map = po_ui('add', k, NaN, {'hint',mapping([])});
    po_ui('group', k);
    po_ui('group', k, 'Own files');
    po_ui('add', k, 29, {'go','Load pathway files...',1, ...
        @(p) po_ui('say', p, read_files(p), true),'TooltipString', ...
        'BioPAX Level 3 (.owl, .owl.gz, Reactome biopax.zip), KEGG KGML (.xml), 12-column table (.txt).'});
    h.keep = po_ui('add', k, 19, {'check','Use them together with the built-in database',1, ...
        @change,'Value',1});
    h.rule = po_ui('add', k, 19, {'check','Reactome: only pathways with own reactions',1, ...
        @change,'Value',1,'TooltipString', ...
        'A pathway is used if it has biochemical reactions of its own and at most this many pathways inside (counted at all levels). Off: also those that only group other pathways. Pathways of diseases and drugs are never used (tab "Left out").'});
    q = po_ui('add', k, 24, {'text','Pathways inside, at most',-150}, {'edit','2',1,@change});
    h.sub = q(2);
    po_ui('add', k, 26, {'button','Remove own files',1,@(p) po_ui('say', p, use(p, {}), true)});
    po_ui('group', k);
    po_ui('group', k, 'Update the built-in databases');
    T = po_pathdb('table', 'sources', 8);
    h.src = T(2:end,:);
    i = find(~cellfun('isempty', h.src(:,6)));
    h.adr = h.src(i,6);
    h.pick = po_ui('add', k, 24, {'popup',h.src(i,1),1,[]});
    po_ui('add', k, 26, {'button','Open web address',1,@web_,'TooltipString', ...
        'The address of the source chosen above opens in your web browser; then load the downloaded file.'}, ...
        {'button','Check for newer versions',1.3,@look,'work','TooltipString', ...
        'Asks reactome.org and rest.ensembl.org for their present release.'});
    po_ui('add', k, 26, {'button','Update from the web (Reactome)',1,@(p) renew(p,''), ...
        'TooltipString','Downloads biopax.zip of the present release (several minutes) and makes the built-in pathways of human, mouse and rat again.'});
    po_ui('add', k, 26, {'button','Update from files (Reactome, KEGG)...',1,@(p) renew(p, ...
        po_ui('file', {'*.zip;*.owl;*.gz;*.xml','Pathway files'; '*.*','All files'}, ...
        'Files of Reactome (biopax.zip, .owl) or KEGG (hsa*.xml)', true)),'TooltipString', ...
        'Reactome: biopax.zip or Homo_sapiens.owl of a newer release. KEGG: KGML files of human (hsa*.xml), one or several. The built-in tables are changed; the former file is kept in data/previous. See the tab "Accepted files".'});
    po_ui('group', k);
    po_ui('add', k, -1, {'text',''});
    F = po_versions('formats');
    h.t5 = po_ui('table', po_ui('tab', p, 'Accepted files'), [0 0 1 1]);
    set(h.t5, 'ColumnName',strrep(F(1,:),'_',' '), 'ColumnWidth',{208 336 160 212 400 300}, ...
        'Data',wrap_(F(2:end,:), [24 40 15 25 48 35]));
    t = po_ui('tab', p, 'Sources');
    h.t1 = po_ui('table', t, [0 0 1 1]);
    t = po_ui('tab', p, 'Versions');
    h.t4 = po_ui('table', t, [0 0 1 1]);
    t = po_ui('tab', p, 'In use');
    h.t2 = po_ui('table', t, [0 0 1 1]);
    t = po_ui('tab', p, 'Completeness');
    h.t3 = po_ui('table', t, [0 0 1 1]);
    t = po_ui('tab', p, 'Left out');
    F = po_pathdb('table', 'excluded', 4);
    set(po_ui('table', t, [0 0 1 1]), 'ColumnName',F(1,[2 1 3 4]), 'ColumnWidth',{520 160 90 220}, ...
        'Data',F(2:end,[2 1 3 4]));
    set(h.t1, 'ColumnName',T(1,:), 'ColumnWidth',{204 288 360 126 312 396 504 504}, 'Data',h.src);
    h.shown = {};
    setappdata(p, 'H',h);
    versions(p);
end

function versions(p)
    h = getappdata(p,'H');
    T = po_versions('table');
    k = [2 3 5 8 4 6 7 9 10];
    set(h.t4, 'ColumnName',strrep(T(1,k),'_',' '), 'ColumnWidth', ...
        {288 126 132 192 114 156 102 504 396}, 'RowName',{}, 'Data',T(2:end,k));
end

function look(p)
    t = po_versions('check');
    versions(p);
    po_ui('showtab', p, 3);
    po_ui('say', p, [strjoin(t,'; ') '.'], true);
end

function renew(p, f)
    % Put another release of Reactome, or maps of KEGG, into the built-in pathways.
    S = po_ui('state',p);
    h = getappdata(p,'H');
    w = ancestor(p,'figure');
    set(w, 'Pointer','watch');
    po_ui('say', p, 'Updating the pathways. Reactome takes several minutes.', true);
    drawnow;
    done = onCleanup(@() set(w, 'Pointer','arrow'));
    t = po_versions('update', f);
    clear done;
    versions(p);
    B = po_loaddb('sources');
    set(h.db, 'String',B(:,2));
    if S.Db.BuiltIn && ~S.Db.Old
        use(p, S.Db.Files);
    end
    po_ui('showtab', p, 3);
    po_ui('say', p, t, true);
end

function show(p)
    S = po_ui('state',p);
    h = getappdata(p,'H');
    D = S.Db;
    B = po_loaddb('sources');
    o = {'off','on'};
    set(h.db, 'Value',find(strcmp(B(:,1), D.Source)));
    set(h.repair, 'Value',S.Repair, 'Enable',o{1+D.Old});
    set(h.keep, 'Value',D.BuiltIn, 'Enable',o{1+~isempty(D.Files)});
    set(h.map, 'String',mapping(S));
    k = {D.Label, D.BuiltIn, D.Files, D.MaxSub, D.Repaired};
    if isequal(k, h.shown)
        return;
    end
    h.shown = k;
    setappdata(p, 'H',h);
    [C, V, H] = po_checkpathways(D);
    H = strrep(H, '_', ' ');
    set(h.t2, 'ColumnName',[{'Source','Pathways'} H(3:7)], 'ColumnWidth', ...
        {168 96 108 192 120 120 108}, 'Data',V);
    set(h.t3, 'ColumnName',H, 'ColumnWidth',{396 108 96 180 114 114 102 72 360}, 'Data',C);
end

function t = use(p, files)
    % Read the database and the files as chosen on the page; returns the message.
    h = getappdata(p,'H');
    S = po_ui('state',p);
    B = po_loaddb('sources');
    s = B{get(h.db,'Value'),1};
    m = Inf;
    if get(h.rule,'Value')
        m = str2double(get(h.sub,'String'));
        if ~(m >= 0 && m == floor(m))
            set(h.sub,'String','2');
            error('po:input','The number of pathways inside must be 0, 1, 2 ...');
        end
    end
    f = ancestor(p,'figure');
    set(f, 'Pointer','watch');
    drawnow;
    done = onCleanup(@() set(f, 'Pointer','arrow'));
    try
        S = po_session('annotation', S, files, get(h.keep,'Value') > 0 || isempty(files), ...
            get(h.repair,'Value') > 0 && strcmp(s,'original'), s, m);
    catch ME
        show(p);
        rethrow(ME);
    end
    po_ui('state', p, S);
    show(p);
    D = S.Db;
    F = D.Formats;
    q = arrayfun(@(i) sprintf('%s (%s): %d pathways, %d interactions', F{i,:}), 1:size(F,1), ...
        'UniformOutput', false);
    t = '';
    if ~isempty(q)
        t = ['Read: ' strjoin(q,'; ') '. '];
    end
    x = sum(D.Skipped,1);
    if any(x)
        t = sprintf('%sLeft out: %d pathway entries without own reactions, %d with more pathways inside, %d of diseases or drugs. ', ...
            t, x);
    end
    t = sprintf('%sIn use: %d pathways', t, numel(D.Names));
    if D.Repaired > 0
        t = sprintf('%s, %d rows repaired', t, D.Repaired);
    end
    if D.NoId > 0
        t = sprintf('%s; %d molecules of your files have no Entrez Gene ID or known gene symbol and are skipped (tab Completeness)', ...
            t, D.NoId);
    end
    t = [t '. Pathway scores have to be calculated again.'];
end

function t = mapping(S)
    % How the count matrix and the pathways are joined.
    t = 'Genes are matched by NCBI Entrez Gene ID, in the count matrix and in all databases';
    if isempty(S)
        t = [t ': 00000 genes in the pathways, 00000 of them in your data.'];
        return;
    end
    g = regexp(strjoin(unique(S.Db.DB(:,6))', ' '), 'LL:([A-Za-z0-9]+)', 'tokens');
    g = unique(cellfun(@(x) x{1}, g, 'UniformOutput', false));
    t = sprintf('%s: %d genes in the pathways', t, numel(g));
    if ~isempty(S.Links)
        t = sprintf('%s, %d of them in your data', t, sum(ismember(g, S.Links(:,2))));
    end
    t = [t '.'];
end

function change(p)
    S = po_ui('state',p);
    po_ui('say', p, use(p, S.Db.Files), true);
end

function t = read_files(p)
    t = use(p, po_ui('file', {'*.xml;*.kgml;*.owl;*.owl.gz;*.zip;*.txt;*.tsv','Pathways'; '*.*', ...
        'All files'}, 'Pathway files (one or more)', true));
end

function web_(p)
    h = getappdata(p,'H');
    a = h.adr{get(h.pick,'Value')};
    web(a, '-browser');
    po_ui('say', p, ['Opened in the web browser: ' a], true);
end

function T = wrap_(F, n)
    % Long texts continue in the next lines of the table (n: characters per column).
    T = cell(0,size(F,2));
    for i = 1:size(F,1)
        R = repmat({''}, 1, size(F,2));
        for j = 1:size(F,2)
            q = regexp(F{i,j}, ' ', 'split');
            k = 1;
            R{1,j} = q{1};
            for w = q(2:end)
                if numel(R{k,j})+1+numel(w{1}) > n(j)
                    k = k+1;
                    if k > size(R,1)
                        R(k,:) = {''};
                    end
                    R{k,j} = w{1};
                else
                    R{k,j} = [R{k,j} ' ' w{1}];
                end
            end
        end
        T = [T; R; repmat({''}, 1, size(F,2))];  %#ok<AGROW>
    end
    T(end,:) = [];
end

function t = conditions(p)
    % The data and settings of a step in words, shown while it runs.
    S = po_ui('state',p);
    h = getappdata(p,'H');
    a = {'own files replace the built-in database', ...
        'own files are used together with the built-in database'};
    b = {'Reactome: all pathways', ...
        ['Reactome: pathways with own reactions, at most ' get(h.sub,'String') ' pathways inside']};
    t = {sprintf('%d pathways in use', numel(S.Db.Names)), a{1+(get(h.keep,'Value') > 0)}, ...
        b{1+(get(h.rule,'Value') > 0)}, 'without disease and drug pathways'};
end
