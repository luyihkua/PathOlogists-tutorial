function r = pg_files(action, p, level)  %#ok<INUSD>
%PG_FILES  Input: raw counts, sample metadata, saved up/down values, pathway activity,
%   pathway consistency, gene annotation, pathway annotation.  Replaces LOADDATA_GUI.
    r = [];
    switch action
        case 'info'
            r = struct('Title','Data files', 'Section','files', 'Wide',true, 'Hint', ...
                'Start with a raw count matrix and the metadata of the samples (in any order). The other files are optional: saved up/down values or pathway scores let you continue an earlier analysis; your own annotation replaces or extends the built-in one.');
        case 'build'
            build(p);
        case 'conditions'
            r = conditions(p);
        case 'enter'
            show(p);
        case 'kind'
            k = {'auto','ensembl','symbol','entrez'};
            t = names();
            i = find(strcmp(k, level), 1);
            r = 'own gene annotation';
            if ~isempty(i)
                r = t{i};
            end
    end
end

function t = names()
    t = {'Detect automatically','Ensembl gene ID','Gene symbol','Entrez gene ID'};
end

function build(p)
    h = struct();
    T = {'raw','Raw gene expression', ...
        'Raw counts, genes x samples, tab or comma separated (featureCounts, HTSeq, nf-core/rnaseq). Not TPM, FPKM or CPM.'; 'meta', ...
        'Sample metadata','Sample names, condition and any other columns.'; 'udp', ...
        'Up/down normalized data', ...
        'Saved UDP.txt: probability of the "up" state, 0 to 1, genes x samples.'; 'act', ...
        'Pathway activity','Saved pathway_activity.txt: 0 to 1, pathways x samples.'; 'con', ...
        'Pathway consistency', ...
        'Saved pathway_consistency.txt: same pathways and samples.'; 'gene','Gene annotation', ...
        'Built-in: human, mouse, rat. Custom file: GTF or table.'; 'path', ...
        'Pathway annotation', ...
        'Built-in database, own files (BioPAX Level 3, KEGG KGML, 12-column table), or both.'};
    for i = 1:7
        b = po_ui('frame', p);
        k = po_ui('stack', b, 'w');
        setappdata(k, 'Page',p);
        po_ui('add', k, 21, {'bold',T{i,2}});
        h.([T{i,1} 'Box']) = k;
        h.([T{i,1} 'Hint']) = po_ui('add', k, NaN, {'hint',T{i,3}});
        switch T{i,1}
            case 'raw'
                h.load = po_ui('add', k, 29, {'go','Load raw counts...',1,@load_counts});
            case 'meta'
                po_ui('add', k, 29, {'go','Load sample metadata...',1,@load_meta, ...
                    'TooltipString','Text or CSV file. The samples can be in any order; they are matched by name.'});
                q = po_ui('add', k, 24, {'text','Condition column',-108}, ...
                    {'popup',{'(choose a column)'},1,@condition,'TooltipString', ...
                    'Metadata column with the condition or group of every sample. It is used for sample QC, the differential expression test, pathway tests, GSEA and heatmaps.'});
                h.cond = q(2);
                po_ui('add', k, 26, {'button','Edit table...',1,@(p) open_(p,'samples'), ...
                    'TooltipString','All columns; name conditions by hand.'}, ...
                    {'button','Batch effect...',1,@(p) open_(p,'batch'),'TooltipString', ...
                    'Optional: correct the counts for a known batch.'});
            case 'udp'
                po_ui('add', k, 26, {'button','Load up/down values...',1,@load_udp,'work'});
            case 'act'
                po_ui('add', k, 26, {'button','Load activity...',1,@(p) load_score(p,'activity'),'work'});
            case 'con'
                po_ui('add', k, 26, {'button','Load consistency...',1, ...
                    @(p) load_score(p,'consistency'),'work'});
            case 'gene'
                q = po_ui('add', k, 24, {'popup',names(),1.5,@set_ids}, ...
                    {'popup',{'Detect species','Human','Mouse','Rat'},1,@species, ...
                    'TooltipString','Species of the gene IDs and of the built-in pathways.'});
                h.ids = q(1);
                h.species = q(2);
                po_ui('add', k, 26, {'button','Load custom annotation file...',1,@own_genes,'work', ...
                    'TooltipString','GTF/GFF file, table with a header (gene ID, symbol, entrez, chr, description), or two columns (row name, Entrez ID); human, mouse or rat. What is missing is taken from the built-in table. See examples/gene_annotation_*.txt.'});
                h.entrez = po_ui('add', k, 19, {'check','Entrez Gene IDs in all steps',1, ...
                    @set_ids,'Value',1,'TooltipString', ...
                    'One row per NCBI Entrez Gene ID in the gene and the pathway analysis. Without it, the gene analysis keeps the rows of the file.'});
            case 'path'
                B = po_loaddb('sources');
                h.db = po_ui('add', k, 24, {'popup',B(:,2),1,@database,'TooltipString', ...
                    'Database that comes with the program.'});
                po_ui('add', k, 26, {'button','Load own files...',1,@own_paths,'work'}, ...
                    {'button','Databases...',1,@(p) open_(p,'databases'),'TooltipString', ...
                    'All options, where to get pathway files, and the check that they are complete.'});
        end
        po_ui('add', k, -1, {'text',''});
        h.([T{i,1} 'State']) = po_ui('add', k, NaN, {'text','Not loaded'});
        h.([T{i,1} 'Plot']) = uipanel('Parent',b, 'Units','pixels', 'BorderType','none', ...
            'BackgroundColor','w');
        h.Cards{i} = {b, k, h.([T{i,1} 'Plot'])};
    end
    h.Files = {'auto','ensembl','symbol','entrez'};
    setappdata(p, 'H',h);
    setappdata(p, 'Place',@place);
    po_ui('add', getappdata(p,'Left'), 26, {'button','Clear all data',-120,@wipe}, {'text','',1});
end

function place(p, w, y)
    h = getappdata(p,'H');
    m = getappdata(p,'Msg');
    b = 188;
    if ~isempty(m) && ~isempty(get(m,'String'))
        b = 214;
    end
    k = getappdata(p,'Left');
    set(k, 'Position',[16 6 w-32 b]);
    po_ui('layoutstack', k);
    H = (y-b-26)/3*[1.04 .94 1.02];
    T = cumsum(H+8);
    R = [1 1 2 2 2 3 3];
    C = [0 1 0 1 2 0 1];
    N = [2 3 2];
    for i = 1:7
        q = h.Cards{i};
        W = (w-32-10*(N(R(i))-1))/N(R(i));
        x = 16+C(i)*(W+10);
        set(q{1}, 'Position',[x y-T(R(i))+4 W max(20,H(R(i)))]);
        l = round((.52+.10*(i == 2)+.04*(R(i) == 2))*W);
        g = H(R(i));
        set(q{2}, 'Position',[10 5 l max(10,g-10)]);
        po_ui('layoutstack', q{2});
        set(q{3}, 'Position',[l+16 5 max(10,W-l-24) max(10,g-12)]);
    end
end

function state(p, k, text, on, varargin)
    h = getappdata(p,'H');
    c = po_ui('colors');
    f = c.Hint;
    if on
        f = c.Good;
    end
    set(h.([k 'State']), 'String',text, 'ForegroundColor',f);
    % what is loaded stands in place of the description of the file
    s = {'on','off'};
    set(h.([k 'Hint']), 'Visible',s{1+(on > 0)});
    po_ui('layoutstack', h.([k 'Box']));
    if isempty(varargin)
        varargin = {'none'};
    end
    po_card(h.([k 'Plot']), varargin{:});
end

function show(p)
    S = po_ui('state', p);
    h = getappdata(p,'H');
    n = numel(S.Rows);
    m = numel(S.Cols);
    w = {'from file','calculated here'};
    if isempty(S.Y)
        state(p, 'raw', 'Not loaded', false);
    else
        l = sum(S.Y,1);
        t = sprintf('%d genes, %d samples; %.1f to %.1f million reads; %.1f%% zero counts', n, ...
            m, min(l)/1e6, max(l)/1e6, 100*mean(S.Y(:) == 0));
        if ~isempty(S.Remarks)
            t = {t; ['Note: ' strjoin(S.Remarks,' ')]};
        end
        state(p, 'raw', t, true, 'bars', l/1e6, 'library size (million)');
    end
    show_meta(p, S, h);
    if isempty(S.U)
        state(p, 'udp', 'Not loaded', false);
    else
        state(p, 'udp', sprintf('%d genes, %d samples (%s)', size(S.U), w{1+in_memory('udp')}), ...
            true, 'hist', S.U(S.U > 0), 'up/down probability, non-zero');
    end
    a = {'act','con'; 'A','C'; 'activity','consistency'};
    for i = 1:2
        X = S.(a{2,i});
        if isempty(X)
            state(p, a{1,i}, 'Not loaded', false);
        else
            state(p, a{1,i}, sprintf('%d pathways, %d samples (%s)', size(X), w{2-S.FromFile}), ...
                true, 'hist', X, a{3,i});
        end
    end
    if n == 0
        state(p, 'gene', 'Built-in: human, mouse and rat genes (Ensembl)', true);
    else
        t = '';
        f = numel(S.File.Rows);
        e = numel(unique(S.Links(:,2)));
        if e < .3*f
            t = '. Check the choice above.';
        end
        k = pg_files('kind', [], S.Kind);
        if strcmp(k,'own gene annotation')
            k = 'Own file';
        end
        state(p, 'gene', sprintf('%s; %s; %d of %d rows used as Entrez genes%s', k, ...
            S.Db.Species, e, f, t), e >= .3*f, 'share', e, f);
    end
    D = S.Db;
    f = numel(D.Files);
    t = D.Label;
    B = po_loaddb('sources');
    set(h.db, 'String',B(:,2), 'Value',find(strcmp(B(:,1), D.Source)));
    if f > 0
        t = sprintf('%d own file(s)', f);
        if D.BuiltIn
            t = ['Built-in + ' t];
        end
    end
    state(p, 'path', sprintf('%s: %d pathways, %d interactions', t, numel(D.Names), ...
        numel(unique(D.DB(:,11)))), true, 'sources', D.Names);
    po_ui('layout', p);
end

function show_meta(p, S, h)
    % Metadata card: columns to choose the condition from, samples per condition.
    w = S.MetaWait;
    c = S.Meta.Names;
    g = '';
    if isfield(S.Role,'Class')
        g = S.Role.Class;
    end
    if ~isempty(w)
        c = w.Columns;
        g = w.Condition;
    end
    v = S.Smp.Class;
    t = [{'(choose a column)'} reshape(c,1,[])];
    i = find(strcmp(c, g), 1);
    if isempty(i)
        i = 0;
    end
    if ~isempty(v) && i == 0
        t{end+1} = '(typed in the table)';
        i = numel(t)-1;
    end
    set(h.cond, 'Value',1);
    set(h.cond, 'String',t(:), 'Value',1+i);
    if ~isempty(w)
        state(p, 'meta', sprintf('%d lines, %d columns read. The samples are matched when the counts are loaded.', ...
            w.Rows, numel(c)), true);
    elseif ~isempty(v)
        u = unique(v(:))';
        e = '';
        if numel(u) > 4
            e = ' ...';
        end
        state(p, 'meta', sprintf('%d samples, %d metadata columns, %d conditions: %s%s', ...
            numel(v), numel(c), numel(u), strjoin(u(1:min(4,end)), ', '), e), true, 'groups', v);
    elseif ~isempty(c) || any(structfun(@(x) ~isempty(x), S.Smp))
        state(p, 'meta', sprintf('%d samples, %d metadata columns. Now choose the condition column.', ...
            max(numel(S.Cols)*isempty(S.MCols), numel(S.MCols)), numel(c)), false);
    else
        r = S.Remarks(strncmp(S.Remarks, 'The metadata file', 17));
        if isempty(r)
            r = {'Not loaded'};
        end
        state(p, 'meta', r{1}, false);
    end
end

function load_meta(p)
    S = po_session('samples', po_ui('state',p), ...
        po_ui('file', {'*.txt;*.tsv;*.csv;*.tab','Tables'; '*.*','All files'}, 'Sample metadata'));
    po_ui('state', p, S);
    show(p);
    if ~isempty(S.MetaWait)
        po_ui('say', p, 'Metadata read. The samples are matched when the counts are loaded.', true);
        return;
    end
    c = S.MCols;
    if isempty(c)
        c = S.Cols;
    end
    t = 'Now choose the condition column.';
    u = unique(S.Smp.Class);
    if ~isempty(u)
        t = ['Condition: ' strjoin(reshape(u(1:min(6,end)),1,[]), ', ') '.'];
    end
    po_ui('say', p, sprintf('%d metadata columns for %d samples. %s', numel(S.Meta.Names), ...
        numel(c), t), true);
end

function condition(p)
    S = po_ui('state',p);
    h = getappdata(p,'H');
    c = S.Meta.Names;
    if ~isempty(S.MetaWait)
        c = S.MetaWait.Columns;
    end
    i = get(h.cond,'Value')-1;
    if i > numel(c)
        return;
    end
    n = '';
    if i > 0
        n = c{i};
    end
    try
        S = po_session('designate', S, 'Class', n);
    catch ME
        show(p);
        rethrow(ME);
    end
    po_ui('state', p, S);
    show(p);
    t = 'No condition column chosen.';
    if i > 0
        t = sprintf('Condition: column "%s".', n);
        u = unique(S.Smp.Class);
        if ~isempty(u)
            t = sprintf('Condition: column "%s", %d conditions: %s.', n, numel(u), ...
                strjoin(reshape(u(1:min(8,end)),1,[]), ', '));
        end
    end
    po_ui('say', p, t, true);
end

function open_(p, name)
    f = ancestor(p, 'figure');
    g = getappdata(f, 'Open');
    g(f, name);
end

function tf = in_memory(key)
    % Results loaded from a file are not in the store.
    r = po_output('list');
    tf = any(strcmp({r.Key}, key));
end

function i = chosen(p)
    h = getappdata(p,'H');
    i = h.Files{get(h.ids,'Value')};
end

function S = choices(p)
    % Species and gene IDs as chosen on the page.
    S = po_ui('state',p);
    h = getappdata(p,'H');
    t = {'','human','mouse','rat'};
    S.Species = t{get(h.species,'Value')};
    S.UseEntrez = get(h.entrez,'Value') > 0;
end

function species(p)
    % Another species: its genes and its pathways.
    S = choices(p);
    if ~isempty(S.Rows)
        set_ids(p);
        return;
    end
    if ~isempty(S.Species) && ~strcmp(S.Species, S.Db.Species)
        D = S.Db;
        s = D.Source;
        if strcmp(s,'original') && ~strcmp(S.Species,'human')
            s = 'all';
        end
        S = po_session('annotation', S, D.Files, D.BuiltIn, S.Repair, s, D.MaxSub, S.Species);
    end
    po_ui('state', p, S);
    show(p);
end

function load_counts(p)
    f = po_ui('file', {'*.txt;*.tsv;*.tab;*.csv','Tables'; '*.*','All files'}, 'Raw count matrix');
    S = po_session('counts', choices(p), f, chosen(p));
    po_ui('state', p, S);
    show(p);
    t = 'Next: Gene analysis.';
    if isempty(S.Smp.Class)
        t = 'Next: load the sample metadata and choose the condition column.';
    end
    po_ui('say', p, sprintf('Loaded %d genes x %d samples. %s', numel(S.Rows), numel(S.Cols), ...
        t), true);
end

function set_ids(p)
    S = choices(p);
    if isempty(S.Rows)
        po_ui('state', p, S);
        return;
    end
    po_ui('state', p, po_session('ids', S, chosen(p)));
    show(p);
    po_ui('say', p, 'Gene annotation changed. Results that depended on it were dropped.', true);
end

function own_genes(p)
    f = po_ui('file', {'*.gtf;*.gtf.gz;*.gff;*.gff3;*.txt;*.tsv;*.csv','Annotation'; '*.*', ...
        'All files'}, 'Gene annotation');
    [i, e, y, k] = po_readgenes(f);  %#ok<ASGLU>
    S = choices(p);
    if ~isempty(S.Rows)
        po_ui('state', p, po_session('ids', S, f));
    end
    h = getappdata(p,'H');
    j = find(strcmp(h.Files, f), 1);
    if isempty(j)
        [d, a, b] = fileparts(f);  %#ok<ASGLU>
        h.Files{end+1} = f;
        j = numel(h.Files);
        set(h.ids, 'String',[cellstr(get(h.ids,'String')); {[a b]}]);
        setappdata(p, 'H',h);
    end
    set(h.ids, 'Value',j);
    show(p);
    t = '';
    if isempty(S.Rows)
        t = ' It is used for the next count matrix.';
    end
    po_ui('say', p, sprintf('%d genes in the file (%s).%s', numel(i), k, t), true);
end

function load_udp(p)
    S = choices(p);
    had = ~isempty(S.Y);
    S = po_session('udp', S, po_ui('file', {'*.txt;*.tsv','Text files'; '*.*','All files'}, ...
        'Up/down values'), chosen(p));
    po_ui('state', p, S);
    show(p);
    t = '';
    if had && isempty(S.Y)
        t = ' The counts did not fit and were removed.';
    end
    po_ui('say', p, sprintf('Up/down values loaded: %d genes x %d samples.%s', numel(S.Rows), ...
        numel(S.Cols), t), true);
end

function load_score(p, w)
    S = po_session('score', po_ui('state',p), w, ...
        po_ui('file', {'*.txt;*.tsv','Text files'; '*.*','All files'}, ['Pathway ' w]));
    po_ui('state', p, S);
    show(p);
    po_ui('say', p, sprintf('Pathway %s loaded: %d pathways, %d samples.', w, numel(S.Names), ...
        numel(S.MCols)), true);
end

function [q, back] = databases(p)
    % The page with all options of the pathway databases, without leaving this one.
    f = ancestor(p,'figure');
    g = getappdata(f,'Open');
    q = g(f,'databases');
    back = onCleanup(@() g(f,'files'));
end

function own_paths(p)
    [q, back] = databases(p);
    t = pg_databases('files', q);
    clear back;
    show(p);
    po_ui('say', p, t, true);
end

function database(p)
    h = getappdata(p,'H');
    i = get(h.db,'Value');
    [q, back] = databases(p);
    k = getappdata(q,'H');
    set(k.db, 'Value',i);
    set(k.keep, 'Value',1);
    S = po_ui('state',p);
    try
        t = pg_databases('use', q, {S.Db.Files});
    catch ME
        show(p);
        rethrow(ME);
    end
    clear back;
    show(p);
    po_ui('say', p, t, true);
end

function wipe(p)
    n = po_output('unsaved');
    if n > 0 && ~strcmp(questdlg(sprintf('%d result(s) are in memory only and will be lost.', ...
        n), 'Results not saved', 'Clear', 'Cancel', 'Cancel'), 'Clear')
        return;
    end
    po_ui('state', p, po_session('clear', po_ui('state',p)));
    setappdata(ancestor(p,'figure'), 'Project','');
    show(p);
    po_ui('say', p, 'All data cleared.', true);
end

function t = conditions(p)
    % The data and settings of a step in words, shown while it runs.
    S = po_ui('state',p);
    h = getappdata(p,'H');
    c = '';
    if ~isempty(S.Smp.Class)
        c = ['condition: ' po_ui('chosen', h.cond)];
    end
    n = '';
    if ~isempty(S.Rows)
        n = [sprintf('%d genes x %d samples', numel(S.Rows), numel(S.Cols)) ' in memory'];
    end
    w = {'rows as in the file','one row per Entrez Gene ID'};
    t = {['Gene IDs: ' po_ui('chosen', h.ids)], ['species: ' po_ui('chosen', h.species)], ...
        w{1+(get(h.entrez,'Value') > 0)}, c, n};
end
