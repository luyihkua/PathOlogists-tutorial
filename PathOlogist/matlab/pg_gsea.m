function r = pg_gsea(action, p, level)  %#ok<INUSD>
%PG_GSEA  Gene analysis: gene set enrichment and its two dot plots.
    r = [];
    switch action
        case 'info'
            r = struct('Title','Enrichment (GSEA)', 'Section','gsea', 'Hint', ...
                'All genes of the differential expression test, ranked from highest to lowest, are compared with gene sets: the pathways of the pathway annotation or your own .gmt file. Positive scores: activated in the first group; negative scores: suppressed.');
        case 'build'
            k = getappdata(p,'Left');
            po_ui('group', k, 'Gene sets');
            h.src = po_ui('add', k, 24, ...
                {'popup',{'Pathway annotation in use','Own .gmt file...'},1,@pick});
            s = 'Genes of the pathway that are in the ranked list. Usual limits: 10 to 500.';
            b = po_ui('add', k, 23, {'text','Pathway size: min'}, ...
                {'edit','10',-46,[],'TooltipString',s}, {'text','max',-28}, ...
                {'edit','500',-46,[],'TooltipString',s});
            h.lo = b(2);
            h.hi = b(4);
            po_ui('add', k, NaN, {'hint','Pathways with fewer or more measured genes are not tested.'});
            po_ui('group', k, 'Rank genes by');
            h.rk = po_ui('add', k, 24, ...
                {'popup',{'Moderated t statistic (limma)','log2 fold change', ...
                '-log10(p) with the sign of the fold change'}});
            po_ui('group', k);
            h.go = po_ui('add', k, 31, {'go','Run GSEA',1,@calc});
            po_ui('group', k, 'Dot plots (no significance limit)');
            b = po_ui('add', k, 23, {'text','Top',-28}, {'edit','20',-46}, ...
                {'text','gene sets of each'});
            h.n = b(2);
            h.by = po_ui('add', k, 24, ...
                {'popup',{'Strongest NES first (+ or -)','Smallest p value first'}});
            h.b1 = po_ui('add', k, 26, {'button','Dot plot: activated',1,@(p) dots(p,'activated'),'work'});
            h.b2 = po_ui('add', k, 26, ...
                {'button','Dot plot: suppressed',1,@(p) dots(p,'suppressed'),'work'});
            po_ui('group', k);
            po_ui('add', k, -1, {'text',''});
            h.activated = po_ui('tab', p, 'Activated');
            h.suppressed = po_ui('tab', p, 'Suppressed');
            t = po_ui('tab', p, 'All gene sets');
            h.t = po_ui('table', t, [0 .54 1 .46]);
            h.plot = po_ui('pane', t, [0 0 1 .53]);
            set(h.t, 'CellSelectionCallback',@(o,e) row(p,e));
            h.Files = {''};
            h.res = -1;
            setappdata(p, 'H',h);
        case 'conditions'
            r = conditions(p);
        case 'enter'
            S = po_ui('state',p);
            h = getappdata(p,'H');
            o = {'off','on'};
            set(h.go, 'Enable',o{1+~isempty(S.Deg)});
            set([h.b1 h.b2], 'Enable',o{1+~isempty(S.Gsea)});
            if ~isequal(S.Gsea, h.res)
                present(p);
            end
            if isempty(S.Deg)
                po_ui('say', p, 'Run the differential expression test first.');
            end
    end
end

function pick(p)
    h = getappdata(p,'H');
    n = cellstr(get(h.src,'String'));
    v = get(h.src,'Value');
    if v < numel(n)
        return;
    end
    set(h.src, 'Value',1);
    f = po_ui('file', {'*.gmt;*.txt','Gene sets (*.gmt)'; '*.*','All files'}, 'Gene sets (.gmt)');
    q = po_readgmt(f);
    [d, a, b] = fileparts(f);  %#ok<ASGLU>
    h.Files{end+1} = f;
    set(h.src, 'String',[n(1:end-1); {[a b]}; n(end)], 'Value',v);
    setappdata(p, 'H',h);
    po_ui('say', p, sprintf('%d gene sets in the file.', numel(q)), true);
end

function [n, by] = top(h)
    n = round(str2double(get(h.n,'String')));
    if ~(n >= 1 && n <= 60)
        error('po:input', 'Enter a whole number of gene sets from 1 to 60.');
    end
    b = {'NES','pvalue'};
    by = b{get(h.by,'Value')};
end

function calc(p)
    S = po_ui('state',p);
    h = getappdata(p,'H');
    k = {'t','logFC','signed_p'};
    [n, by] = top(h);
    o = struct('File',h.Files{get(h.src,'Value')}, 'Rank',k{get(h.rk,'Value')}, 'MinSize', ...
        round(str2double(get(h.lo,'String'))), 'MaxSize',round(str2double(get(h.hi,'String'))));
    w = po_waitbar('Running GSEA...');
    done = onCleanup(@() po_closebar(w));
    S = po_session('gsea', S, o, w);
    clear done;
    if isempty(S)
        po_ui('cancel');
    end
    S = po_session('dotplots', S, [], n, by);
    po_ui('state', p, S);
    present(p);
    v = S.Gsea.Values;
    po_ui('say', p, sprintf('%d gene sets tested: %d activated, %d suppressed in %s; %d with adjusted p below 0.05. Kept in memory until you save it below.', ...
        size(v,1), sum(v(:,3) > 0), sum(v(:,3) < 0), S.Gsea.Compared, sum(v(:,5) < .05)), true);
end

function dots(p, w)
    S = po_ui('state',p);
    h = getappdata(p,'H');
    [n, by] = top(h);
    S = po_session('dotplots', S, w, n, by);
    po_ui('state', p, S);
    k = paint(p, w);
    po_ui('showtab', p, 1+strcmp(w,'suppressed'));
    po_ui('say', p, sprintf('%d %s gene sets shown. Kept in memory until you save it below.', k, ...
        w), true);
end

function k = paint(p, w)
    S = po_ui('state',p);
    h = getappdata(p,'H');
    k = 0;
    if isempty(S.Gsea) || ~isfield(S.Dots, w)
        po_clear(h.(w));
        return;
    end
    d = S.Dots.(w);
    k = numel(po_dotplot(S.Gsea, d.Sign, d.Top, d.By, h.(w)));
end

function present(p)
    S = po_ui('state',p);
    h = getappdata(p,'H');
    G = S.Gsea;
    h.res = G;
    setappdata(p, 'H',h);
    paint(p,'activated');
    paint(p,'suppressed');
    o = {'on','off'};
    set([h.b1 h.b2], 'Enable',o{1+isempty(G)});
    if isempty(G)
        po_ui('fill', h.t, [], {}, {}, '');
        po_clear(h.plot);
        return;
    end
    c = [3 4 5 6 1 8 9 2];
    n = min(500, numel(G.Names));
    s = regexp(sprintf('%.4g\n', G.Values(1:n,c)), '\n', 'split');
    s = reshape(s(1:end-1), n, numel(c));
    y = cellfun(@(k) strjoin(G.Symbols(k)','/'), G.Core(1:n), 'UniformOutput', false);
    X = repmat({''}, numel(G.Names), numel(c)+1);
    X(1:n,:) = [s y(:)];
    po_ui('fill', h.t, X, G.Names, [G.Cols(c) {'Core genes'}], 'Gene set');
    po_gseaplot(G, 1, h.plot);
end

function row(p, e)
    h = getappdata(p,'H');
    if isempty(e.Indices) || ~isstruct(h.res)
        return;
    end
    r = e.Indices(1,1);
    if r <= min(500, numel(h.res.Names))
        po_gseaplot(h.res, r, h.plot);
    end
end

function t = conditions(p)
    % The data and settings of a step in words, shown while it runs.
    S = po_ui('state',p);
    h = getappdata(p,'H');
    D = S.Deg;
    t = {sprintf('%d ranked genes, %s against %s', size(D.Values,1), D.Names2{:}), ...
        ['gene sets: ' po_ui('chosen', h.src)], ['size ' get(h.lo,'String') ' to ' ...
        get(h.hi,'String')], ['ranked by ' po_ui('chosen', h.rk)], ['top ' get(h.n,'String') ...
        ' in the dot plots'], sprintf('seed %d', S.Seed)};
end
