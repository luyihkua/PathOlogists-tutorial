function r = pg_gene(action, p, level)  %#ok<INUSD>
%PG_GENE  Gene analysis: one gene over all samples, its fit and its pathways.
    r = [];
    switch action
        case 'info'
            r = struct('Title','Single gene', 'Section','gene', 'Hint', ...
                'Expression, up/down probability and fitted distributions of one gene, and the pathways it belongs to.');
        case 'build'
            k = getappdata(p,'Left');
            po_ui('group', k, 'Choose one');
            h.pw = po_ui('picker', k, false, -1);
            po_ui('group', k);
            setappdata(h.pw, 'Fcn',@gene);
            h.keep = po_ui('add', k, 31, {'go','Keep this gene for saving',1,@keep});
            h.plot = po_ui('tab', p, 'Profile');
            h.t = po_ui('table', po_ui('tab', p, 'Pathways with this gene'), [0 0 1 1]);
            h.key = {};
            h.rows = [];
            h.sets = {};
            setappdata(p, 'H',h);
        case 'enter'
            S = po_ui('state',p);
            h = getappdata(p,'H');
            o = {'off','on'};
            h.rows = po_genes('rows', S);
            setappdata(p, 'H',h);
            on = ~isempty(h.rows);
            set(h.keep, 'Enable',o{1+on});
            if ~on
                po_ui('say', p, po_genes('missing', S));
            elseif isempty(S.U)
                po_ui('say', p, 'The up/down probability is added when it has been calculated (Pathway analysis, Gene up/down states).', ...
                    true);
            end
            k = {S.Rows, S.Symbols, h.rows, numel(S.Db.Names), S.Db.Label};
            if isequal(k, h.key)
                gene(p);
                return;
            end
            h.key = k;
            [h.names, h.sets] = po_genesets(S.Db);
            setappdata(p, 'H',h);
            if ~on
                po_ui('pickset', h.pw, {}, []);
            else
                po_ui('pickset', h.pw, po_genelabel(S.Rows(h.rows), S.Symbols(h.rows)), 1);
            end
    end
end

function gene(p)
    S = po_ui('state',p);
    h = getappdata(p,'H');
    i = po_ui('picked', h.pw);
    if isempty(i) || isempty(h.rows)
        po_clear(h.plot);
        po_ui('fill', h.t, [], {}, {}, '');
        return;
    end
    i = h.rows(i(1));
    po_viewgene(S, i, h.plot);
    e = str2double(S.Entrez{i});
    k = find(cellfun(@(g) any(g == e), h.sets));
    n = h.names(k);
    v = repmat({''}, numel(k), 1);
    [tf, j] = ismember(lower(n), S.Names);
    if ~isempty(S.A)
        v(tf) = arrayfun(@(q) sprintf('%.3f', mean(S.A(q,:))), j(tf), 'UniformOutput', false);
    end
    po_ui('fill', h.t, [reshape(po_category(n, S.Db.Cats),[],1) v], n, ...
        {'Pathway_category','Mean_activity'}, 'Pathway_name');
    po_ui('tabname', p, 2, sprintf('Pathways with this gene (%d)', numel(k)));
end

function keep(p)
    h = getappdata(p,'H');
    i = po_ui('picked', h.pw);
    if isempty(i)
        error('po:input', 'Choose one gene.');
    end
    po_session('keepgene', po_ui('state',p), h.rows(i(1)));
    po_ui('say', p, 'Picture and values kept in memory until you save them below.', true);
end
