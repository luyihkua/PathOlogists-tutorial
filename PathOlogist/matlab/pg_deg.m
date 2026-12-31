function r = pg_deg(action, p, level)  %#ok<INUSD>
%PG_DEG  Gene analysis: differential expression test (limma-voom algorithm), volcano plot,
%   scatter plot of the chosen gene, heatmap.
    r = [];
    switch action
        case 'info'
            r = struct('Title','Differential expression test', 'Section','deg', 'Hint', ...
                'Differential gene expression between two groups with the limma-voom algorithm, for the genes that passed the gene filter (Normalize and transform): voom weights, linear model per gene, empirical Bayes moderated t test. Click a gene in the table to see its scatter plot.');
        case 'build'
            k = getappdata(p,'Left');
            po_ui('group', k, 'Compare');
            po_ui('add', k, 15, {'text','This group'}, {'text','against (reference)'});
            b = po_ui('add', k, -1, {'list',''}, {'list',''});
            h.g1 = b(1);
            h.g2 = b(2);
            h.zr = po_ui('add', k, 19, {'check','Keep zero counts at 0 in this test',1,[], ...
                'TooltipString','Off: limma-voom adds 0.5 to every count, so a zero count becomes a low log2 value. On: zero counts enter the test as 0 of the normalized matrix. This departs from limma.'});
            b = po_ui('add', k, 23, {'text','Batch',-42}, ...
                {'popup',{'not used','in the model (raw counts)','batch-corrected counts'},1, ...
                [],'TooltipString','Known batch (Input, Batch correction). In the model: the groups are compared within the batches, on the raw counts; this is what limma recommends. Corrected counts: p values can be too small if the groups are unevenly spread over the batches.'});
            h.bt = b(2);
            h.was = {-1};
            po_ui('group', k, 'Selected genes (colors, heatmap)');
            b = po_ui('add', k, 23, {'text','Adjusted p below'}, {'edit','0.05',-70,@cut});
            h.fdr = b(2);
            b = po_ui('add', k, 23, {'text','log2 fold change, at least (+/-)'}, ...
                {'edit','1',-70,@cut});
            h.lfc = b(2);
            po_ui('group', k);
            h.go = po_ui('add', k, 31, {'go','Run differential expression test',1,@calc});
            po_ui('group', k, 'Heatmap');
            b = po_ui('add', k, 23, {'text','Best',-32}, {'edit','50',-50}, ...
                {'text','genes',-40}, {'check','Cluster',1,[],'Value',1});
            h.n = b(2);
            h.cl = b(4);
            h.hb = po_ui('add', k, 26, {'button','Draw heatmap',1,@heat});
            po_ui('group', k);
            h.vo = po_ui('tab', p, 'Volcano plot');
            t = po_ui('tab', p, 'Table and scatter plot');
            a = {'Parent',t, 'Units','normalized', 'FontSize',11, 'BackgroundColor','w', ...
                'HorizontalAlignment','left'};
            uicontrol(a{:}, 'Style','text', 'String','Gene', 'Position',[.01 .945 .06 .04]);
            h.find = uicontrol(a{:}, 'Style','edit', 'String','', 'Position',[.07 .945 .22 .045], ...
                'TooltipString','Symbol or gene ID, then Enter', 'Callback', ...
                @(o,e) po_ui('call', p, @search));
            uicontrol(a{:}, 'Style','text', 'Position',[.31 .945 .68 .04], 'String', ...
                'symbol or gene ID, or click a line of the table; its scatter plot is shown below');
            h.t = po_ui('table', t, [0 .5 1 .435]);
            h.plot = po_ui('pane', t, [0 0 1 .49]);
            set(h.t, 'CellSelectionCallback',@(o,e) row(p,e));
            h.hp = po_ui('tab', p, 'Heatmap');
            h.tr = po_ui('tab', p, 'Mean-variance trend');
            h.classes = {-1};
            h.res = -1;
            setappdata(p, 'H',h);
        case 'conditions'
            r = conditions(p);
        case 'enter'
            S = po_ui('state',p);
            h = getappdata(p,'H');
            q = {S.BatchCol, isempty(S.Batch)};
            if ~isequal(q, h.was)
                h.was = q;
                setappdata(p, 'H',h);
                set(h.bt, 'Value',1+~isempty(S.BatchCol));
            end
            c = unique(S.Smp.Class(:));
            if isempty(c)
                c = {};
            end
            m = po_genes('missing', S);
            ok = ~isempty(S.Y) && numel(c) > 1 && isempty(m);
            o = {'off','on'};
            set(h.go, 'Enable',o{1+ok});
            if ~isequal(h.classes, c)
                h.classes = c;
                setappdata(p, 'H',h);
                for q = [h.g1 h.g2]
                    set(q, 'Value',[]);
                    set(q, 'String',c);
                end
                if numel(c) > 1
                    set(h.g1, 'Value',2);
                    set(h.g2, 'Value',1);
                end
            end
            if ~isequal(S.Deg, h.res)
                present(p);
            end
            if ~ok
                if isempty(S.Y)
                    po_ui('say', p, 'Load raw counts first (Input); saved up/down values are not enough.');
                elseif numel(c) > 1
                    po_ui('say', p, m);
                else
                    po_ui('say', p, 'Enter a condition with at least two groups first (Input, Sample metadata).');
                end
            end
    end
end

function [q, f] = cutoffs(h)
    q = str2double(get(h.fdr,'String'));
    f = str2double(get(h.lfc,'String'));
    if ~(q > 0 && q <= 1)
        error('po:input', 'The adjusted p value must lie between 0 and 1.');
    end
    if ~(f >= 0)
        error('po:input', 'The log2 fold change must be 0 or larger.');
    end
end

function calc(p)
    S = po_ui('state',p);
    h = getappdata(p,'H');
    c = h.classes(:);
    a = c(get(h.g1,'Value'));
    b = c(get(h.g2,'Value'));
    if isempty(a) || isempty(b)
        error('po:input', 'Choose at least one condition on each side.');
    end
    [q, f] = cutoffs(h);
    m = {'no','model','corrected'};
    S = po_session('deg', S, struct('Group1',{a}, 'Group2',{b}, ...
        'KeepZero',get(h.zr,'Value') > 0, 'Lfc',f, 'Fdr',q, 'Batch',m{get(h.bt,'Value')}));
    po_ui('state', p, S);
    present(p);
    told(p, S.Deg);
end

function told(p, D)
    u = po_degdirection(D);
    po_ui('say', p, sprintf('%d genes tested (%d left out by the gene filter). Selected: %d higher and %d lower in %s. Batch: %s. Kept in memory until you save it below.', ...
        numel(u), D.Filtered, sum(u > 0), sum(u < 0), D.Names2{1}, D.Batch), true);
end

function cut(p)
    S = po_ui('state',p);
    if isempty(S.Deg)
        return;
    end
    [q, f] = cutoffs(getappdata(p,'H'));
    S = po_session('cutoffs', S, q, f);
    po_ui('state', p, S);
    present(p);
    told(p, S.Deg);
end

function present(p)
    S = po_ui('state',p);
    h = getappdata(p,'H');
    D = S.Deg;
    h.res = D;
    setappdata(p, 'H',h);
    o = {'on','off'};
    set(h.hb, 'Enable',o{1+isempty(D)});
    if isempty(D)
        for q = [h.vo h.plot h.hp h.tr]
            po_clear(q);
        end
        po_ui('fill', h.t, [], {}, {}, '');
        return;
    end
    set(h.fdr, 'String',sprintf('%g',D.Fdr));
    set(h.lfc, 'String',sprintf('%g',D.Lfc));
    po_volcano(D, h.vo);
    po_viewtrend(D, h.tr);
    [H, T] = po_degtable(D);
    po_ui('fillresult', h.t, H, T);
    po_viewdeg(D, S.DegShown, h.plot);
    if isfield(S.Heat,'heatmap_deg')
        po_heatmap(S.Heat.heatmap_deg, h.hp);
    else
        po_clear(h.hp);
    end
end

function row(p, e)
    h = getappdata(p,'H');
    if isempty(e.Indices) || ~isstruct(h.res)
        return;
    end
    r = e.Indices(1,1);
    if r <= min(500, size(h.res.Values,1))
        scatter_(p, r);
    end
end

function search(p)
    h = getappdata(p,'H');
    t = strtrim(get(h.find,'String'));
    if ~isempty(t)
        i = scatter_(p, t);
        po_ui('say', p, sprintf('Gene %d of the table.', i), true);
    end
end

function i = scatter_(p, gene)
    % Expression of the chosen gene in every sample.
    h = getappdata(p,'H');
    [S, i] = po_session('showgene', po_ui('state',p), gene);
    po_ui('state', p, S);
    po_viewdeg(S.Deg, i, h.plot);
    po_ui('fillsave', p);
end

function heat(p)
    S = po_ui('state',p);
    h = getappdata(p,'H');
    n = round(str2double(get(h.n,'String')));
    if ~(n >= 2)
        error('po:input', 'Enter a whole number of genes, at least 2.');
    end
    S = po_session('degheatmap', S, n, get(h.cl,'Value') > 0);
    po_ui('state', p, S);
    H = S.Heat.heatmap_deg;
    po_heatmap(H, h.hp);
    po_ui('showtab', p, 3);
    some = isempty(strfind(H.Title,'none passes'));
    t = '';
    if ~some
        t = ' No gene passes the cut-offs, so the genes with the smallest p values are shown.';
    end
    po_ui('say', p, sprintf('%d genes x %d samples. Kept in memory until you save it below.%s', ...
        size(H.X), t), some);  %#ok<STREMP>
end

function t = conditions(p)
    % The data and settings of a step in words, shown while it runs.
    S = po_ui('state',p);
    h = getappdata(p,'H');
    z = {'','zero counts stay at 0'};
    t = {sprintf('%d genes x %d samples', numel(S.Genes.Rows), numel(S.Cols)), ...
        po_ui('versus', S, h.classes, h.g1, h.g2), 'limma-voom, moderated t test', ...
        ['batch: ' po_ui('chosen', h.bt)], z{1+(get(h.zr,'Value') > 0)}, ...
        sprintf('selected: adjusted p below %s and |log2FC| at least %s', get(h.fdr,'String'), ...
        get(h.lfc,'String'))};
end
