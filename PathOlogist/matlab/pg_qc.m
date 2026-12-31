function r = pg_qc(action, p, level)  %#ok<INUSD>
%PG_QC  Gene analysis: sample QC (heatmap of the samples, PCA, measures per sample).
    r = [];
    switch action
        case 'info'
            r = struct('Title','Sample QC', 'Section','qc', 'Hint', ...
                'Checks the samples on the normalized expression before the analysis: the profiles of all samples against each other, principal components (PCA), and measures per sample. Samples of one condition should lie together. A red mark means more than 3 robust standard deviations below the median: look at this sample, it is not removed.');
        case 'build'
            k = getappdata(p,'Left');
            po_ui('group', k, 'Heatmap of the samples');
            h.how = po_ui('add', k, 24, ...
                {'popup',{'Pearson correlation','Spearman correlation','Euclidean distance'},1, ...
                [],'TooltipString','Calculated for every pair of samples from the genes that passed the gene filter.'});
            po_ui('group', k, 'Principal components');
            b = po_ui('add', k, 23, {'text','Most variable genes'}, {'edit','500',-60});
            h.top = b(2);
            h.sc = po_ui('add', k, 19, {'check','Scale genes to the same variance'});
            po_ui('group', k);
            h.go = po_ui('add', k, 31, {'go','Run sample QC',1,@calc});
            po_ui('group', k, 'Look');
            b = po_ui('add', k, 24, {'text','Color by',-52}, {'popup',{'(one color)'},1,@look});
            h.by = b(2);
            h.nm = po_ui('add', k, 19, {'check','Show sample names',1,@look});
            po_ui('group', k);
            h.note = po_ui('add', k, NaN, {'hint',''});
            po_ui('add', k, -1, {'text',''});
            h.heat = po_ui('tab', p, 'Sample heatmap');
            h.p12 = po_ui('tab', p, 'PC1 vs PC2');
            h.p23 = po_ui('tab', p, 'PC2 vs PC3');
            h.share = po_ui('tab', p, 'Variance');
            t = po_ui('tab', p, 'QC per sample');
            h.t = po_ui('table', t, [0 0 1 .38]);
            h.bars = po_ui('pane', t, [0 .39 1 .61]);
            h.res = -1;
            setappdata(p, 'H',h);
        case 'conditions'
            r = conditions(p);
        case 'enter'
            S = po_ui('state',p);
            h = getappdata(p,'H');
            o = {'off','on'};
            set(h.go, 'Enable',o{1+isempty(po_genes('missing', S))});
            q = cellstr(get(h.by,'String'));
            now_ = q{get(h.by,'Value')};
            if ~isempty(S.Qc) && isequal(h.res,-1) && ~isempty(S.QcView.By)
                now_ = S.QcView.By;   % after a project was loaded
            end
            g = [po_groupings(S) {'(one color)'}];
            i = find(strcmp(g, now_), 1);
            if isempty(i) || strcmp(now_,'(one color)') && isempty(S.Qc)
                i = 1;
            end
            set(h.by, 'Value',1);
            set(h.by, 'String',g(:), 'Value',i);
            if isempty(S.Qc)
                set(h.nm, 'Value',numel(S.Cols) > 0 && numel(S.Cols) <= 30);
                if isstruct(h.res) || isequal(h.res,-1)
                    present(p);
                end
            elseif ~isequal(S.Qc, h.res)
                present(p);
            elseif ~isequal(S.QcView.By, regexprep(g{i},'^\(one color\)$',''))
                look(p);
            end
            if ~isempty(po_genes('missing', S))
                po_ui('say', p, po_genes('missing', S));
            elseif numel(g) == 1
                po_ui('say', p, 'Tip: enter the condition of the samples (Input, Sample metadata) to color them here.');
            end
    end
end

function b = color_(h)
    b = cellstr(get(h.by,'String'));
    b = b{get(h.by,'Value')};
    if strcmp(b,'(one color)')
        b = '';
    end
end

function calc(p)
    h = getappdata(p,'H');
    n = round(str2double(get(h.top,'String')));
    if ~(n >= 10)
        error('po:input', 'Enter a whole number of genes, at least 10.');
    end
    w = {'pearson','spearman','distance'};
    S = po_session('qc', po_ui('state',p), struct('Top',n, 'How',w{get(h.how,'Value')}, 'Scale', ...
        get(h.sc,'Value') > 0, 'By',color_(h), 'Names',get(h.nm,'Value') > 0));
    po_ui('state', p, S);
    present(p);
    Q = S.Qc;
    k = find(~cellfun('isempty', Q.Flags));
    t = 'No unusual sample. ';
    if ~isempty(k)
        t = strcat(reshape(Q.Cols(k),[],1), {' ('}, Q.Flags(k), {')'});
        m = '';
        if numel(t) > 6
            m = ' ...';
        end
        t = ['To check: ' strjoin(t(1:min(6,end))', ', ') m '. '];
    end
    po_ui('say', p, sprintf('%d samples; PC1 %.1f%%, PC2 %.1f%% of the variance. %sKept in memory until you save it below.', ...
        numel(Q.Cols), 100*Q.Share(1:2), t), true);
end

function look(p)
    S = po_ui('state',p);
    h = getappdata(p,'H');
    if isempty(S.Qc)
        return;
    end
    S = po_session('qcview', S, color_(h), get(h.nm,'Value') > 0);
    po_ui('state', p, S);
    present(p);
end

function present(p)
    S = po_ui('state',p);
    h = getappdata(p,'H');
    Q = S.Qc;
    h.res = Q;
    setappdata(p, 'H',h);
    if isempty(Q)
        for q = [h.heat h.p12 h.p23 h.share h.bars]
            po_clear(q);
        end
        po_ui('fill', h.t, [], {}, {}, '');
        set(h.note, 'String','');
        return;
    end
    V = S.QcView;
    po_heatmap(S.Heat.heatmap_samples, h.heat);
    po_viewpca(Q, [1 2], V, h.p12);
    po_viewpca(Q, [2 3], V, h.p23);
    po_viewshare(Q, h.share);
    po_viewqc(Q, h.bars);
    k = min(3, size(Q.Scores,2));
    f = Q.Flags;
    f(cellfun('isempty', f)) = {'ok'};
    X = [Q.Table Q.Scores(:,1:k)];
    s = regexp(sprintf('%.4g\n', X), '\n', 'split');
    po_ui('fill', h.t, [f reshape(s(1:end-1), size(X))], Q.Cols, ...
        [{'Check'} Q.TableCols arrayfun(@(i) sprintf('PC%d',i), 1:k, 'UniformOutput', false)], ...
        'Sample');
    L = Q.Links(strcmp(Q.Links(:,1), V.By),:);
    t = '';
    if ~isempty(L)
        t = arrayfun(@(i) sprintf('%.0f%% of PC%d (p %.2g)', 100*L{i,4}, L{i,2}, L{i,5}), ...
            1:size(L,1), 'UniformOutput', false);
        t = [V.By ' explains ' strjoin(t, ', ') '.'];
    end
    set(h.note, 'String',t);
    po_ui('layout', p);
end

function t = conditions(p)
    % The data and settings of a step in words, shown while it runs.
    S = po_ui('state',p);
    h = getappdata(p,'H');
    w = {'not scaled','scaled'};
    t = {sprintf('%d genes x %d samples', numel(S.Genes.Rows), numel(S.Cols)), ...
        ['similarity: ' po_ui('chosen', h.how)], sprintf('PCA of the %s most variable genes, %s', ...
        get(h.top,'String'), w{1+(get(h.sc,'Value') > 0)}), ['colors: ' po_ui('chosen', h.by)]};
end
