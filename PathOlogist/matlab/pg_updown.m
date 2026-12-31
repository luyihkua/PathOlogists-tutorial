function r = pg_updown(action, p, level)  %#ok<INUSD>
%PG_UPDOWN  Pathway analysis: up/down states from two gamma distributions per gene.
%   Replaces UDP_GUI and the UDP button of LOADDATA_GUI.
    r = [];
    switch action
        case 'info'
            r = struct('Title','Gene up/down states', 'Section','updown', 'Hint', ...
                'Two gamma distributions, "down" and "up", are used if they exist; otherwise one gamma distribution stands for all samples of the gene. The up/down probability (UDP) is the chance that a sample is in the "up" state. Zero counts get 0. The pathway scores are calculated from these values.');
        case 'build'
            k = getappdata(p,'Left');
            d = po_settings(0);
            S = po_ui('state',p);
            if ~isempty(S.U)
                d = S.Cfg;
            end
            n = po_cpus();
            w = 'all';
            if n > 0
                w = sprintf('%d', n);
            end
            e = @(x) {'edit',sprintf('%g',x),-60};
            po_ui('group', k, 'Input: normalized expression, all genes');
            h.src = po_ui('add', k, NaN, {'hint',' '});
            h.method = po_ui('add', k, 24, ...
                {'popup',{'Two gamma distributions, or one','Percentile (min-max scaling)'}, ...
                1,@switch_});
            po_ui('group', k, 'Two gamma distributions exist only if');
            q = po_ui('add', k, 23, {'text','Overlap at most'}, e(d.MaxOverlap));
            h.ov = q(2);
            q = po_ui('add', k, 24, {'text','Each holds at least'}, ...
                {'edit',sprintf('%g',d.MinSize),-60,@warn_}, ...
                {'popup',{'% of samples','samples'},-125,@unit,'Value',1+strcmp(d.SizeUnit,'samples')});
            h.small = q(2);
            h.unit = q(3);
            h.few = po_ui('add', k, NaN, {'hint',' '});
            po_ui('add', k, NaN, {'hint','and: BIC and AIC are better than with one gamma.'});
            po_ui('group', k, 'Otherwise: one gamma for all samples');
            q = po_ui('add', k, 23, {'text','All "up" if mean log2-CPM at least'}, e(d.SingleCutoff));
            h.cut = q(2);
            po_ui('add', k, NaN, {'hint', ...
                'Guide: overlap 0.50 is the default, 0.30 is stricter (fewer genes with two states). Size 10% is the default; it must give at least 3 samples. Cut-off 1.00 = 2 CPM; 0 = 1 CPM calls more genes "up", 2 = 4 CPM fewer.'});
            po_ui('group', k);
            q = po_ui('add', k, 23, {'text','CPU cores (parallel processing)'}, ...
                {'edit',w,-60,[],'TooltipString', ...
                'Workers of the Parallel Computing Toolbox. The result is the same for any number.'});
            h.nw = q(2);
            h.go = po_ui('add', k, 31, {'go','Calculate UDP',1,@calc});
            po_ui('group', k, 'Inspect genes');
            h.show = po_ui('add', k, 24, {'popup',[{'All genes'} po_status()],1,@list});
            h.lst = po_ui('picker', k, false, -1);
            po_ui('group', k);
            setappdata(h.lst, 'Fcn',@draw);
            h.fit = po_ui('tab', p, 'Fit of the selected gene');
            h.sum = po_ui('tab', p, 'Summary');
            h.t = po_ui('table', po_ui('tab', p, 'UDP table'), [0 0 1 1]);
            h.idx = [];
            h.shown = false;
            setappdata(p, 'H',h);
        case 'conditions'
            r = conditions(p);
        case 'enter'
            S = po_ui('state',p);
            h = getappdata(p,'H');
            o = {'off','on'};
            set(h.go, 'Enable',o{1+~isempty(S.Y)});
            if isempty(S.Y)
                t = 'Needs the raw counts (Input, Data files).';
            else
                t = {'raw','batch-corrected'};
                q = {'.',', calculated when you press the button.'};
                t = sprintf('All %d genes x %d samples, %s counts: TMM + voom log2-CPM%s The gene filter of the Gene analysis is not used here.', ...
                    numel(S.Rows), numel(S.Cols), t{1+~isempty(S.Batch)}, q{1+isempty(S.Norm)});
                n = str2double(get(h.nw,'String'));
                if ~(n >= 1)
                    n = 1;
                end
                t = [t ' Estimated time: ' po_runtime('updown', numel(S.Rows), numel(S.Cols), n) '.'];
            end
            set(h.src, 'String',t);
            warn_(p, false);
            if ~isempty(S.U) && ~h.shown
                present(p);
            end
            po_ui('layout', p);
            if isempty(S.Y)
                if isempty(S.U)
                    po_ui('say', p, 'Load raw counts first (Input, Data files).');
                else
                    po_ui('say', p, 'UDP values were loaded from a file.', true);
                end
            end
            if h.shown && isempty(S.U)
                po_clear(h.fit);
                po_clear(h.sum);
                po_ui('fill', h.t, [], {}, {}, '');
                h.shown = false;
                setappdata(p, 'H',h);
                list(p);
            end
    end
end

function switch_(p)
    h = getappdata(p,'H');
    o = {'off','on'};
    set([h.ov h.small h.unit h.cut], 'Enable',o{1+(get(h.method,'Value') == 1)});
    warn_(p);
end

function unit(p)
    % Percent or number of samples; each has its own starting value.
    h = getappdata(p,'H');
    v = {'10','5'};
    set(h.small, 'String',v{get(h.unit,'Value')});
    warn_(p);
end

function warn_(p, place)
    % The size in samples, or in red why the states cannot be calculated.
    S = po_ui('state',p);
    h = getappdata(p,'H');
    n = numel(S.Cols);
    t = ' ';
    c = [.322 .376 .427];
    if n > 0 && get(h.method,'Value') == 1
        u = {'percent','samples'};
        g = struct('MinSize',str2double(get(h.small,'String')), 'SizeUnit',u{get(h.unit,'Value')});
        [need, ~, few] = po_groupsize(g, n);
        t = sprintf('= at least %d of %d samples', ceil(need-1e-9), n);
        if ~isempty(few)
            t = few;
            c = [.753 .224 .169];
        end
    end
    set(h.few, 'String',t, 'ForegroundColor',c);
    if nargin < 2
        po_ui('layout', p);
    end
end

function cfg = criteria(h, cfg)
    cfg.MaxOverlap = number(h.ov,'The overlap',.01,1);
    u = {'percent','samples'};
    cfg.SizeUnit = u{get(h.unit,'Value')};
    if get(h.unit,'Value') == 1
        cfg.MinSize = number(h.small,'The smallest group in percent',.1,50);
    else
        cfg.MinSize = round(number(h.small,'The smallest group',1,1e5));
    end
    cfg.SingleCutoff = number(h.cut,'The cut-off',-10,25);
end

function v = number(h, name, lo, hi)
    v = str2double(get(h,'String'));
    if ~(v >= lo && v <= hi)
        error('po:input', '%s must be a number from %g to %g.', name, lo, hi);
    end
end

function calc(p)
    S = po_ui('state',p);
    h = getappdata(p,'H');
    cfg = criteria(h, po_settings(S.Seed));
    n = str2double(get(h.nw,'String'));
    if n >= 1
        cfg.Workers = floor(n);
    end
    m = {'gamma','percentile'};
    m = m{get(h.method,'Value')};
    w = po_waitbar('Fitting gamma distributions...');
    done = onCleanup(@() po_closebar(w));
    S = po_session('updown', S, cfg, m, w);
    clear done;
    if isempty(S)
        po_ui('cancel');
    end
    po_ui('state', p, S);
    present(p);
    T = S.Fits;
    t = 'Done. ';
    if ~isempty(T)
        t = sprintf('Done: %d of %d genes have two gamma distributions, the others one. ', ...
            sum(T.Status == 0), numel(T.Status));
    end
    po_ui('say', p, [t 'Kept in memory until you save it below. Next: Activity and consistency.'], ...
        true);
end

function present(p)
    S = po_ui('state',p);
    h = getappdata(p,'H');
    T = S.Fits;
    po_viewudp(S.U, T, h.sum);
    po_ui('fill', h.t, S.U, S.Rows, S.Cols, 'Gene');
    h.shown = true;
    setappdata(p, 'H',h);
    two = false;
    if isempty(T)
        po_ui('showtab', p, 2);
    else
        two = any(T.Status == 0);
    end
    set(h.show, 'Value',1+two);
    list(p);
end

function list(p)
    S = po_ui('state',p);
    h = getappdata(p,'H');
    v = get(h.show,'Value');
    h.idx = [];
    if ~isempty(S.Fits)
        h.idx = (1:numel(S.Rows))';
        if v > 1
            h.idx = find(S.Fits.Status == v-2);
        end
    end
    setappdata(p, 'H',h);
    po_ui('pickset', h.lst, po_genelabel(S.Rows(h.idx), S.Symbols(h.idx)), 1);
end

function draw(p)
    S = po_ui('state',p);
    h = getappdata(p,'H');
    i = po_ui('picked', h.lst);
    if ~isempty(i) && ~isempty(S.Fits) && i(1) <= numel(h.idx)
        po_viewfit(S, h.idx(i(1)), h.fit);
    else
        po_clear(h.fit);
    end
end

function t = conditions(p)
    % The data and settings of a step in words, shown while it runs.
    S = po_ui('state',p);
    h = getappdata(p,'H');
    t = {sprintf('%d genes x %d samples', numel(S.Rows), numel(S.Cols)), 'TMM + voom, no gene filter', ...
        lower(po_ui('chosen', h.method))};
    if get(h.method,'Value') == 1
        u = {'% of the samples',' samples'};
        n = po_parallel();
        v = str2double(get(h.nw,'String'));
        if v >= 1
            n = min(n, floor(v));
        end
        t = [t {['overlap at most ' get(h.ov,'String')], ...
            ['groups of at least ' get(h.small,'String') u{get(h.unit,'Value')}], ...
            ['one state is up from ' get(h.cut,'String') ' log2-CPM'], ...
            sprintf('%d CPU core(s)', n), sprintf('seed %d', S.Seed), ['estimated time: ' ...
            po_runtime('updown', numel(S.Rows), numel(S.Cols), n)]}];
    end
end
