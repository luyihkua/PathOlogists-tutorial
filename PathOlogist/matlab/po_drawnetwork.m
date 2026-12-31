function p_ = po_drawnetwork(N, s, target)
%PO_DRAWNETWORK  Pathway drawing for sample s (0 = structure only), with the
%   colors and sizes of the paper (Figs. 5-6), which the plain digraph plot
%   had lost.  Click a node for its values; double-click a molecule for its
%   members or its NCBI Gene page (nodeclick; the CGAP site was retired).
%   target: see PO_CANVAS.
    if nargin < 3
        target = '';
    end
    lab = N.Title;
    if s > 0 && ~isempty(N.Samples)
        lab = sprintf('%s   |   %s', N.Title, N.Samples{s});
    end
    [p_, file] = po_canvas(target, lab, [1200 800]);
    fig = ancestor(p_, 'figure');
    ax = axes('Parent',p_, 'Position',[.01 .05 .98 .88]);
    hold(ax,'on');
    axis(ax,'off');
    title(ax, lab, 'Interpreter','none');
    info = findobj(get(p_,'Children'), 'flat', 'Tag','po_info');
    if isempty(info) && ~isempty(file)
        info = [];
    elseif isempty(info)
        info = uicontrol('Parent',p_, 'Tag','po_info', 'Style','text', 'Units','normalized', ...
            'Position',[.01 0 .98 .05], 'BackgroundColor','w', 'HorizontalAlignment','left', ...
            'String','Click a node for its values; double-click a molecule for its genes.');
    end
    S = N.Score;
    if s == 0
        S = [];
    end
    n = numel(N.Nodes);
    r = 10*ones(n,1);
    if ~isempty(S)
        a = S.Activity(:,s);
        a(isnan(a)) = .5;
        r(N.nMol+1:end) = (10+20*a)/2;
    end
    P = N.Pos;
    w = [7*cellfun(@numel,N.Mol(:))/2+4; r(N.nMol+1:end)];
    h = [10*ones(N.nMol,1); r(N.nMol+1:end)];
    q = [min(P(:,1)-w) max(P(:,1)+w); min(P(:,2)-h) max(P(:,2)+h)];
    % names fit into their boxes
    fs = max(2, min([9, 14*po_points(ax,1)/diff(q(1,:)), 15*po_points(ax,2)/diff(q(2,:))]));
    for k = 1:size(N.Edges,1)
        e = N.Edges(k,:);
        role = N.Rows{e(3),10};
        c = [.6 .6 .6];
        lw = .75;
        switch role
            case {'agent','regulator'}
                c = [.5 .75 0];
            case 'inhibitor'
                c = [.95 .6 .4];
            case 'output'
                if ~isempty(S)
                    v = S.Edge(e(3),s);
                    lw = 1.8;
                    if isnan(v)
                        c = [1 .85 0];
                    else
                        c = [0 .25 v];
                    end
                end
        end
        p = P(e(1),:);
        q = P(e(2),:);
        d = q-p;
        L = norm(d);
        if L == 0
            continue;
        end
        u = d/L;
        t0 = min(w(e(1))/max(abs(u(1)),1e-9), h(e(1))/max(abs(u(2)),1e-9));
        t1 = min(w(e(2))/max(abs(u(1)),1e-9), h(e(2))/max(abs(u(2)),1e-9));
        p = p + u*t0;
        q = q - u*t1;
        m = [-u(2) u(1)];
        plot(ax, [p(1) q(1)], [p(2) q(2)], 'Color',c, 'LineWidth',lw, 'HitTest','off');
        b = q - 7*u;
        patch([q(1) b(1)+3*m(1) b(1)-3*m(1)], [q(2) b(2)+3*m(2) b(2)-3*m(2)], c, 'EdgeColor', ...
            'none', 'Parent',ax, 'HitTest','off');
    end
    for k = 1:n
        lc = [0 0 0];
        lw = .5;
        if k <= N.nMol
            fc = [.85 .85 .85];
            if ~isempty(S)
                v = S.RowProb(N.MolRow(k),s);
                if ~isnan(v)
                    fc = [1-min(v,1) 1 1];
                end
            end
            if ~isempty(N.Marked) && N.Marked(k)
                lw = 2.5;
                lc = [1 .92 0];
            end
            x = P(k,1)+w(k)*[-1 1 1 -1];
            y = P(k,2)+h(k)*[-1 -1 1 1];
        else
            fc = [.75 .85 1];
            lc = [.4 .4 .4];
            t = linspace(0,2*pi,25);
            x = P(k,1)+r(k)*cos(t);
            y = P(k,2)+r(k)*sin(t);
        end
        patch(x, y, fc, 'EdgeColor',lc, 'LineWidth',lw, 'Parent',ax, 'ButtonDownFcn', ...
            @(o,e) nodeclick(fig, info, N, S, s, k));
        if k <= N.nMol
            t = N.Nodes{k};
        else
            t = sprintf('%d', k-N.nMol);
        end
        text(P(k,1), P(k,2), t, 'HorizontalAlignment','center', 'FontSize',fs, 'Interpreter', ...
            'none', 'Parent',ax, 'HitTest','off');
    end
    axis(ax, 'tight');
    po_finish(p_, file);
end

function nodeclick(fig, info, N, S, s, k)
    if k > N.nMol
        j = k-N.nMol;
        t = sprintf('%s   in: %s  out: %s', N.Nodes{k}, N.In{j}, N.Out{j});
        if ~isempty(S)
            t = sprintf('%s   activity %.3f, consistency %.3f', t, S.Activity(j,s), ...
                S.Consistency(j,s));
        end
        set(info, 'String', t);
        return
    end
    r = N.MolRow(k);
    t = sprintf('%s (%s)   %s', N.Nodes{k}, N.Rows{r,3}, N.Rows{r,6});
    if ~isempty(S)
        t = sprintf('%s   probability %.3f', t, S.RowProb(r,s));
    end
    set(info, 'String', t);
    if ~strcmp(get(fig,'SelectionType'), 'open')
        return;
    end
    g = po_parselink(N.Rows{r,6});
    if isempty(g)
        web(['https://www.ncbi.nlm.nih.gov/gene/?term=' regexprep(N.Rows{r,4},'\W+','+')], ...
            '-browser');
        return;
    end
    i = 1;
    if numel(g) > 1
        i = listdlg('ListString',strcat('Entrez Gene ID',{' '},g), 'SelectionMode','single', 'PromptString', ...
            'Members: open which gene?', 'Name',N.Nodes{k});
    end
    if isempty(i)
        return;
    end
    web(['https://www.ncbi.nlm.nih.gov/gene/' g{i}], '-browser');
end
