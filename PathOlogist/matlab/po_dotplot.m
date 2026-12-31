function i = po_dotplot(G, sgn, n, by, target)
%PO_DOTPLOT  Dot plot of the n strongest activated (sgn 1) or suppressed (-1) gene sets.
%   No significance limit is applied.  x: gene ratio (core genes / genes in the
%   set); dot size: core genes; color: -log10 adjusted p, blue (low) to red (high),
%   255 levels; the scale ends at 2 (adjusted p = 0.01) or at the largest value, if
%   that is higher.  Activated sets run from bottom left to top right, suppressed
%   sets from top left to bottom right.
%   by: 'NES' or 'pvalue';  target: see PO_CANVAS.
    if nargin < 4
        by = 'NES';
    end
    if nargin < 5
        target = '';
    end
    u = [po_topsets(G,1,n,by); po_topsets(G,-1,n,by)];
    i = po_topsets(G, sgn, n, by);
    V = G.Values;
    w = {'Suppressed','Activated'};
    w = w{1+(sgn > 0)};
    t = {'|NES|','p value'};
    [p, file] = po_canvas(target, [w ' gene sets'], [1000 750]);
    if isempty(i)
        po_label(p, .5, .5, ['No ' lower(w) ' gene set'], 'HorizontalAlignment','center');
        po_finish(p, file);
        return;
    end
    [q, k] = sortrows([V(i,9) abs(V(i,3))]);
    i = i(k);
    if sgn < 0
        i = flipud(i);
    end
    m = numel(i);
    y = (1:m)';
    % one scale for both plots
    q = -log10(max(V(:,5),1e-300));
    hi = max(2, max(q(u)));
    lo = min(V(u,8));
    up = max(V(u,8));
    area = @(x) 30+260*(x-lo)/max(1,up-lo);
    L = G.Names(i);
    L = po_short(L, 55);
    left = min(.48, .0062*max(cellfun(@numel, L))+.03);
    W = .80-left;
    ax = axes('Parent',p, 'Position',[left .1 W .81]);
    scatter(ax, V(i,9), y, area(V(i,8)), q(i), 'filled', 'MarkerEdgeColor',[.2 .37 .55]);
    colormap(ax, po_colors());
    set(ax, 'CLim',[0 hi], 'YLim',[.2 m+.8], 'YTick',y, 'YTickLabel',L, 'FontSize', ...
        max(6,min(9,round(260/m))), 'Box','on', 'XGrid','on', 'YGrid','on');
    try
        set(ax, 'TickLabelInterpreter','none');
    catch
    end
    x = [min(V(i,9)) max(V(i,9))];
    d = max(.02, .09*diff(x));
    set(ax, 'XLim',[x(1)-d x(2)+d]);
    xlabel(ax, 'Gene ratio (core genes / genes in the set)');
    title(ax, sprintf('%s: top %d gene sets by %s, no significance limit', w, m, ...
        t{1+strcmp(by,'pvalue')}), 'FontSize',11, 'Interpreter','none');
    % color bar: one cell per level
    a = axes('Parent',p, 'Position',[.85 .55 .022 .3]);
    imagesc([0 1], [0 hi], linspace(0,hi,255)', 'Parent',a);
    colormap(a, po_colors());
    set(a, 'YDir','normal', 'CLim',[0 hi], 'XTick',[], 'YAxisLocation','right', 'FontSize',8);
    title(a, '-log10(adj. p)', 'FontSize',9);
    s = unique(round(linspace(lo,up,4)))';
    b = axes('Parent',p, 'Position',[.83 .14 .15 .3]);
    scatter(b, .15*ones(size(s)), (1:numel(s))', area(s), [.85 .89 .93], 'filled', ...
        'MarkerEdgeColor',[.2 .37 .55]);
    set(b, 'XLim',[0 1], 'YLim',[.4 max(4,numel(s))+.6]);
    axis(b,'off');
    title(b, 'Core genes', 'FontSize',9);
    for j = 1:numel(s)
        text(.36, j, sprintf('%d',s(j)), 'Parent',b, 'FontSize',9);
    end
    po_finish(p, file);
end
