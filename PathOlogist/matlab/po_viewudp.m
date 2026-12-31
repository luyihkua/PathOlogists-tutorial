function po_viewudp(U, T, target)
%PO_VIEWUDP  All up/down probabilities and the calls per gene.
    if nargin < 3
        target = '';
    end
    [p, f] = po_canvas(target, 'Up/down states', [1100 500]);
    w = .88;
    if ~isempty(T)
        w = .38;
    end
    a = po_axes(p, [.08 .13 w .77]);
    c = (.5:39.5)/40;
    d = accumarray(min(40, floor(U(~isnan(U))*40)+1), 1, [40 1])';
    bar(a, c, max(d,.8), 1, 'FaceColor',[.27 .47 .67], 'EdgeColor','w');
    set(a, 'YScale','log', 'XLim',[0 1], 'YLim',[.8 2*max(d)]);
    title(a, 'All UDP values');
    xlabel(a, 'P(up)');
    ylabel(a, 'count');
    if ~isempty(T)
        s = po_status();
        n = accumarray(T.Status(:)+1, 1, [numel(s) 1]);
        b = po_axes(p, [.67 .13 .30 .77]);
        barh(b, 1:numel(s), n, .7, 'FaceColor',[.27 .47 .67], 'EdgeColor','none');
        for i = 1:numel(s)
            text(n(i), i, sprintf(' %d',n(i)), 'Parent',b, 'FontSize',8);
        end
        set(b, 'YDir','reverse', 'YTick',1:numel(s), 'YTickLabel',s, 'YLim',[.4 numel(s)+.6], ...
            'XLim',[0 1.25*max(n)]);
        title(b, 'Calls per gene');
    end
    po_finish(p, f);
end
