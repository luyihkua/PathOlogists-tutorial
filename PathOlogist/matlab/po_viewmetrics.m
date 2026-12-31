function po_viewmetrics(R, target)
%PO_VIEWMETRICS  Distribution of the pathway scores and the share that could be scored.
    if nargin < 2
        target = '';
    end
    [p, f] = po_canvas(target, 'Pathway scores', [1100 500]);
    a = po_axes(p, [.07 .13 .40 .77]);
    c = {[.13 .4 .67],[.75 .22 .17]};
    X = {R.Activity, R.Consistency};
    e = 0:.025:1;
    h = [0 0];
    for k = 1:2
        v = X{k}(~isnan(X{k}));
        n = accumarray(min(40, floor(v(:)*40)+1), 1, [40 1])';
        h(k) = stairs(a, e, [n n(end)], 'Color',c{k}, 'LineWidth',1.8);
    end
    legend(h, {'activity','consistency'});
    title(a, 'Pathway scores');
    xlabel(a, 'score');
    ylabel(a, 'count');
    b = po_axes(p, [.57 .13 .40 .77]);
    s = R.Coverage(:,2)./max(R.Coverage(:,1),1);
    n = accumarray(min(25, floor(s*25)+1), 1, [25 1])';
    bar(b, (.5:24.5)/25, n, 1, 'FaceColor',[.13 .53 .2], 'EdgeColor','w');
    set(b, 'XLim',[0 1]);
    title(b, 'Share of interactions that could be scored');
    xlabel(b, 'scored / all interactions');
    ylabel(b, 'pathways');
    po_finish(p, f);
end
