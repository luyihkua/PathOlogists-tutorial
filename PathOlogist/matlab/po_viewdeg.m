function po_viewdeg(D, i, target)
%PO_VIEWDEG  Scatter plot of one gene of the differential expression test: its expression in
%   every sample, on the scale that was tested.  The group of interest comes first, then the
%   reference; a line marks the mean of each group.
    if nargin < 3
        target = '';
    end
    v = D.Values(i,:);
    n = po_genelabel(D.Genes(i), D.Symbols(i));
    [p, f] = po_canvas(target, n{1}, [1000 600]);
    ax = po_axes(p, [.09 .15 .88 .71]);
    c = {[.75 .22 .17], [.13 .4 .67]};
    [g, o] = sort(D.Group(:)');
    y = D.E(i,o);
    h = [0 0];
    t = cell(1,2);
    for j = 1:2
        k = find(g == j);
        h(j) = plot(ax, k, y(k), 'o', 'Color',c{j}, 'MarkerFaceColor',c{j}, 'MarkerSize',5);
        plot(ax, k([1 end])+[-.4 .4], mean(y(k))*[1 1], 'Color',c{j}, 'LineWidth',1.5);
        t{j} = sprintf('%s (n=%d)', D.Names2{j}, numel(k));
    end
    a = [min(y) max(y)];
    a = a+[-.06 .06]*max(diff(a),.5);
    plot(ax, sum(g == 1)+.5*[1 1], a, ':', 'Color',[.73 .73 .73]);
    set(ax, 'YLim',a);
    po_ticks(ax, D.Samples(o));
    legend(h, t, 'Location','best', 'Interpreter','none');
    u = {'Expression (log2-CPM)','Normalized expression (zeros at 0)'};
    ylabel(ax, u{1+D.KeepZero});
    po_label(p, .53, .03, 'Samples', 'HorizontalAlignment','center', 'FontSize',10);
    po_label(p, .53, .94, {n{1}; sprintf( ...
        'log2FC = %.2f, p value = %.3g, adjusted p value = %.3g', v(1), v(4), v(5))}, ...
        'HorizontalAlignment','center', 'FontSize',10);
    po_finish(p, f);
end
