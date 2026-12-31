function po_viewtrend(D, target)
%PO_VIEWTREND  Mean-variance trend from which voom takes the weights.
    if nargin < 2
        target = '';
    end
    [p, f] = po_canvas(target, 'voom mean-variance trend', [800 560]);
    T = D.Trend;
    ax = po_axes(p, [.09 .12 .87 .78]);
    a = plot(ax, T.X, T.Y, '.', 'Color',[.62 .7 .78]);
    h = plot(ax, T.LineX, T.LineY, 'Color',[.75 .22 .17], 'LineWidth',2);
    legend([a h], {'gene', sprintf('lowess trend (span %.2f)', T.Span)});
    xlabel(ax, 'log2(count size + 0.5)');
    ylabel(ax, 'square root of the standard deviation');
    title(ax, 'voom mean-variance trend');
    po_finish(p, f);
end
