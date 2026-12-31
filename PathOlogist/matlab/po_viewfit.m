function po_viewfit(S, i, target, pos)
%PO_VIEWFIT  One gene: non-zero samples and the gamma distributions in use (solid): one for
%   all samples, or down and up with P(up) (dashed); a pair that was not accepted is dotted.
%   S: PO_SESSION;  pos: place of the axes, when it is part of a larger picture.
    if nargin < 3
        target = '';
    end
    f = '';
    if nargin < 4
        [p, f] = po_canvas(target, 'UDP fit', [900 600]);
        pos = [.09 .12 .82 .74];
    else
        p = target;
    end
    T = S.Fits;
    o = S.Norm.Offset;
    st = po_status();
    x = S.X(i,:);
    u = S.U(i,:);
    z = x == 0;
    x = x(~z);
    u = u(~z);
    t = st{T.Status(i)+1};
    n = numel(x);
    ax = po_axes(p, pos);
    b = {};
    h = [];
    if n > 0
        [d, c] = po_hist(x, max(8, floor(2*sqrt(n))));
        bar(ax, c-o, d, 1, 'FaceColor',[.85 .89 .93], 'EdgeColor','w');
    end
    if isfinite(T.Shape1(i))
        r = max(x)-min(x);
        g = linspace(min(x)-.06*r, max(x)+.06*r, 400);
        g = g(g+T.Shift(i) > 1e-6);
        if T.Status(i) ~= 0
            on = max(u) > 0;
            c = [.13 .4 .67; .75 .22 .17];
            k = {'down','up'};
            h = plot(ax, g-o, po_gampdf(g+T.Shift(i),T.Shape1(i),T.Scale1(i)), '-', ...
                'Color',c(1+on,:), 'LineWidth',2.4);
            b = {['one gamma, all samples ' k{1+on}]};
            t = sprintf('%s: P(up) = %d in all samples', t, on);
            legend(h, b, 'Location','northwest');
        end
    end
    if all(isfinite(T.Shape(i,:)))
        a = T.Shape(i,:);
        s = T.Scale(i,:);
        w = T.Weight(i,:);
        q = g + T.Shift(i);
        l = {'-',':'};
        l = l{1+(T.Status(i) ~= 0)};
        h = [h plot(ax, g-o, w(1)*po_gampdf(q,a(1),s(1)), l, 'Color',[.13 .4 .67], 'LineWidth', ...
            2) plot(ax, g-o, w(2)*po_gampdf(q,a(2),s(2)), l, 'Color',[.75 .22 .17], 'LineWidth',2)];
        k = '';
        if T.Status(i) ~= 0
            k = ', not accepted';
        end
        b = [b {['down' k],['up' k]}];
        t = sprintf('%s; overlap %.2f', t, T.Overlap(i));
        if T.Status(i) == 0
            [e, k] = sort(x);
            y = get(ax,'YLim');
            h(3) = plot(ax, e-o, u(k)*y(2), '--.', 'Color',[.2 .2 .2]);
            b{3} = sprintf('P(up), 1 = %.2g', y(2));
        end
        legend(h, b, 'Location','northwest');
    end
    g = po_genelabel(S.Rows(i), S.Symbols(i));
    if any(z)
        t = sprintf('%s; %d zero-count samples (UDP 0)', t, sum(z));
    end
    title(ax, [g{1} ': ' t], 'Interpreter','none');
    xlabel(ax, 'log2-CPM, non-zero samples');
    ylabel(ax, 'density');
    po_finish(p, f);
end
