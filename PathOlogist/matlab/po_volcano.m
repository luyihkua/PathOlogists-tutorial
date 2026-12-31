function po_volcano(D, target)
%PO_VOLCANO  Fold change against p value of every tested gene.
%   Blue: lower, red: higher in the first group, with the chosen cut-offs.
%   target: see PO_CANVAS.
    if nargin < 2
        target = '';
    end
    [p, file] = po_canvas(target, 'Differential expression test: volcano plot', [1000 750]);
    ax = po_axes(p, [.08 .16 .89 .77]);
    f = D.Values(:,1);
    y = -log10(max(D.Values(:,4),1e-300));
    u = po_degdirection(D);
    c = {[.76 .79 .82],[.13 .4 .67],[.75 .22 .17]};
    s = [0 -1 1];
    t = {'not selected',['lower in ' D.Names2{1}],['higher in ' D.Names2{1}]};
    h = zeros(1,3);
    for k = 1:3
        i = u == s(k);
        h(k) = plot(ax, [f(i); NaN], [y(i); NaN], 'o', 'MarkerSize',4, 'MarkerFaceColor',c{k}, ...
            'Color',c{k});
        t{k} = sprintf('%s (%d)', t{k}, sum(i));
    end
    m = 1.12*max([abs(f); 1e-9]);
    q = 1.06*max([y; 1]);
    set(ax, 'XLim',[-m m], 'YLim',[-.02*q q]);
    g = [.6 .65 .69];
    if D.Lfc > 0
        for x = [-1 1]*D.Lfc
            plot(ax, [x x], [-.02*q q], 'Color',g);
        end
    end
    i = D.Values(:,5) < D.Fdr;
    if any(i)
        plot(ax, [-m m], min(y(i))*[1 1], 'Color',g);
    end
    put = zeros(0,2);
    for i = find(u ~= 0)'
        % best genes first; a label that would cover another one is left out
        if size(put,1) == 10
            break;
        end
        if any(abs(put(:,1)-f(i)) < .16*m & abs(put(:,2)-y(i)) < .022*q)
            continue;
        end
        put(end+1,:) = [f(i) y(i)];  %#ok<AGROW>
        a = {'left','right'};
        text(f(i)+sign(f(i))*.015*m, y(i), D.Labels{i}, 'Parent',ax, 'FontSize',8, 'HitTest', ...
            'off', 'Interpreter','none', 'HorizontalAlignment',a{1+(f(i) < 0)});
    end
    legend(h, t, 'Location','southoutside', 'Orientation','horizontal', 'Interpreter','none');
    xlabel(ax, sprintf('log2 fold change (%s against %s)', D.Names2{:}), 'Interpreter','none');
    ylabel(ax, '-log10(p value)');
    title(ax, sprintf('%d genes tested; selected: adjusted p < %g and |log2 fold change| at least %g', ...
        numel(f), D.Fdr, D.Lfc));
    box(ax,'on');
    po_finish(p, file);
end
