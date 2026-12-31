function po_viewpca(Q, pairs, V, target)
%PO_VIEWPCA  Principal components of the samples (PO_QC), one dot per sample.
%   pairs: [1 2], [2 3] or [1 2; 2 3] (two plots side by side)
%   V: Groups (one value per sample or {}), By (name of the grouping), Names (labels or {})
    if nargin < 4
        target = '';
    end
    m = size(pairs,1);
    [p, f] = po_canvas(target, 'Principal components', [max(700,650*m) 600]);
    if size(Q.Scores,2) < max(pairs(:))
        po_label(p, .5, .5, 'Too few samples for this component', 'HorizontalAlignment','center');
        po_finish(p, f);
        return;
    end
    g = V.Groups(:);
    u = unique(g);
    num = [];
    if numel(u) > 12
        num = str2double(g);
        if any(isnan(num) & ~cellfun('isempty', g))
            g = {};
            num = [];
        end
    end
    room = .15*(~isempty(g));
    for k = 1:m
        a = pairs(k,1);
        b = pairs(k,2);
        x = Q.Scores(:,a);
        y = Q.Scores(:,b);
        w = (.97-room)/m;
        ax = po_axes(p, [.03+(k-1)*w+.06/m+.02 .12 w-.08/m-.03 .76]);
        h = [];
        if ~isempty(num)
            scatter(ax, x, y, 45, num, 'filled', 'MarkerEdgeColor',[.2 .3 .4]);
            colormap(ax, po_colors());
            c = [min(num) max(num)];
            if c(1) < c(2)
                set(ax, 'CLim',c);
            end
        elseif ~isempty(g)
            s = 'os^dv';
            for i = 1:numel(u)
                z = strcmp(g, u{i});
                h(i) = plot(ax, x(z), y(z), s(mod(floor((i-1)/7),5)+1), 'Color','w', ...
                    'MarkerFaceColor',po_palette(i), 'MarkerSize',8);
            end
        else
            plot(ax, x, y, 'o', 'Color','w', 'MarkerFaceColor',[.13 .4 .67], 'MarkerSize',8);
        end
        z = find(~cellfun('isempty', Q.Flags));
        plot(ax, x(z), y(z), 'o', 'Color',[.75 .22 .17], 'MarkerSize',14, 'LineWidth',1.4);
        n = V.Names;
        if ~isempty(n)
            z = 1:numel(x);
        else
            n = Q.Cols;
        end
        r = [max(x)-min(x) max(y)-min(y)];
        for i = reshape(z,1,[])
            text(x(i)+.012*r(1), y(i)+.018*r(2), n{i}, 'Parent',ax, 'FontSize',8, 'Interpreter', ...
                'none', 'HitTest','off');
        end
        l = [min(x)-.08*r(1) max(x)+.1*r(1)];
        q = [min(y)-.08*r(2) max(y)+.1*r(2)];
        set(ax, 'XLim',l, 'YLim',q);
        plot(ax, l, [0 0], 'Color',[.83 .86 .89]);
        plot(ax, [0 0], q, 'Color',[.83 .86 .89]);
        xlabel(ax, sprintf('PC%d (%.1f%% of the variance)', a, 100*Q.Share(a)));
        ylabel(ax, sprintf('PC%d (%.1f%%)', b, 100*Q.Share(b)));
        title(ax, sprintf('PC%d against PC%d, %d most variable genes', a, b, Q.Top));
    end
    if ~isempty(num)
        c = [min(num) max(num)];
        if c(1) == c(2)
            c = c+[-.5 .5];
        end
        a = axes('Parent',p, 'Position',[.90 .3 .025 .4]);
        imagesc([0 1], c, linspace(c(1),c(2),255)', 'Parent',a);
        colormap(a, po_colors());
        set(a, 'YDir','normal', 'XTick',[], 'YAxisLocation','right', 'FontSize',8);
        po_label(p, .91, .74, V.By, 'HorizontalAlignment','center');
    elseif ~isempty(g)
        n = u;
        n(cellfun('isempty', n)) = {'(empty)'};
        po_label(p, .84, .86, V.By, 'FontWeight','bold');
        for i = 1:numel(u)
            po_label(p, .855, .86-.05*i, n{i}, 'Color',po_palette(i), 'FontWeight','bold', ...
                'FontSize',10);
        end
    end
    if any(~cellfun('isempty', Q.Flags))
        po_label(p, .5, .025, 'red ring: sample to check', 'HorizontalAlignment','center', ...
            'Color',[.75 .22 .17]);
    end
    po_finish(p, f);
end
