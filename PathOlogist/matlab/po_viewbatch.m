function po_viewbatch(B, what, condition, target)
%PO_VIEWBATCH  Pictures of the batch correction (PO_BATCH, po_session('batch', ...)).
%   'pca'        PC1 against PC2 before (left) and after (right), colored by batch and,
%                below, by condition
%   'explained'  share of the variance that batch and condition explain
    if nargin < 4
        target = '';
    end
    switch what
        case 'pca'
            n = {'Batch'};
            v = {B.Batch};
            if ~isempty(condition)
                n{2} = 'Condition';
                v{2} = condition;
            end
            m = numel(n);
            [p, f] = po_canvas(target, 'Batch correction', [1200 500*m]);
            q = {B.Before, B.After};
            t = {'before','after the correction'};
            for i = 1:m
                for j = 1:2
                    one(p, [.06+.44*(j-1) 1-i*.96/m+.09/m^.5 .34 .96/m-.15/m^.5], q{j}, v{i}, ...
                        sprintf('%s, %s', n{i}, t{j}));
                end
                u = unique(v{i}(:));
                y = 1-(i-1)*.96/m-.07;
                po_label(p, .89, y, n{i}, 'FontWeight','bold');
                for k = 1:min(12,numel(u))
                    po_label(p, .90, y-.032*k, u{k}, 'Color',po_palette(k), 'FontWeight','bold', ...
                        'FontSize',9);
                end
            end
        case 'explained'
            [p, f] = po_canvas(target, 'Variance explained', [900 420]);
            a = po_axes(p, [.12 .18 .60 .74]);
            m = numel(B.Names);
            c = [.72 .77 .82; .13 .4 .67];
            V = 100*B.Share;
            for i = 1:m
                for j = 1:2
                    y = i+(j-1.5)*.36;
                    patch([0 V(i,j) V(i,j) 0], y+[-.17 -.17 .17 .17], c(j,:), 'EdgeColor', ...
                        'none', 'Parent',a);
                    text(V(i,j), y, sprintf(' %.1f%%', V(i,j)), 'Parent',a, 'FontSize',8);
                end
                plot(a, V(i,[3 3]), i+[-.42 .42], ':', 'Color',[.27 .27 .27], 'LineWidth',1.4);
            end
            set(a, 'YDir','reverse', 'YLim',[.4 m+.6], 'YTick',1:m, 'YTickLabel',B.Names, ...
                'XLim',[0 1.2*max([V(:); 1])]);
            xlabel(a, 'variance explained, 500 most variable genes (%)');
            po_label(p, .75, .70, 'before', 'Color',[.5 .56 .62], 'FontWeight','bold');
            po_label(p, .75, .60, 'after the correction', 'Color',c(2,:), 'FontWeight','bold');
            po_label(p, .75, .50, 'dotted: expected by chance');
    end
    po_finish(p, f);
end

function one(p, pos, Q, g, name)
    a = po_axes(p, pos);
    x = Q.Scores(:,1);
    y = Q.Scores(:,2);
    g = g(:);
    u = unique(g);
    s = 'os^dv';
    for i = 1:numel(u)
        z = strcmp(g, u{i});
        plot(a, x(z), y(z), s(mod(floor((i-1)/7),5)+1), 'Color','w', 'MarkerFaceColor', ...
            po_palette(i), 'MarkerSize',7);
    end
    r = [max(x)-min(x) max(y)-min(y)]+eps;
    l = [min(x)-.08*r(1) max(x)+.08*r(1)];
    q = [min(y)-.08*r(2) max(y)+.08*r(2)];
    plot(a, l, [0 0], 'Color',[.83 .86 .89]);
    plot(a, [0 0], q, 'Color',[.83 .86 .89]);
    set(a, 'XLim',l, 'YLim',q);
    title(a, name);
    xlabel(a, sprintf('PC1 (%.1f%%)', 100*Q.Share(1)));
    ylabel(a, sprintf('PC2 (%.1f%%)', 100*Q.Share(2)));
end
