function po_viewshare(Q, target)
%PO_VIEWSHARE  Variance per component, and what the metadata explain of PC1 to PC3.
    if nargin < 2
        target = '';
    end
    [p, f] = po_canvas(target, 'Variance per component', [1050 560]);
    n = min(10, numel(Q.Share));
    v = 100*Q.Share(1:n);
    w = .88;
    if ~isempty(Q.Links)
        w = .36;
    end
    a = po_axes(p, [.07 .13 w .74]);
    bar(a, 1:n, v, .7, 'FaceColor',[.13 .4 .67], 'EdgeColor','none');
    h = plot(a, 1:n, cumsum(v), '-o', 'Color',[.33 .33 .33], 'MarkerFaceColor',[.33 .33 .33], ...
        'MarkerSize',4);
    legend(h, {'sum'}, 'Location','northwest');
    set(a, 'XTick',1:n, 'XLim',[.3 n+.7], 'YLim',[0 105]);
    title(a, 'Variance per component');
    xlabel(a, 'component');
    ylabel(a, '% of the variance');
    if ~isempty(Q.Links)
        [r, i] = po_firstrank(Q.Links(:,1));
        c = Q.Links(i,1);
        m = min(20, numel(c));
        M = NaN(m,3);
        P = M;
        for j = 1:size(Q.Links,1)
            if r(j) <= m
                M(r(j),Q.Links{j,2}) = Q.Links{j,4};
                P(r(j),Q.Links{j,2}) = Q.Links{j,5};
            end
        end
        b = axes('Parent',p, 'Position',[.60 .13 .30 .74]);
        Z = M;
        Z(isnan(Z)) = 0;
        imagesc(Z, 'Parent',b);
        set(b, 'CLim',[0 1], 'XTick',1:3, 'XTickLabel',{'PC1','PC2','PC3'}, 'YTick',1:m, ...
            'YTickLabel',regexprep(c(1:m),'^(.{22}).+$','$1...'), 'FontSize',8);
        colormap(b, po_colors());
        try
            set(b, 'TickLabelInterpreter','none');
        catch
        end
        title(b, 'Explained by the metadata (R squared; p value)');
        for i = 1:m
            for j = 1:3
                if ~isnan(M(i,j))
                    k = 'k';
                    if M(i,j) < .2 || M(i,j) > .8
                        k = 'w';
                    end
                    text(j, i, {sprintf('%.2f', M(i,j)); sprintf('p %.1g', P(i,j))}, 'Parent',b, ...
                        'HorizontalAlignment','center', 'FontSize',8, 'Color',k);
                end
            end
        end
        d = axes('Parent',p, 'Position',[.93 .3 .02 .4]);
        imagesc([0 1], [0 1], linspace(0,1,255)', 'Parent',d);
        colormap(d, po_colors());
        set(d, 'YDir','normal', 'XTick',[], 'YAxisLocation','right', 'FontSize',8);
    end
    po_finish(p, f);
end
