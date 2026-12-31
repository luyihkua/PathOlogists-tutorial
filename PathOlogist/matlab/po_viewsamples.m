function po_viewsamples(Q, target)
%PO_VIEWSAMPLES  Class sizes, sample values and survival, whichever were entered.
    if nargin < 2
        target = '';
    end
    [p, f] = po_canvas(target, 'Sample data', [1000 400]);
    w = {};
    if ~isempty(Q.Class)
        w{end+1} = 'c';
    end
    if ~isempty(Q.Value)
        w{end+1} = 'v';
    end
    if ~isempty(Q.Survival) && ~isempty(Q.Censor)
        w{end+1} = 's';
    end
    n = numel(w);
    if n == 0
        po_label(p, .5, .5, 'Enter the condition, a value or survival data to see a summary here', ...
            'HorizontalAlignment','center', 'Color',[.33 .33 .33]);
    end
    for k = 1:n
        a = po_axes(p, [(k-1)/n+.055 .2 1/n-.09 .66]);
        switch w{k}
            case 'c'
                [u, q, g] = unique(Q.Class(:));  %#ok<ASGLU>
                m = accumarray(g(:),1);
                C = po_palette(1:numel(u));
                for i = 1:numel(u)
                    bar(a, i, m(i), .6, 'FaceColor',C(i,:), 'EdgeColor','none');
                    text(i, m(i), sprintf('%d',m(i)), 'Parent',a, 'HorizontalAlignment', ...
                        'center', 'VerticalAlignment','bottom');
                end
                set(a, 'XTick',1:numel(u), 'XTickLabel',u, 'XLim',[.4 numel(u)+.6], 'YLim', ...
                    [0 1.18*max(m)]);
                title(a, 'Samples per condition');
            case 'v'
                v = Q.Value(~isnan(Q.Value));
                [h, c] = po_hist(v, 20);
                bar(a, c, h*numel(v)*(c(2)-c(1)), 1, 'FaceColor',[.27 .47 .67], 'EdgeColor','w');
                title(a, sprintf('Value (%d missing)', sum(isnan(Q.Value))));
            case 's'
                r = ~isnan(Q.Survival) & ~isnan(Q.Censor);
                [T, V, ct, cs] = po_kmcurve(Q.Survival(r), Q.Censor(r));
                stairs(a, T, V, 'Color',[.13 .4 .67], 'LineWidth',1.8);
                plot(a, ct, cs, '+', 'Color',[.13 .4 .67]);
                set(a, 'YLim',[0 1.05]);
                xlabel(a, 'time');
                title(a, sprintf('Survival (%d events, %d censored)', sum(Q.Censor(r) == 0), ...
                    sum(Q.Censor(r) ~= 0)));
        end
    end
    po_finish(p, f);
end
