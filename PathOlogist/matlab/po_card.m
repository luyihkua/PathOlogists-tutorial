function po_card(p, kind, varargin)
%PO_CARD  Small pictures of the Input layout.
%   'bars', values, label | 'hist', values 0-1, label | 'share', k, n |
%   'sources', pathway names | 'groups', condition of every sample | 'none'
    po_clear(p);
    c = [.13 .4 .67];
    switch kind
        case 'bars'
            a = po_axes(p, [.22 .27 .74 .66]);
            bar(a, varargin{1}, .85, 'FaceColor',c, 'EdgeColor','none');
            set(a, 'XLim',[0 numel(varargin{1})+1], 'FontSize',7);
            xlabel(a, 'samples');
            ylabel(a, varargin{2});
        case 'hist'
            x = varargin{1};
            x = x(~isnan(x));
            a = po_axes(p, [.06 .27 .88 .66]);
            n = accumarray(min(40, max(1, floor(x(:)*40)+1)), 1, [40 1])';
            bar(a, (.5:39.5)/40, n, 1, 'FaceColor',c, 'EdgeColor','none');
            set(a, 'XLim',[0 1], 'YTick',[], 'FontSize',7);
            xlabel(a, varargin{2});
        case 'share'
            q = varargin{1}/max(1,varargin{2});
            a = po_axes(p, [.1 .06 .8 .88]);
            axis(a, 'equal');
            axis(a, 'off');
            ring(a, 0, 1, [.85 .89 .93]);
            ring(a, 0, q, c);
            set(a, 'XLim',[-1.05 1.05], 'YLim',[-1.05 1.05]);
            text(0, 0, {sprintf('%.0f%%',100*q); 'linked'}, 'Parent',a, 'HorizontalAlignment', ...
                'center', 'FontSize',9);
        case 'groups'
            [u, q, g] = unique(varargin{1}(:));  %#ok<ASGLU>
            n = accumarray(g(:),1);
            u = regexprep(u(1:min(8,end)), '^(.{14}).*$', '$1');
            C = po_palette(1:numel(u));
            a = po_axes(p, [.30 .24 .66 .70]);
            hold(a, 'on');
            for i = 1:numel(u)
                patch([0 n(i) n(i) 0], i+[-.33 -.33 .33 .33], C(i,:), 'EdgeColor','none', ...
                    'Parent',a);
                text(n(i), i, sprintf(' %d',n(i)), 'Parent',a, 'FontSize',7.5);
            end
            hold(a, 'off');
            set(a, 'YDir','reverse', 'YTick',1:numel(u), 'YTickLabel',u, 'YLim', ...
                [.4 numel(u)+.6], 'XLim',[0 1.25*max(n)], 'FontSize',7);
            xlabel(a, 'samples');
        case 'sources'
            t = regexp(varargin{1}, '\(([^()]*)\)$', 'tokens', 'once');
            k = cellfun('isempty', t);
            t(k) = {{'other'}};
            t = upper(cellfun(@(x) x{1}, t, 'UniformOutput', false));
            [u, q, g] = unique(t(:));  %#ok<ASGLU>
            n = accumarray(g(:),1);
            [q, o] = sort(-n);  %#ok<ASGLU>
            o = o(1:min(6,end));
            n = n(o);
            u = regexprep(strrep(u(o), '-INFERRED', ''), '^(.{14}).*$', '$1');
            a = po_axes(p, [.34 .22 .62 .72]);
            barh(a, 1:numel(n), n, .7, 'FaceColor',c, 'EdgeColor','none');
            for i = 1:numel(n)
                text(n(i), i, sprintf(' %d',n(i)), 'Parent',a, 'FontSize',7.5);
            end
            set(a, 'YDir','reverse', 'YTick',1:numel(n), 'YTickLabel',u, 'YLim', ...
                [.4 numel(n)+.6], 'XLim',[0 1.25*max(n)], 'FontSize',7);
            xlabel(a, 'pathways');
    end
end

function ring(a, from, to, c)
    t = pi/2-2*pi*linspace(from, to, 90);
    if to > from
        patch([cos(t) .62*fliplr(cos(t))], [sin(t) .62*fliplr(sin(t))], c, 'EdgeColor','none', ...
            'Parent',a);
    end
end
