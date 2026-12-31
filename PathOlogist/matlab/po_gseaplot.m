function po_gseaplot(G, i, target)
%PO_GSEAPLOT  Running enrichment score of one gene set over the ranked genes.
    if nargin < 3
        target = '';
    end
    [p, file] = po_canvas(target, G.Names{i}, [900 560]);
    n = numel(G.Stats);
    x = G.Members{i};
    h = zeros(n,1);
    h(x) = abs(G.Stats(x));
    in = false(n,1);
    in(x) = true;
    r = cumsum(h)/sum(h)-cumsum(~in)/(n-numel(x));
    v = G.Values(i,:);
    c = [.13 .4 .67];
    if v(3) > 0
        c = [.75 .22 .17];
    end
    a = po_axes(p, [.09 .42 .88 .44]);
    plot(a, 1:n, r, 'Color',c, 'LineWidth',1.8);
    hold(a,'on');
    plot(a, [1 n], [0 0], 'Color',[.6 .65 .69]);
    if v(3) > 0
        [q, k] = max(r);
    else
        [q, k] = min(r);
    end
    plot(a, [k k], [0 q], 'k');
    ylabel(a, 'running score');
    set(a, 'XLim',[1 n], 'XTickLabel',{});
    title(a, {G.Names{i}, sprintf('NES %.2f, p = %.3g, adjusted p = %.3g; %d core genes of %d', ...
        v([3 4 5 8 1]))}, 'Interpreter','none');
    b = po_axes(p, [.09 .33 .88 .07]);
    X = [x x]';
    plot(b, X, repmat([0;1],1,numel(x)), 'Color',[.32 .38 .43]);
    set(b, 'XLim',[1 n], 'YTick',[], 'XTickLabel',{});
    d = po_axes(p, [.09 .12 .88 .19]);
    area(d, 1:n, G.Stats, 'FaceColor',[.62 .7 .78], 'EdgeColor','none');
    set(d, 'XLim',[1 n]);
    ylabel(d, 'statistic');
    xlabel(d, 'rank in the ordered gene list');
    po_finish(p, file);
end
