function po_viewgene(S, i, target)
%PO_VIEWGENE  One gene over all samples: expression, up/down probability and fit.
%   S: PO_SESSION.  Samples are ordered and colored by class.  Genes have no network.
    if nargin < 3
        target = '';
    end
    name = po_genelabel(S.Rows(i), S.Symbols(i));
    [p, f] = po_canvas(target, ['Gene: ' name{1}], [1100 800]);  %#ok<ASGLU>
    % chromosome and description
    if ~isempty(S.Annot)
        c = S.Annot{i,1};
        if ~isempty(c) && numel(c) < 3
            c = ['chromosome ' c];
        end
        c = [name {c} S.Annot(i,5)];
        name = {strjoin(c(~cellfun('isempty', c)), ', ')};
    end
    n = numel(S.Cols);
    c = S.Smp.Class;
    o = 1:n;
    g = ones(1,n);
    u = {''};
    if numel(c) == n
        [u, q, g] = unique(c(:));  %#ok<ASGLU>
        [q, o] = sort(g);  %#ok<ASGLU>
        g = reshape(g(o),1,[]);
        o = o(:)';
    end
    C = repmat([.13 .4 .67], numel(u), 1);
    if numel(c) == n
        C = po_palette(1:numel(u));
    end
    full = ~isempty(S.X) && ~isempty(S.Fits);
    m = ~isempty(S.U) + ~isempty(S.X) + full;
    H = .94/m;
    at = @(k) [.08 1-.02-k*H+.075 .89 H-.13];
    if ~isempty(S.X)
        x = S.X(i,o);
        a = po_axes(p, at(1));
        h = [];
        for k = 1:numel(u)
            h(k) = bar(a, find(g == k), x(g == k), .8, 'FaceColor',C(k,:), 'EdgeColor','none');
        end
        l = u(:)';
        z = find(x == 0);
        if ~isempty(z)
            h(end+1) = plot(a, z, zeros(size(z)), 'x', 'Color',[.33 .33 .33]);
            l{end+1} = 'zero count';
        end
        k = ~cellfun('isempty', l);
        if any(k)
            legend(h(k), l(k), 'Location','northeast', 'Orientation','horizontal');
        end
        set(a, 'XLim',[0 n+1], 'XTick',[], 'YLim',[0 1.25*max([x 1])]);
        ylabel(a, 'normalized expression');
        title(a, name{1}, 'Interpreter','none');
    end
    if isempty(S.U)
        po_ticks(a, S.Cols(o));
        po_finish(p, f);
        return;
    end
    a = po_axes(p, at(1+~isempty(S.X)));
    for k = 1:numel(u)
        plot(a, find(g == k), S.U(i,o(g == k)), 'o', 'Color',C(k,:), 'MarkerFaceColor',C(k,:), ...
            'MarkerSize',5);
    end
    set(a, 'YLim',[-.05 1.05]);
    ylabel(a, 'P(up)');
    po_ticks(a, S.Cols(o));
    if isempty(S.X)
        title(a, name{1}, 'Interpreter','none');
    end
    if full
        po_viewfit(S, i, p, at(3));
    end
    po_finish(p, f);
end
