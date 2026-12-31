function po_viewnorm(Y, N, cols, target, corrected)
%PO_VIEWNORM  Non-zero values per sample before and after TMM + voom.
%   corrected: Y are batch-corrected counts
    if nargin < 4
        target = '';
    end
    t = {'Raw counts','Batch-corrected counts'};
    t = t{1+(nargin > 4 && corrected)};
    [p, f] = po_canvas(target, 'Before and after normalization');
    Z = N.Zero;
    R = log2(max(Y,1));
    R(Z) = NaN;
    L = N.LogCPM;
    L(Z) = NaN;
    half(p, .56, R, cols, [t ', log2 (non-zero)'], 'log2 count');
    half(p, .07, L, cols, 'After TMM + voom (non-zero)', 'log2-CPM');
    po_finish(p, f);
end

function half(p, y, X, cols, name, label)
    n = size(X,2);
    S = sort(X,1);
    m = size(X,1);
    k = max(1,sum(~isnan(X),1));
    q = @(r) S(sub2ind([m n], max(1,round(r*k)), 1:n));
    a = q(.05);
    b = q(.25);
    d = q(.75);
    e = q(.95);
    x = 1:n;
    w = .35;
    ax = po_axes(p, [.06 y+.06 .54 .32]);
    plot(ax, [x; x], [a; e], 'Color',[.62 .7 .78]);
    patch([x-w; x+w; x+w; x-w], [b; b; d; d], [.74 .83 .92], 'EdgeColor',[.27 .47 .67], ...
        'Parent',ax);
    plot(ax, [x-w; x+w], [q(.5); q(.5)], 'Color',[.75 .22 .17], 'LineWidth',1.6);
    title(ax, [name '; box: quartiles, line: 5-95%, red: median']);
    ylabel(ax, label);
    po_ticks(ax, cols);
    v = X(~isnan(X));
    c = linspace(min(v), max(v), 60);
    bx = po_axes(p, [.67 y+.06 .30 .32]);
    for j = 1:min(n,200)
        plot(bx, c, po_hist(X(:,j),c), 'Color',[.45 .6 .75]);
    end
    title(bx, 'Density, one line per sample');
    xlabel(bx, label);
    set(bx, 'XLim',c([1 end]));
end
