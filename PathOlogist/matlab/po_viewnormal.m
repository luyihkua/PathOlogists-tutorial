function po_viewnormal(N, target)
%PO_VIEWNORMAL  Is the transformed value of a gene normal over the samples?
%   Genes with at least 10 non-zero samples; zero counts are left out.
    if nargin < 2
        target = '';
    end
    [p, f] = po_canvas(target, 'Normal distribution', [1200 500]);
    k = sum(~N.Zero,2) >= 10;
    if ~any(k)
        po_label(p, .5, .5, 'Too few samples for this check', 'HorizontalAlignment','center');
        po_finish(p, f);
        return;
    end
    X = N.LogCPM(k,:);
    X(N.Zero(k,:)) = NaN;
    [z, s] = standard(X);
    [r, t] = standard(2.^X);
    c = {[.6 .6 .6],[.13 .4 .67],[.75 .22 .17]};
    x = linspace(-4,4,200);
    e = linspace(-4,4,80);
    a = po_axes(p, [.06 .13 .26 .72]);
    h = [bar(a, e, po_hist(min(max(z,-4),4),e), 1, 'FaceColor',[.74 .83 .92], 'EdgeColor', ...
        'none') plot(a, e, po_hist(min(max(r,-4),4),e), 'Color',c{1}) plot(a, x, ...
        exp(-x.^2/2)/sqrt(2*pi), 'Color',c{3}, 'LineWidth',1.8)];
    legend(h, {'after voom','CPM','normal'}, 'Location','northwest');
    title(a, 'Standardized values, all genes');
    xlabel(a, 'SD units');
    q = [linspace(.0005,.01,20) linspace(.01,.99,150) linspace(.99,.9995,20)];
    u = -sqrt(2)*erfcinv(2*q);
    g = @(v) v(max(1,round(q*numel(v))));
    z = sort(z);
    r = sort(r);
    b = po_axes(p, [.39 .13 .26 .72]);
    h = plot(b, u, g(z), u, g(r), u, u, ':', 'LineWidth',1.8);
    for i = 1:3
        set(h(i), 'Color',c{mod(i,2)+1+(i==3)});
    end
    legend(h, {'after voom','CPM','normal'}, 'Location','northwest');
    set(b, 'YLim',[-5 6]);
    title(b, 'Q-Q plot');
    xlabel(b, 'normal quantile');
    ylabel(b, 'observed');
    e = linspace(-3,6,60);
    d = po_axes(p, [.72 .13 .26 .72]);
    h = [bar(d, e, po_hist(min(max(s,-3),6),e), 1, 'FaceColor',[.74 .83 .92], 'EdgeColor', ...
        'none') plot(d, e, po_hist(min(max(t,-3),6),e), 'Color',c{1}, 'LineWidth',1.5)];
    legend(h, {sprintf('after voom, median %.2f', median(s(~isnan(s)))), ...
        sprintf('CPM, median %.2f', median(t(~isnan(t))))});
    title(d, 'Skewness per gene (normal: 0)');
    xlabel(d, 'skewness');
    po_label(p, .5, .95, sprintf('%d genes with at least 10 non-zero samples; zero counts are left out', ...
        sum(k)), 'HorizontalAlignment','center');
    po_finish(p, f);
end

function [z, skew] = standard(X)
    g = isnan(X);
    n = sum(~g,2);
    Y = X;
    Y(g) = 0;
    D = bsxfun(@minus, X, sum(Y,2)./n);
    Q = D;
    Q(g) = 0;
    D = bsxfun(@rdivide, D, sqrt(sum(Q.^2,2)./n));
    z = D(isfinite(D));
    Q = D;
    Q(~isfinite(Q)) = 0;
    skew = sum(Q.^3,2)./n;
end
