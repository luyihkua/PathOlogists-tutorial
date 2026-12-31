function [ro, co] = po_heatmap(H, target)
%PO_HEATMAP  Clustered heatmap with trees and color bar (blue low, red high, 255 levels).
%   H: X, Rows, Cols, Title, Classes (one name per column or {}), Standardize
%   (z-score per row), Limits and What (optional: color range and its name), Cluster (average linkage, Euclidean distance, as CLUSTERGRAM).
%   target: see PO_CANVAS.  For a file, the values are written too, in the order of
%   the picture, as <name>_values.txt.
    if nargin < 2
        target = '';
    end
    [p, file] = po_canvas(target, H.Title, [1200 900]);
    X = H.X;
    rows = H.Rows(:);
    cols = reshape(H.Cols,1,[]);
    M = X;
    [m, n] = size(X);
    lim = [0 1];
    what = 'score';
    if H.Standardize && n > 1
        s = std(X,0,2);
        s(s == 0) = 1;
        M = bsxfun(@rdivide, bsxfun(@minus, X, mean(X,2)), s);
        lim = [-3 3];
        what = 'z-score';
    elseif max(X(:)) > 1
        v = sort(X(~isnan(X)));
        lim = [v(max(1,round(.01*end))) v(max(1,round(.99*end)))];
        if lim(1) == lim(2)
            lim = lim+[-.5 .5];
        end
        what = 'expression';
    end
    if isfield(H,'Limits') && ~isempty(H.Limits)
        lim = H.Limits;
        what = H.What;
        if lim(1) >= lim(2)
            lim = lim(1)+[-.5 .5];
        end
    end
    if isfield(H,'What') && ~isempty(H.What)
        what = H.What;
    end
    ro = 1:m;
    co = 1:n;
    xr = [];
    xc = [];
    if H.Cluster
        [ro, xr, yr] = tree(M);
        [co, xc, yc] = tree(M');
    end
    L = .15;
    B = .14;
    T = .68;
    W = .82;
    a = axes('Parent',p, 'Position',[0 0 1 1], 'Visible','off');
    pw = po_points(a,1);
    ph = po_points(a,2);
    delete(a);
    % size that fits the height of a row, and room for the names
    fr = min(9, .92*T*ph/m);
    if fr >= 3.2
        rows = po_short(reshape(rows,1,[]), floor(.43*pw/(fr*.53)))';
        W = W-min(.45, max(cellfun(@numel, rows))*fr*.53/pw+.01);
    end
    fc = min(9, .85*W*pw/n);
    ax = axes('Parent',p, 'Position',[L B W T]);
    imagesc(M(ro,co), 'Parent',ax);
    set(ax, 'CLim',lim, 'YAxisLocation','right', 'TickLength',[0 0], 'XTick',[], 'YTick',[]);
    colormap(ax, po_colors());
    if fr >= 3.2
        set(ax, 'YTick',1:m, 'YTickLabel',rows(ro), 'FontSize',fr);
    end
    po_ticks(ax, cols(co), [.5 n+.5], fc);
    try
        set(ax, 'TickLabelInterpreter','none');
    catch
    end
    % color bar: one cell per level
    a = axes('Parent',p, 'Position',[.025 .88 .10 .022]);
    imagesc(lim, [0 1], linspace(lim(1),lim(2),255), 'Parent',a);
    colormap(a, po_colors());
    t = [lim(1) mean(lim) lim(2)];
    set(a, 'CLim',lim, 'XTick',t, 'XTickLabel', ...
        arrayfun(@(x) sprintf('%.3g',x), t, 'UniformOutput', false), 'YTick',[], 'FontSize',8, ...
        'TickLength',[0 0]);
    po_label(p, .075, .932, {what; 'low to high'}, 'HorizontalAlignment','center');
    if ~isempty(xr)
        a = axes('Parent',p, 'Position',[.02 B L-.025 T]);
        plot(a, yr, xr, 'Color',[.35 .35 .35]);
        set(a, 'YDir','reverse', 'XDir','reverse', 'YLim',[.5 m+.5]);
        axis(a, 'off');
    end
    s = 0;
    if ~isempty(H.Classes)
        [u, q, k] = unique(H.Classes(:));  %#ok<ASGLU>
        s = .022;
        C = po_palette(1:numel(u));
        a = axes('Parent',p, 'Position',[L B+T+.004 W .018]);
        image(reshape(C(k(co),:), 1, n, 3), 'Parent',a);
        axis(a,'off');
        % names side by side, as far apart as their length needs
        w = max(.12, (cellfun(@numel, u(:)')+2)*11*.62/pw);
        r = min(1, (.985-L)/sum(w));
        x = L+r*[0 cumsum(w(1:end-1))];
        for j = 1:numel(u)
            po_label(p, x(j), .975, u{j}, 'Color',C(j,:), 'FontSize',11*r, 'FontWeight','bold');
        end
    end
    if ~isempty(xc)
        a = axes('Parent',p, 'Position',[L B+T+.005+s W .07]);
        plot(a, xc, yc, 'Color',[.35 .35 .35]);
        set(a, 'XLim',[.5 n+.5]);
        axis(a, 'off');
    end
    po_label(p, .985, .945, H.Title, 'HorizontalAlignment','right', 'FontSize',11);
    if ~isempty(file)
        [d, b] = fileparts(file);
        % what the rows are: score and name in two columns
        n = reshape(H.Rows(ro),[],1);
        h = sprintf('Metric\tPathway');
        switch b
            case 'heatmap_samples'
                h = 'Sample';
            case 'heatmap_deg'
                h = 'Gene';
            case 'heatmap_genes'
                h = 'Gene';
        end
        if any(h == sprintf('\t'))
            t = {'act:','activity'; 'con:','consistency'; 'udp:','up/down probability'; 'exp:', ...
                'expression'};
            for i = 1:numel(n)
                k = find(strncmp(n{i}, t(:,1), 4));
                if isempty(k)
                    n{i} = sprintf('score\t%s', n{i});
                else
                    n{i} = sprintf('%s\t%s', t{k,2}, n{i}(5:end));
                end
            end
        end
        po_writematrix(fullfile(d, [b '_values.txt']), X(ro,co), n, cols(co), h);
    end
    po_finish(p, file);
end

function [o, x, y] = tree(X)
    % Order of the rows, and the lines of the clustering tree (one column per join).
    n = size(X,1);
    o = 1:n;
    x = [];
    y = [];
    if n < 3
        return;
    end
    d = pdist(X);
    Z = linkage(d, 'average');
    M = [num2cell(1:n) cell(1,n-1)];
    for k = 1:n-1
        M{n+k} = [M{Z(k,1)} M{Z(k,2)}];
    end
    o = M{end};
    if n <= 600
        try
            o = optimalleaforder(Z, d);
        catch
        end
    end
    p = zeros(1,2*n-1);
    p(o) = 1:n;
    h = zeros(1,2*n-1);
    x = zeros(4,n-1);
    y = x;
    for k = 1:n-1
        a = Z(k,1);
        b = Z(k,2);
        x(:,k) = [p(a) p(a) p(b) p(b)]';
        y(:,k) = [h(a) Z(k,3) Z(k,3) h(b)]';
        p(n+k) = (p(a)+p(b))/2;
        h(n+k) = Z(k,3);
    end
end
