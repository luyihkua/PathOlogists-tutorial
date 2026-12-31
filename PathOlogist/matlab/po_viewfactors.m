function po_viewfactors(N, cols, target)
%PO_VIEWFACTORS  TMM factors, and library sizes before and after them.
    if nargin < 3
        target = '';
    end
    [p, f] = po_canvas(target, 'TMM factors', [1100 500]);
    a = po_axes(p, [.07 .2 .52 .7]);
    bar(a, 1:numel(cols), log2(N.Factors), .8, 'FaceColor',[.27 .47 .67], 'EdgeColor','none');
    title(a, 'TMM factor');
    ylabel(a, 'log2 factor');
    po_ticks(a, cols);
    b = po_axes(p, [.67 .2 .30 .7]);
    e = N.Library.*N.Factors/1e6;
    m = [0 1.05*max([N.Library/1e6 e])];
    plot(b, m, m, ':', 'Color',[.33 .33 .33]);
    plot(b, N.Library/1e6, e, 'o', 'Color',[.13 .4 .67], 'MarkerFaceColor',[.13 .4 .67], ...
        'MarkerSize',4);
    title(b, 'Library size');
    xlabel(b, 'million reads');
    ylabel(b, 'effective (x TMM factor)');
    po_finish(p, f);
end
