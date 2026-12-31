function po_ticks(ax, names, x, s)
%PO_TICKS  One name per sample below the axes, turned by 90 degrees, in the size that
%   fits between two samples; none if that is too small to read.
%   x: range of the horizontal axis (default 0 to n+1); s: font size (default: fits)
    n = numel(names);
    if nargin < 3
        x = [0 n+1];
    end
    set(ax, 'XLim',x, 'XTick',[]);
    if nargin < 4
        s = min(8, .85*po_points(ax,1)/diff(x));
    end
    if s < 3.2
        return;
    end
    % text and not tick labels: they have their own size in every release
    h = text(((1:n)-x(1))/diff(x), repmat(-.012,1,n), names, 'Parent',ax, 'Units','normalized', ...
        'Rotation',90, 'HorizontalAlignment','right', 'VerticalAlignment','middle', ...
        'Interpreter','none', 'FontSize',s);
    set(h, 'HitTest','off');
end
