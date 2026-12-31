function n = po_points(ax, side)
%PO_POINTS  Width (side 1) or height (side 2) of axes in points (1/72 inch).
    u = get(ax,'Units');
    set(ax, 'Units','pixels');
    q = get(ax,'Position');
    set(ax, 'Units',u);
    n = q(2+side)*72/get(0,'ScreenPixelsPerInch');
end
