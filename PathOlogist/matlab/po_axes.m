function ax = po_axes(p, pos)
%PO_AXES  Axes in a panel or window, at normalized position pos.
    ax = axes('Parent',p, 'Units','normalized', 'Position',pos, 'FontSize',8, 'Box','off');
    hold(ax,'on');
end
