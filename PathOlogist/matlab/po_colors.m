function c = po_colors()
%PO_COLORS  Color scale of all heatmaps: 255 levels from blue (low) through
%   white (middle) to red (high).  The same colors as heatmap.color_scale in Python.
    t = (0:254)'/254;
    up = min(1, 2*t);
    down = min(1, 2-2*t);
    c = [up min(up,down) down];
end
