function po_label(p, x, y, str, varargin)
%PO_LABEL  Free text in a panel or window (normalized position; no ANNOTATION needed).
    a = findobj(get(p,'Children'), 'flat', 'Tag','po_text');
    if isempty(a)
        a = axes('Parent',p, 'Units','normalized', 'Position',[0 0 1 1], 'XLim',[0 1], 'YLim', ...
            [0 1], 'Visible','off', 'Tag','po_text', 'HitTest','off');
    end
    text(x, y, str, 'Parent',a(1), 'FontSize',9, 'Interpreter','none', 'VerticalAlignment', ...
        'middle', varargin{:});
end
