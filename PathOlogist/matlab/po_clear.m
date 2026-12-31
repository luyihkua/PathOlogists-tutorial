function po_clear(p)
%PO_CLEAR  Remove the drawings of a panel (axes and legends); controls stay.
    k = get(p,'Children');
    if isempty(k)
        return;
    end
    k = k(~strcmp(get(k,{'Type'}), 'uicontrol'));
    l = k(strcmp(get(k,{'Tag'}), 'legend'));
    delete(l);
    k = k(ishghandle(k));
    delete(k);
end
