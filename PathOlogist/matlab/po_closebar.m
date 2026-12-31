function po_closebar(w)
%PO_CLOSEBAR  End of the progress shown by PO_WAITBAR.
    if isempty(w) || ~ishghandle(w)
        return;
    end
    if strcmp(get(w,'Tag'), 'work')
        po_ui('work', ancestor(w,'figure'), 'cancel', false);
    else
        delete(w);
    end
end
