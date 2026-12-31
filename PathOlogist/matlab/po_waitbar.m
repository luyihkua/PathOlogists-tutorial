function w = po_waitbar(msg)
%PO_WAITBAR  Progress of a long step, with a working Cancel button: the panel below the
%   page if the window of the program runs the step, otherwise a small window.
%   Close it with PO_CLOSEBAR.
    f = findall(0, 'Type','figure', 'Tag','PathOlogistMain');
    if ~isempty(f) && ~isempty(getappdata(f(1),'Busy'))
        w = po_ui('work', f(1), 'cancel', true);
        return;
    end
    w = waitbar(0, msg, 'Name','PathOlogist', 'CreateCancelBtn','setappdata(gcbf,''canceling'',1)');
end
