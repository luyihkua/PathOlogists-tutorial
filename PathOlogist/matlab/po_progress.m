function go = po_progress(w, frac, msg)
%PO_PROGRESS  Update the progress shown by po_waitbar; false once Cancel is pressed.
    go = true;
    if isempty(w)
        return;
    end
    if ~ishghandle(w) || ~isempty(getappdata(w,'canceling'))
        go = false;
        return;
    end
    if nargin < 3
        msg = sprintf('Calculating... %d%% complete', floor(100*frac));
    end
    if strcmp(get(w,'Tag'), 'work')
        po_ui('work', ancestor(w,'figure'), 'step', frac);
    else
        waitbar(frac, w, msg);
    end
    drawnow
    go = ishghandle(w) && isempty(getappdata(w,'canceling'));
end
