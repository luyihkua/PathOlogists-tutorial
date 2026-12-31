function [p, file] = po_canvas(target, name, siz)
%PO_CANVAS  Where a picture is drawn: every PO_VIEW..., PO_HEATMAP, ... uses it.
%   target ''        a new window
%          a panel   its drawings are replaced (pages of the PathOlogist window)
%          a file    a hidden window; PO_FINISH writes the PNG file and closes it
%   siz: usual width and height, 100 = 1 inch in the saved picture.
%   Saved pictures have 300 dots per inch.  Fonts, lines and symbols follow the size of
%   the picture: it is drawn at a size where they fit (about 8 x 7 inches) and scaled as
%   a whole to the size that is saved.  po_output('width', inches) sets another width
%   for all pictures; the height follows.
    file = '';
    if nargin < 3
        siz = [1000 750];
    end
    if ~ischar(target) && ~isempty(target)
        p = target;
        po_clear(p);
        return;
    end
    v = 'on';
    u = siz;
    if ~isempty(target)
        file = target;
        v = 'off';
    end
    if ~isempty(file)
        % drawn with d inches, printed with r dots per inch: w inches at 300
        w = siz/100;
        q = po_output('width');
        if ~isempty(q)
            w = w*q/w(1);
        end
        k = sqrt(prod(w)/56);
        r = ceil(300*k);
        d = w*300/r;
        ppi = get(0,'ScreenPixelsPerInch');
        u = round(d*ppi);
    end
    p = figure('Name',name, 'NumberTitle','off', 'Color','w', 'Visible',v, 'Units','pixels', ...
        'Position',[70 60 u], 'PaperPositionMode','auto');
    if ~isempty(file)
        set(p, 'PaperUnits','inches', 'PaperSize',d, 'PaperPositionMode','manual', ...
            'PaperPosition',[0 0 d], 'InvertHardcopy','off');
        setappdata(p, 'Dots',r);
    end
end
