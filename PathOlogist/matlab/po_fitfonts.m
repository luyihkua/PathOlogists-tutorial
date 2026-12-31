function po_fitfonts(p)
%PO_FITFONTS  Fonts, lines and symbols of the pictures in a panel follow its size.
%   They are as written in the code at 800 x 700 pixels.  Called when a picture is
%   drawn and when the window is resized.  In the window the smallest fonts (7) are 2
%   points larger than in the saved files, all others more.
    if isempty(p) || ~all(ishghandle(p))
        return;
    end
    for q = reshape(p,1,[])
        if ~strcmp(get(q,'Type'), 'uipanel')
            continue;
        end
        u = get(q,'Units');
        set(q, 'Units','pixels');
        s = get(q,'Position');
        set(q, 'Units',u);
        k = 9/7*min(1.6, max(.85, sqrt(s(3)*s(4)/560000)));
        h = [findall(q,'Type','axes'); findall(q,'Type','text'); findall(q,'Type', ...
            'line'); findall(q,'Type','patch')];
        if isempty(h)
            continue;
        end
        f = {'FontSize','LineWidth','MarkerSize'};
        new = find(~arrayfun(@(x) isappdata(x,'Usual'), h))';
        now = getappdata(q,'Scale');
        if isempty(now)
            now = 1;
        end
        % all sizes are read before any is changed
        for i = new
            v = NaN(1,3);
            for j = 1:3
                try
                    v(j) = get(h(i), f{j});
                catch
                end
            end
            setappdata(h(i), 'Usual',v);
        end
        if isempty(new) && abs(k-now) < .03
            continue;
        end
        setappdata(q, 'Scale',k);
        for i = 1:numel(h)
            v = getappdata(h(i),'Usual');
            for j = find(~isnan(v))
                try
                    set(h(i), f{j}, k*v(j));
                catch
                end
            end
        end
    end
end
