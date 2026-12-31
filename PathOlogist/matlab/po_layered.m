function P = po_layered(E, n, names, nMol)
%PO_LAYERED  Node positions for a layered drawing (replaces biograph/dolayout).
%   Uses MATLAB's DIGRAPH 'layered' layout for the order of nodes and spaces
%   them by label width; without DIGRAPH a simple longest-path layering is used.
    if exist('digraph', 'file') == 2 || exist('digraph', 'class') == 8
        f = figure('Visible','off');
        c = onCleanup(@() delete(f));
        h = plot(axes('Parent',f), digraph(E(:,1), E(:,2), [], n), 'Layout','layered');
        x = h.XData(:);
        y = h.YData(:);
    else
        d = zeros(n,1);
        for it = 1:min(n,60)
            old = d;
            for k = 1:size(E,1)
                if d(E(k,2)) <= d(E(k,1)) && d(E(k,1)) < 24
                    d(E(k,2)) = d(E(k,1))+1;
                end
            end
            if isequal(old, d)
                break;
            end
        end
        y = -d;
        x = (1:n)';
        for it = 1:12
            for v = 1:n
                q = [E(E(:,2)==v,1); E(E(:,1)==v,2)];
                if ~isempty(q)
                    x(v) = mean(x(q));
                end
            end
        end
    end
    P = zeros(n,2);
    lev = unique(round(y*100)/100);
    w = 40*ones(n,1);
    w(1:nMol) = 7*cellfun(@numel, names(1:nMol)) + 26;
    for k = 1:numel(lev)
        i = find(abs(y-lev(k)) < 0.01);
        [q, o] = sort(x(i));  %#ok<ASGLU>
        i = i(o);
        c = cumsum(w(i)) - w(i)/2;
        P(i,1) = c - sum(w(i))/2;
        P(i,2) = 90*k;
    end
end
