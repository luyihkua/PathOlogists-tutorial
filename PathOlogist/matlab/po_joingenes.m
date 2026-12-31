function g = po_joingenes(op, parts)
%PO_JOINGENES  Gene structure of a molecule from the structures of its parts.
%   g: {op, texts}: {'id', {'LL:5'}} one gene; {'and', ...} a complex, all parts are
%   needed; {'or', ...} a family, one of them is enough; [] no gene.
%   po_joingenes(g) returns the text for the gene column: a comma joins parts that are
%   all needed, (a|b) are alternatives, e.g. LL:5,(LL:7|LL:8|(LL:1,LL:2)).
    if nargin < 2
        g = write_(op);
        return;
    end
    t = {};
    g = [];
    for i = 1:numel(parts)
        p = parts{i};
        if isempty(p)
            continue;
        end
        if strcmp(p{1}, op)
            t = [t p{2}];  %#ok<AGROW>
        else
            x = write_(p);
            if strcmp(p{1},'and')
                x = ['(' x ')'];
            end
            t{end+1} = x;
        end
        if isempty(g)
            g = p;
        end
    end
    [u, k] = unique(t, 'first');
    if numel(u) > 1
        g = {op, t(sort(k))};
    end
end

function t = write_(g)
    if isempty(g)
        t = '';
        return;
    end
    switch g{1}
        case 'id'
            t = g{2}{1};
        case 'and'
            t = strjoin(g{2}, ',');
        otherwise
            t = ['(' strjoin(g{2}, '|') ')'];
    end
end
