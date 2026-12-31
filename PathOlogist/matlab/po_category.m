function c = po_category(names, own)
%PO_CATEGORY  Category of pathways, for the result tables (table categories, PO_PATHDB).
%   names: cell of pathway names;  own: cell {name, category} of files of the user (PO_LOADDB).
%   Reactome: top level of its hierarchy, several are separated by '; ';  KEGG: section of the
%   map;  NCI/Nature and BioCarta have no categories: the names of the Reactome top levels were
%   assigned from the name and the genes of each pathway;  own files: section of the KEGG map,
%   or the pathway at the top of the file.  The table can be edited; the Python program reads
%   it too.  A pathway that is not in it is 'not classified'.  The pathways of mouse and rat
%   have the category of the human pathway.
%   n = po_category('plain', names)   the name for the comparison, and the source, behind a tab
    persistent key exact any_
    if ischar(names)
        c = plain(own);
        return;
    end
    if nargin < 2
        own = cell(0,2);
    end
    k = po_pathdb('stamp');
    if ~strcmp(key, k) || isempty(any_)
        T = po_pathdb('table', 'categories', 3);
        T = T(2:end,:);
        n = plain(strcat(T(:,2), '(', T(:,1), ')'));
        [u, i] = unique(n, 'first');
        exact = {u, T(i,3)};
        [u, i] = unique(regexprep(n, '\t.*$', ''), 'first');
        any_ = {u, T(i,3)};
        key = k;
    end
    n = plain(names(:));
    b = regexprep(n, '\t.*$', '');
    c = repmat({'not classified'}, numel(n), 1);
    L = {plain_(own(:,1)), own(:,2), b; any_{1}, any_{2}, b; exact{1}, exact{2}, n};
    for j = 1:3
        if isempty(L{j,1})
            continue;
        end
        [t, i] = ismember(L{j,3}, L{j,1});
        c(t) = L{j,2}(i(t));
    end
    c = reshape(c, size(names));
end

function n = plain(names)
    % 'Name [2](SOURCE-INFERRED)' -> 'name', tab, 'source'
    n = lower(strtrim(names(:)));
    n = regexprep(n, '-inferred\)$', ')');
    n = regexprep(n, '\s*(?:\[\d+\]\s*)?\(([^()]*)\)$', sprintf('\t$1'));
end

function n = plain_(names)
    n = regexprep(plain(names), '\t.*$', '');
end
