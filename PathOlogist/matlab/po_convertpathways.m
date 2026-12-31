function R = po_convertpathways(R, species)
%PO_CONVERTPATHWAYS  Human pathway rows (12 columns) for 'mouse' or 'rat'.
%   Uses the table orthologs_<species> (PO_PATHDB).  A gene with several orthologs becomes a family; a
%   gene without one is kept as HUMAN:<Entrez ID> and is skipped in the scores.  The pathway
%   names get '-INFERRED' after their source.
    T = po_pathdb('table', ['orthologs_' species], 4);
    T = T(2:end,:);
    [h, k] = po_firstrank(T(:,1));
    [h, o] = sort(h);
    e = [find(diff(h)); numel(h)];
    b = [1; e(1:end-1)+1];
    v = cell(numel(e), 1);
    for i = 1:numel(e)
        v{i} = sort(o(b(i):e(i)))';
    end
    O = containers.Map(T(k,1), v, 'UniformValues', false);
    M = containers.Map({'x'}, {T(:,3)});
    [u, i, j] = unique(R(:,6));  %#ok<ASGLU>
    v = u;
    for k = 1:numel(u)
        if ~isempty(u{k})
            g = expr(u{k}, 1, O, M);
            v{k} = po_joingenes(g);
        end
    end
    R(:,6) = v(j);
    R(:,1) = regexprep(R(:,1), '\(([^()]*)\)$', '($1-INFERRED)');
end

function g = ortholog(t, O, M)
    k = find(t == ':', 1);
    i = t(k+1:end);
    if ~strcmp(t(1:k-1), 'LL')
        g = {'id',{t}};   % e.g. a protein of a virus
        return;
    end
    g = {'id',{['HUMAN:' i]}};
    if isKey(O, i)
        x = M('x');
        x = x(O(i));
        g = po_joingenes('or', cellfun(@(q) {'id',{['LL:' q]}}, x(:)', 'UniformOutput', false));
    end
end

function [g, at] = expr(t, at, O, M)
    % Items joined by commas (all needed) or by | (alternatives), from position at on.
    v = {};
    s = ',';
    while true
        if t(at) == '('
            [v{end+1}, at] = expr(t, at+1, O, M);  %#ok<AGROW>
            at = at+1;
        else
            j = at;
            while j <= numel(t) && ~any(t(j) == ',|()')
                j = j+1;
            end
            v{end+1} = ortholog(t(at:j-1), O, M);  %#ok<AGROW>
            at = j;
        end
        if at > numel(t) || ~any(t(at) == ',|')
            break;
        end
        s = t(at);
        at = at+1;
    end
    op = 'and';
    if s == '|'
        op = 'or';
    end
    g = po_joingenes(op, v);
end
