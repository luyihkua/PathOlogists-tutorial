function [names, values] = po_groupings(S)
%PO_GROUPINGS  Columns by which samples can be colored: the condition first, then the
%   other metadata.  Empty if the metadata do not belong to all samples of the counts.
    names = {};
    values = {};
    c = S.Smp.Class(:);
    n = numel(S.Cols);
    if ~isempty(S.MCols) && numel(S.MCols) ~= n
        return;
    end
    if numel(c) == n
        names = {'Condition'};
        values = {c};
    end
    for j = 1:numel(S.Meta.Names)
        v = S.Meta.Values{j}(:);
        if numel(v) == n && ~isequal(v, c)
            names{end+1} = S.Meta.Names{j};
            values{end+1} = v;
        end
    end
end
