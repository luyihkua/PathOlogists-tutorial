function R = po_mergepathways(T, taken, first, ids)
%PO_MERGEPATHWAYS  One table from the pathway files in T (cells of PO_READPATHWAYS).
%   Pathways, molecules and interactions are numbered anew (first: leading digit of the
%   numbers, 9 for own files); pathway names stay unique, also against the names in TAKEN.
%   ids: per file a cell {pathway, Reactome ID}; a pathway that is in several files is
%   used once.
    if nargin < 2
        taken = {};
    end
    if nargin < 3
        first = 9;
    end
    if nargin < 4
        ids = {};
    end
    seen = containers.Map('KeyType','char','ValueType','logical');
    for t = 1:numel(T)
        if t <= numel(ids) && ~isempty(ids{t})
            k = ~cellfun('isempty', ids{t}(:,2));
            q = ids{t}(k,:);
            r = isKey(seen, q(:,2));
            T{t} = T{t}(~ismember(T{t}(:,1), q(r,1)),:);
            for i = 1:size(q,1)
                seen(q{i,2}) = true;
            end
        end
        T{t}(:,13) = {sprintf('%d',t)};
    end
    R = vertcat(T{:});
    n = size(R,1);
    s = repmat({char(1)}, n, 1);
    j = @(c) strcat_all(R, c, s);
    [pw, ip] = po_firstrank(j([13 1 2]));
    mol = po_firstrank(j([3 4 6 7 8 9]));
    in = po_firstrank(j([13 1 2 11]));
    used = containers.Map('KeyType','char','ValueType','logical');
    taken = lower(taken);
    for k = 1:numel(taken)
        used(taken{k}) = true;
    end
    names = cell(numel(ip),1);
    for k = 1:numel(ip)
        a = R{ip(k),1};
        b = a;
        i = 1;
        p = find(a == '(', 1, 'last');
        while isKey(used, lower(b))
            i = i+1;
            if ~isempty(p) && p > 1 && a(end) == ')'
                b = sprintf('%s [%d]%s', a(1:p-1), i, a(p:end));
            else
                b = sprintf('%s [%d]', a, i);
            end
        end
        used(lower(b)) = true;
        names{k} = b;
    end
    num = @(x, o) arrayfun(@(q) sprintf('%d',q), x+o, 'UniformOutput', false);
    R(:,1) = names(pw);
    R(:,2) = num(pw,first*1e5);
    R(:,5) = num(mol,first*1e6);
    R(:,11) = num(in,first*1e7);
    R = R(:,1:12);
end

function k = strcat_all(R, c, s)
    q = cell(1, 2*numel(c));
    for i = 1:numel(c)
        q{2*i-1} = R(:,c(i));
        q{2*i} = s;
    end
    k = cellfun(@(varargin) [varargin{:}], q{:}, 'UniformOutput', false);
end
