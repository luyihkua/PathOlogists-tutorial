function M = po_model(UDP, probes, links, X)
%PO_MODEL  Lookup used to turn molecule links into present/absent probabilities.
%   M.Rows maps an Entrez ID to the UDP rows.  X: expression like UDP, decides which member
%   of a family counts; without it ([]) the member with the highest probability counts.
    M.UDP = UDP;
    M.Level = UDP;
    if nargin > 3 && ~isempty(X)
        M.Level = X;
    end
    M.Rows = containers.Map('KeyType','char','ValueType','any');
    [tf, loc] = ismember(links(:,1), probes);   % loc: first row with that name
    g = links(tf,2);
    loc = loc(tf);
    [u, ia, ic] = unique(g);  %#ok<ASGLU>
    [ic, o] = sort(ic);
    loc = loc(o);
    e = [find(diff(ic)); numel(ic)];
    s = [1; e(1:end-1)+1];
    if isempty(loc)
        return;
    end
    v = cell(numel(u), 1);
    for k = 1:numel(u)
        v{k} = loc(s(k):e(k));
    end
    M.Rows = containers.Map(u(:)', v(:)', 'UniformValues', false);
end
