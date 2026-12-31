function N = po_network(A, title_, M, samples)
%PO_NETWORK  Nodes and edges of a pathway drawing (pw_draw in drawpw_gui.m).
%   A: database rows.  M: probability model or [].
    nm = A(:,4);
    s = strcmp(A(:,7),'active');
    nm(s) = strcat(nm(s),'+');
    s = strcmp(A(:,7),'inactive');
    nm(s) = strcat(nm(s),'-');
    [N.Mol, ia, im] = unique(nm, 'first');  %#ok<ASGLU>
    [id, ii, ix] = unique(A(:,11), 'first');  %#ok<ASGLU>
    N.nMol = numel(N.Mol);
    N.Intxn = arrayfun(@(k) sprintf('%d:%s', k, A{ii(k),12}), (1:numel(id))', 'UniformOutput', ...
        false);
    N.Nodes = [N.Mol; N.Intxn];
    N.Rows = A;
    N.MolRow = ia;
    N.Title = title_;
    N.Samples = samples;
    N.In = repmat({''},numel(id),1);
    N.Out = N.In;
    n = size(A,1);
    E = zeros(n,3);
    out = strcmp(A(:,10),'output');
    E(out,:) = [N.nMol+ix(out) im(out) find(out)];
    E(~out,:) = [im(~out) N.nMol+ix(~out) find(~out)];
    for k = 1:n
        t = [nm{k} '(' A{k,10} '), '];
        if out(k)
            N.Out{ix(k)} = [N.Out{ix(k)} t];
        else
            N.In{ix(k)} = [N.In{ix(k)} t];
        end
    end
    [q, last] = unique(E(:,1:2), 'rows', 'last');  %#ok<ASGLU>
    N.Edges = E(last,:);
    N.Score = [];
    N.Marked = [];
    if ~isempty(M)
        N.Score = po_pwcalc(A, M);
    end
    N.Pos = po_layered(N.Edges(:,1:2), numel(N.Nodes), N.Nodes, N.nMol);
end
