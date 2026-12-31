function S = po_pwcalc(A, M)
%PO_PWCALC  Interaction scores for database rows A (pw_calc + get_molList).
%   With p = up/down probability of a molecule in a sample (PO_MOLPROB):
%     activity    = prod p(input) * prod p(agent) * prod (1-p(inhibitor))
%     consistency = activity*p(output) + (1-activity)*(1-p(output)), mean over outputs
%   An agent (enzyme, activator) is needed like an input; an inhibitor must be absent.
%   Small molecules and DNA are present (1) as input, agent or output, and are not used
%   as inhibitor.  Molecules without a measured gene are skipped.  An interaction has no
%   score (NaN) if its inputs, agents and inhibitors have genes, but none was measured, and
%   no consistency if no output was measured.  A gene that occurs in several inputs and
%   agents (e.g. an enzyme that is also listed as input) is counted once.
%   S.Skipped: a gene of the interaction is not in the data.
    n = size(M.UDP,2);
    [u, ia, ic] = unique(A(:,5), 'first');
    P = NaN(numel(u), n);
    Q = cell(numel(u), 1);
    free = false(numel(u), 1);
    part = free;
    for k = 1:numel(u)
        [P(k,:), Q{k}] = po_molprob(M, A{ia(k),3}, A{ia(k),6});
        free(k) = isempty(Q{k});
        part(k) = ~free(k) && Q{k}.Skipped;
    end
    none = ~free & isnan(P(:,1));
    part = part | none;
    ic = ic(:);
    S.RowProb = P(ic,:);
    [S.ID, i1, map] = unique(A(:,11));  %#ok<ASGLU>
    m = numel(S.ID);
    S.Map = map(:);
    S.Activity = NaN(m,n);
    S.Consistency = NaN(m,n);
    S.Scorable = false(m,1);
    S.HasOutput = false(m,1);
    S.Skipped = false(m,1);
    S.Edge = NaN(size(A,1), n);   % consistency per output row
    role = A(:,10);
    act = strcmp(role,'agent') | strcmp(role,'input') | strcmp(role,'regulator');
    inh = strcmp(role,'inhibitor');
    out = strcmp(role,'output');
    [s, o] = sort(S.Map);
    e = [find(diff(s)); numel(s)];
    b = [1; e(1:end-1)+1];
    for k = 1:m
        r = o(b(k):e(k));
        need = firsts(ic(r(act(r))));
        stop = firsts(ic(r(inh(r))));
        need = need(~free(need));
        stop = stop(~free(stop));
        S.Skipped(k) = any(part(ic(r)));
        if ~isempty([need; stop]) && all(none([need; stop]))
            continue;
        end
        need = need(~none(need));
        stop = stop(~none(stop));
        a = prod([ones(1,n); P(need,:)], 1);
        g = cell(numel(need), 1);
        for i = 1:numel(need)
            g{i} = Q{need(i)}.Rows;
        end
        g = vertcat(g{:});
        if numel(unique(g)) < numel(g)
            a = once(M, Q(need));
        end
        a = a .* prod([ones(1,n); 1-P(stop,:)], 1);
        S.Activity(k,:) = a;
        S.Scorable(k) = true;
        q = r(out(r));
        q = q(~none(ic(q)));
        if isempty(q)
            continue;
        end
        p = S.RowProb(q,:);
        aa = repmat(a, numel(q), 1);
        c = aa.*p + (1-aa).*(1-p);
        S.Edge(q,:) = c;
        S.HasOutput(k) = true;
        S.Consistency(k,:) = mean(c,1);
    end
end

function v = firsts(v)
    [u, i] = unique(v(:), 'first');  %#ok<ASGLU>
    v = v(sort(i));
    v = v(:);
end

function a = once(M, Q)
    % Product over the genes of several molecules, every gene once.
    R = zeros(0,1);
    K = false(0, size(M.UDP,2));
    for i = 1:numel(Q)
        [tf, at] = ismember(Q{i}.Rows, R);
        for j = find(tf(:)')
            K(at(j),:) = K(at(j),:) | Q{i}.Mask(j,:);
        end
        R = [R; Q{i}.Rows(~tf)];  %#ok<AGROW>
        K = [K; Q{i}.Mask(~tf,:)];  %#ok<AGROW>
    end
    V = M.UDP(R,:);
    V(~K) = 1;
    a = prod(V, 1);
end
