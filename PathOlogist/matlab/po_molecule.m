function q = po_molecule(M, link)
%PO_MOLECULE  The genes of a molecule that count in each sample.
%   q.Rows     rows of the data that are used
%   q.Mask     rows x samples: true where a row is used
%   q.Level    expression per sample; of a complex: of its least expressed part
%   q.Skipped  true if a gene of the molecule is not in the data
%   A comma joins the parts of a complex: all measured parts are needed.  (a|b) is a
%   family: in each sample the measured member with the highest expression counts.
%   Genes that are not in the data are skipped, never counted as 0.
    if any(link == '|')
        q = expr(M, link, 1);
    else
        g = po_parselink(link);
        [u, i] = unique(g, 'first');  %#ok<ASGLU>
        g = g(sort(i));
        v = cell(1, numel(g));
        for i = 1:numel(g)
            v{i} = gene(M, g{i});
        end
        q = all_of(v);
    end
    if ~isempty(regexp(link, 'HUMAN:|NOID:', 'once'))
        q.Skipped = true;
    end
end

function q = gene(M, g)
    q = struct('Rows',zeros(0,1), 'Mask',false(0,size(M.UDP,2)), 'Level',[], 'Skipped',true);
    if isempty(g) || ~isKey(M.Rows, g)
        return;
    end
    r = M.Rows(g);
    v = cell(1, numel(r));
    for i = 1:numel(r)
        v{i} = struct('Rows',r(i), 'Mask',true(1,size(M.UDP,2)), 'Level',M.Level(r(i),:), ...
            'Skipped',false);
    end
    q = v{1};
    if numel(r) > 1
        q = one_of(v);
    end
end

function [got, skipped] = measured(v)
    got = {};
    skipped = isempty(v);
    for i = 1:numel(v)
        skipped = skipped || v{i}.Skipped;
        if ~isempty(v{i}.Rows)
            got{end+1} = v{i};  %#ok<AGROW>
        end
    end
end

function q = all_of(v)
    [got, skipped] = measured(v);
    q = struct('Rows',zeros(0,1), 'Mask',[], 'Level',[], 'Skipped',skipped);
    for i = 1:numel(got)
        [q.Rows, q.Mask] = add(q.Rows, q.Mask, got{i}.Rows, got{i}.Mask);
        if i == 1
            q.Level = got{i}.Level;
        else
            q.Level = min(q.Level, got{i}.Level);
        end
    end
end

function q = one_of(v)
    [got, skipped] = measured(v);
    q = struct('Rows',zeros(0,1), 'Mask',[], 'Level',[], 'Skipped',skipped);
    if isempty(got)
        return;
    end
    L = cellfun(@(x) x.Level, got, 'UniformOutput', false);
    [q.Level, best] = max(vertcat(L{:}), [], 1);
    for i = 1:numel(got)
        K = bsxfun(@and, got{i}.Mask, best == i);
        k = any(K, 2);
        [q.Rows, q.Mask] = add(q.Rows, q.Mask, got{i}.Rows(k), K(k,:));
    end
end

function [R, K] = add(R, K, r, k)
    % A row that is there already is not added again.
    if isempty(R)
        R = r;
        K = k;
        return;
    end
    [tf, at] = ismember(r, R);
    for i = find(tf(:)')
        K(at(i),:) = K(at(i),:) | k(i,:);
    end
    R = [R; r(~tf)];
    K = [K; k(~tf,:)];
end

function [q, at] = expr(M, t, at)
    % Items joined by commas or by |, from position at on.
    v = {};
    s = ',';
    while true
        if t(at) == '('
            [x, at] = expr(M, t, at+1);
            at = at+1;
        else
            j = at;
            while j <= numel(t) && ~any(t(j) == ',|()')
                j = j+1;
            end
            g = po_parselink(t(at:j-1));
            if isempty(g)
                g = {''};
            end
            x = gene(M, g{1});
            at = j;
        end
        v{end+1} = x;  %#ok<AGROW>
        if at > numel(t) || ~any(t(at) == ',|')
            break;
        end
        s = t(at);
        at = at+1;
    end
    if numel(v) == 1
        q = v{1};
    elseif s == '|'
        q = one_of(v);
    else
        q = all_of(v);
    end
end
