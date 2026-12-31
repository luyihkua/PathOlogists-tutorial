function [R, x, H] = po_explain(action, varargin)
%PO_EXPLAIN  The calculation of activity and consistency, step by step and side by side.
%   [R, d, H] = po_explain('pathway', Db, M, k, j, names)
%       every interaction of pathway k (position in Db.Names) in sample j of the model M
%       (PO_MODEL): which genes were used with which up/down probability, the activity, and
%       next to it the consistency.  names: gene names of the rows of the data.  The last row
%       holds the pathway scores.  d: largest difference between these steps and PO_PWCALC.
%   [R, bad, H] = po_explain('examples')
%       the cases of the table scoring_examples (single protein, complex, family, activation,
%       inhibition, missing genes ...) with results worked out by hand, compared with the
%       results of the program.  bad: number of cases that are not equal.
%   po_explain('write', file, H, R)   writes such a table.
%   R: cell with text and numbers; H: column names.  The steps are calculated here once more
%   from the single genes, apart from PO_PWCALC, so that both can be compared.
    switch action
        case 'pathway'
            H = {'Interaction_ID','Activity_calculation','Activity','Consistency_calculation', ...
                'Consistency','Input','Agent','Inhibitor','Output'};
            [R, x] = pathway(varargin{:});
        case 'examples'
            H = {'Case','Activity_calculation','Activity_by_hand','Activity_program', ...
                'Consistency_calculation','Consistency_by_hand','Consistency_program','Result', ...
                'Input','Agent','Inhibitor','Output','Probability'};
            [R, x] = examples();
        case 'write'
            write_(varargin{:});
    end
end

function [R, worst] = pathway(Db, M, k, j, names)
    A = Db.DB(Db.PwNum == Db.Nums(k),:);
    S = po_pwcalc(A, M);
    m = numel(S.ID);
    R = repmat({''}, m+1, 9);
    worst = 0;
    v = [S.Activity(:,j) S.Consistency(:,j)];
    for i = 1:m
        [a, c, t] = steps(A(S.Map == i,:), M, j, names);
        for q = [v(i,:); a c]
            if isnan(q(1)) ~= isnan(q(2))
                worst = Inf;
            elseif ~isnan(q(1))
                worst = max(worst, abs(q(1)-q(2)));
            end
        end
        R(i,:) = [S.ID(i) t(5) {v(i,1)} t(6) {v(i,2)} t(1:4)];
    end
    a = v(~isnan(v(:,1)),1);
    c = v(~isnan(v(:,2)),2);
    R(m+1,1:5) = {'PATHWAY', sprintf('mean of %d interactions', numel(a)), mean_(a), ...
        sprintf('mean of %d interactions', numel(c)), mean_(c)};
end

function m = mean_(v)
    m = NaN;
    if ~isempty(v)
        m = mean(v);
    end
end

function [a, c, t] = steps(A, M, j, names)
    % One interaction in sample j.  t: input, agent, inhibitor, output, and the two formulas.
    roles = {'input','agent','inhibitor','output'};
    T = {{},{},{},{}};
    need = [];
    stop = {};
    outs = [];
    seen = {};
    missing = false;
    genes = false;
    for i = 1:size(A,1)
        role = strrep(A{i,10}, 'regulator', 'agent');
        k = find(strcmp(roles, role));
        if isempty(k)
            continue;
        end
        free = any(strcmp(A{i,3}, {'compound','dna'}));
        r = [];
        if ~free
            q = po_molecule(M, A{i,6});
            if ~isempty(q.Rows)
                r = q.Rows(q.Mask(:,j))';
            end
        end
        if free && k == 3
            s = [A{i,4} ' not used'];
        elseif free
            s = [A{i,4} ' 1'];
        elseif isempty(r)
            s = [A{i,4} ' skipped (no data)'];
        else
            s = strjoin(arrayfun(@(x) [names{x} ' ' n_(M.UDP(x,j))], r, 'UniformOutput', false), ...
                ' x ');
            if q.Skipped
                s = [s ' (genes without data skipped)'];  %#ok<AGROW>
            end
        end
        T{k}{end+1} = s;
        if k == 4
            if free
                outs(end+1) = 1;  %#ok<AGROW>
            elseif ~isempty(r)
                outs(end+1) = product(M, r, j);  %#ok<AGROW>
            end
            continue;
        end
        s = sprintf('%d:%s', k == 3, A{i,5});
        if free || any(strcmp(seen, s))
            continue;
        end
        seen{end+1} = s;  %#ok<AGROW>
        genes = genes || ~isempty(r);
        missing = missing || isempty(r);
        if k == 3 && ~isempty(r)
            stop{end+1} = r;  %#ok<AGROW>
        elseif k < 3
            for x = r
                if ~any(need == x)
                    need(end+1) = x;  %#ok<AGROW>
                end
            end
        end
    end
    t = [cellfun(@(x) strjoin(x,'; '), T, 'UniformOutput', false) {'NA','NA'}];
    a = NaN;
    c = NaN;
    if missing && ~genes
        return;
    end
    a = 1;
    s = {};
    for x = need
        a = a*M.UDP(x,j);
        s{end+1} = n_(M.UDP(x,j));  %#ok<AGROW>
    end
    for i = 1:numel(stop)
        a = a*(1-product(M, stop{i}, j));
        q = arrayfun(@(x) n_(M.UDP(x,j)), stop{i}, 'UniformOutput', false);
        s{end+1} = ['(1 - ' strjoin(q,' x ') ')'];  %#ok<AGROW>
    end
    t{5} = strjoin(s, ' x ');
    if isempty(s)
        t{5} = '1';
    end
    if ~isempty(outs)
        c = sum(a*outs+(1-a)*(1-outs))/numel(outs);
        q = arrayfun(@(v) sprintf('%s x %s + %s x %s', n_(a), n_(v), n_(1-a), n_(1-v)), outs, ...
            'UniformOutput', false);
        t{6} = q{1};
        if numel(q) > 1
            t{6} = ['mean of: ' strjoin(q,'; ')];
        end
    end
end

function v = product(M, r, j)
    v = 1;
    for x = r
        v = v*M.UDP(x,j);
    end
end

function s = n_(v)
    s = sprintf('%.4g', v);
    if isnan(v)
        s = 'NA';
    end
end

function [R, bad] = examples()
    C = po_pathdb('table', 'scoring_examples', 12);
    C = C(2:end,:);
    R = repmat({''}, size(C,1), 13);
    bad = 0;
    for i = 1:size(C,1)
        c = C(i,:);
        t = strrep(strjoin(c(3:6), ' '), 'compound:ATP', '');
        g = regexp(t, '[A-Z]+\d?', 'match');
        [q, k] = unique(g, 'first');  %#ok<ASGLU>
        g = g(sort(k));
        roles = {'input','agent','inhibitor','output'};
        A = repmat({''}, 0, 12);
        for k = 1:4
            if isempty(c{2+k})
                continue;
            end
            for m = regexp(c{2+k}, ' \+ ', 'split')
                n = m{1};
                type = 'protein';
                link = '';
                if strncmp(n, 'compound:', 9)
                    type = 'compound';
                    n = n(10:end);
                else
                    [a, b] = regexp(n, '[A-Z]+\d?', 'match', 'split');
                    link = b{1};
                    for x = 1:numel(a)
                        link = sprintf('%sLL:%d%s', link, find(strcmp(g,a{x})), b{x+1});
                    end
                end
                A(end+1,:) = {'Example','1',type,n,[type link],link,'','','',roles{k},'1',''};  %#ok<AGROW>
            end
        end
        [have, p] = values_(c{7});
        [w, x] = values_(c{8});
        [q, k] = ismember(have, g);  %#ok<ASGLU>
        [q, o] = sort(k);  %#ok<ASGLU>
        have = have(o)';
        p = p(o)';
        if ~isempty(x)
            [q, k] = ismember(have, w);  %#ok<ASGLU>
            x = x(k)';
        end
        L = cellfun(@(h) sprintf('%d', find(strcmp(g,h))), have, 'UniformOutput', false);
        M = po_model(p, have, [have L], x);
        S = po_pwcalc(A, M);
        [a, b] = steps(A, M, 1, have);
        hand = cellfun(@str2double, c(9:10));
        v = [S.Activity(1) S.Consistency(1)];
        same = isequal(isnan(hand), isnan(v), isnan([a b]));
        k = ~isnan(hand);
        same = same && all(abs(hand(k)-v(k)) < 1e-12);
        q = [a b];
        same = same && all(abs(hand(k)-q(k)) < 1e-12);
        bad = bad+~same;
        t = {'DIFFERENT','equal'};
        R(i,:) = [c([2 11]) {hand(1), v(1)} c(12) {hand(2), v(2)} t(1+same) c(3:7)];
    end
end

function [n, v] = values_(t)
    % 'A=0.9; B=0.8'
    q = regexp(t, '(\w+)=([\d.]+)', 'tokens');
    n = cellfun(@(x) x{1}, q, 'UniformOutput', false);
    v = cellfun(@(x) str2double(x{2}), q);
end

function write_(file, H, R)
    f = fopen(file, 'w', 'n', 'UTF-8');
    if f < 0
        error('Cannot write file: %s', file);
    end
    fprintf(f, '%s\n', strjoin(H, sprintf('\t')));
    k = cellfun(@isnumeric, R);
    R(k) = cellfun(@(v) sprintf('%.6g',v), R(k), 'UniformOutput', false);
    R(strcmp(R,'NaN')) = {'NA'};
    R = R';
    fprintf(f, [strjoin(repmat({'%s'},1,size(R,1)), '\t') '\n'], R{:});
    fclose(f);
end
