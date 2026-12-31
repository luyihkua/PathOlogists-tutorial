function R = po_metrics(PwData, M, sel, w)
%PO_METRICS  Pathway activity and consistency (calculateButton in calcpw_gui.m).
%   sel: positions in PwData.Names.  R has Names, Activity, Consistency,
%   Labels (6 text columns per interaction), IntActivity, IntConsistency, and Coverage:
%   interactions, with an activity, with a consistency, scored with a gene skipped.
    if nargin < 4
        w = [];
    end
    n = size(M.UDP,2);
    m = numel(sel);
    R.Names = PwData.Names(sel);
    R.Activity = NaN(m,n);
    R.Consistency = NaN(m,n);
    R.Coverage = zeros(m,4);
    L = cell(m,1);
    IA = L;
    IC = L;
    [s, o] = sort(PwData.PwNum);
    roles = {'input','agent','inhibitor','output'};
    [u, b] = unique(s, 'first');
    e = [b(2:end)-1; numel(s)];
    [tf, at] = ismember(PwData.Nums(sel), u);
    for k = 1:m
        if ~tf(k)
            continue;
        end
        A = PwData.DB(sort(o(b(at(k)):e(at(k)))),:);
        S = po_pwcalc(A, M);
        R.Coverage(k,:) = [numel(S.ID) sum(S.Scorable) sum(S.Scorable & S.HasOutput) ...
            sum(S.Scorable & S.Skipped)];
        g = S.Scorable;
        if any(g)
            R.Activity(k,:) = mean(S.Activity(g,:), 1);
        end
        g = g & S.HasOutput;
        if any(g)
            R.Consistency(k,:) = mean(S.Consistency(g,:), 1);
        end
        T = repmat({''}, numel(S.ID), 6);
        T(:,1) = A(1,1);
        T(:,2) = S.ID;
        for c = 1:4
            r = find(strcmp(A(:,10), roles{c}) & ~cellfun('isempty', A(:,6)));
            for q = r'
                i = S.Map(q);
                if isempty(T{i,c+2})
                    T{i,c+2} = A{q,6};
                else
                    T{i,c+2} = [T{i,c+2} ',' A{q,6}];
                end
            end
        end
        L{k} = T;
        IA{k} = S.Activity;
        IC{k} = S.Consistency;
        if (mod(k,10) == 0 || k == m) && ~po_progress(w, k/m)
            R = [];
            return;
        end
    end
    R.Labels = vertcat(L{:});
    R.IntActivity = vertcat(IA{:});
    R.IntConsistency = vertcat(IC{:});
end
