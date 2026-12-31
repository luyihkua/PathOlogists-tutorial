function [H, T] = po_resulttable(R, metric, limit)
%PO_RESULTTABLE  Columns H and rows T (cell) of a test (PO_TESTS), best first.
%   Metric (activity or consistency), pathway, category.  Two conditions: score of each
%   condition, p value, adjusted p value, then p value, adjusted p value and result
%   (PO_STATEWORDS) of the contingency test.  Other tests: mean score, statistics.
%   metric: '' or only 'act:' or 'con:';  limit: only the first rows.
    k = (1:numel(R.Names))';
    if nargin > 1 && ~isempty(metric)
        k = find(strncmp(R.Names(:), metric, 4));
    end
    if nargin > 2
        k = k(1:min(end,limit));
    end
    n = cellfun(@(s) s(5:end), reshape(R.Names(k),[],1), 'UniformOutput', false);
    i = R.Order(k);
    m = mean(R.Data(i,:), 2);
    if isempty(k)
        m = zeros(0,1);
    end
    V = zeros(numel(k),0);
    h = {};
    word = {};
    H = {'Metric','Pathway_name','Pathway_category'};
    w = {'consistency';'activity'};
    L = [reshape(w(1+strncmp(R.Names(k),'act:',4)),[],1) n reshape(R.Categories(k),[],1)];
    use = {'P_value','p_value'; 'Adj_P_BH','p_adj_BH'};
    if strcmp(R.Test,'binary')
        g = po_groupwords(R.GroupNames);
        add(['Score_' g{1}], col('Mean_group1'));
        add(['Score_' g{2}], col('Mean_group2'));
    else
        add('Score', m);
    end
    if strcmp(R.Test,'correlation')
        add('rho', col('Rho'));
    end
    if isfield(R,'States')
        use = [use; {'State_P','State_p_value'; 'State_adj_P_BH','State_p_adj_BH'}];
        word = po_statewords(R);
        word = word(k);
    end
    if strcmp(R.Test,'survival')
        use = {'P_logrank','p_logrank'; 'Adj_P_logrank_BH','p_adj_logrank_BH'; ...
            'P_Cox','p_Cox'; 'Adj_P_Cox_BH','p_adj_Cox_BH'; 'Hazard_ratio','Hazard_ratio'; ...
            'HR_CI95_low','HR_CI95_low'; 'HR_CI95_high','HR_CI95_high'; 'HR_per_SD','HR_per_SD'};
    end
    for j = 1:size(use,1)
        add(use{j,2}, col(use{j,1}));
    end
    H = [H h];
    T = [L num2cell(V)];
    if ~isempty(word)
        H{end+1} = 'Pathway_state';
        T = [T word(:)];
    end

    function add(name, v)
        h{end+1} = name;
        V(:,end+1) = v;
    end

    function v = col(name)
        c = strcmp(R.Cols, name);
        v = NaN(numel(k),1);
        if any(c)
            v = R.Values(k,c);
        end
    end
end
