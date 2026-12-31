function po_statecounts(file, R)
%PO_STATECOUNTS  The 2 x 2 table behind the state of every pathway: the cut-off, and in each
%   condition the samples at or above it (active or consistent) and below it (PO_STATES).
    g = po_groupwords(R.GroupNames);
    H = {'Metric','Pathway_name','Cutoff',['Samples_at_or_above_' g{1}],['Samples_below_' g{1}], ...
        ['Samples_at_or_above_' g{2}],['Samples_below_' g{2}]};
    s = R.States;
    n = [sum(R.Group == 1) sum(R.Group == 2)];
    m = numel(R.Names);
    T = repmat({NaN}, m, 7);
    w = {'consistency','activity'};
    for k = 1:m
        i = R.Order(k);
        T(k,1:2) = {w{1+strncmp(R.Names{k},'act:',4)}, R.Names{k}(5:end)};
        if s.Ok(i)
            T(k,3:7) = {s.Cutoff(i), s.On1(i), n(1)-s.On1(i), s.On2(i), n(2)-s.On2(i)};
        end
    end
    po_writetable(file, H, T);
end
