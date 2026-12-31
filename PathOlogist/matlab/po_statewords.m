function w = po_statewords(R)
%PO_STATEWORDS  State of the first condition compared with the second, in ranked order.
%   R: test 'class' of the pathways (PO_TESTS).  'Active' (or 'Consistent'): significantly more
%   samples of the first condition are active than of the second; 'Inactive' (or
%   'Inconsistent'): significantly fewer.  Significant means State_p_adj_BH < 0.05, otherwise
%   'not significant'; NA: the contingency test (PO_STATES) was not possible.
    s = R.States;
    q = R.Values(:,strcmp(R.Cols,'State_adj_P_BH'));
    n = [sum(R.Group == 1) sum(R.Group == 2)];
    m = numel(R.Names);
    w = repmat({'not significant'}, m, 1);
    i = R.Order(:);
    ok = s.Ok(i);
    sig = ok & q < .05;
    more = s.On1(i)*n(2) > s.On2(i)*n(1);
    c = strncmp(R.Names(:), 'con:', 4);
    w(~ok) = {'NA'};
    w(sig & more & ~c) = {'Active'};
    w(sig & ~more & ~c) = {'Inactive'};
    w(sig & more & c) = {'Consistent'};
    w(sig & ~more & c) = {'Inconsistent'};
end
