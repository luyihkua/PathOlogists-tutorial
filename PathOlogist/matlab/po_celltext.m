function T = po_celltext(H, T, form, form_p)
%PO_CELLTEXT  All cells of a result table as text.  form: format of the numbers;  form_p: of
%   the p values (columns whose name starts with p_ or State_p_).  Missing: NA.
    if isempty(T)
        return;
    end
    for j = 1:size(T,2)
        c = T(:,j);
        k = cellfun(@ischar, c);
        if all(k)
            c(cellfun('isempty', c)) = {'NA'};
            T(:,j) = c;
            continue;
        end
        f = form;
        if ~isempty(regexp(H{j}, '^(State_)?p_', 'once'))
            f = form_p;
        end
        s = regexp(sprintf([f '\n'], c{~k}), '\n', 'split');
        c(~k) = regexprep(reshape(s(1:end-1),[],1), '^-?NaN$', 'NA');
        T(:,j) = c;
    end
end
