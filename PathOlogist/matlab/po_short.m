function c = po_short(c, n)
%PO_SHORT  Names shortened to n characters; the source in parentheses at the end is kept.
    for i = reshape(find(cellfun(@numel, c) > n), 1, [])
        s = c{i};
        k = find(s == '(', 1, 'last');
        t = '';
        if ~isempty(k) && k > 1 && s(end) == ')' && numel(s)-k+1 < 20
            t = s(k:end);
        end
        c{i} = [s(1:max(1,n-numel(t)-3)) '...' t];
    end
end
