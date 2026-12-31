function L = po_genelabel(rows, symbols)
%PO_GENELABEL  'SYMBOL (row name)' for lists.
    L = rows(:);
    if isempty(symbols)
        return;
    end
    k = ~cellfun('isempty', symbols(:)) & ~strcmp(symbols(:), rows(:));
    L(k) = cellfun(@(a,b) [a ' (' b ')'], symbols(k), rows(k), 'UniformOutput', false);
end
