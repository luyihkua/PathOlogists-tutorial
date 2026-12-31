function g = po_groupwords(names)
%PO_GROUPWORDS  Names of the two conditions as part of column names.
    g = regexprep(regexprep(names, '\W+', '_'), '^_+|_+$', '');
    if strcmp(g{1}, g{2})
        g = {[g{1} '_1'], [g{2} '_2']};
    end
end
