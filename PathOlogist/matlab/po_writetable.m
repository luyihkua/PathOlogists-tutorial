function po_writetable(file, H, T)
%PO_WRITETABLE  Tab-delimited text: column names H, rows T (cell with text or numbers, one kind
%   per column).  Empty cells and missing numbers are NA.
    f = fopen(file, 'w', 'n', 'UTF-8');
    if f < 0
        error('po:input', 'Cannot write file: %s', file);
    end
    fprintf(f, '%s\n', strjoin(H, sprintf('\t')));
    T = po_celltext(H, T, '%.6g', '%.4e')';
    fprintf(f, [strjoin(repmat({'%s'},1,numel(H)), '\t') '\n'], T{:});
    fclose(f);
end
