function po_writedeg(file, D)
%PO_WRITEDEG  Differential expression test, best gene first, plus <name>_samples.txt with the groups.
    [H, T] = po_degtable(D);
    po_writetable(file, H, T);
    [d, b] = fileparts(file);
    fid = fopen(fullfile(d, [b '_samples.txt']), 'w', 'n', 'UTF-8');
    fprintf(fid, 'Sample\tGroup\tRole\n');
    r = {'compared','reference'};
    for i = 1:numel(D.Samples)
        fprintf(fid, '%s\t%s\t%s\n', D.Samples{i}, D.Names2{D.Group(i)}, r{D.Group(i)});
    end
    fclose(fid);
end
