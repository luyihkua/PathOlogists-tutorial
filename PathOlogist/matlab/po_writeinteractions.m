function po_writeinteractions(file, Labels, X, cols)
%PO_WRITEINTERACTIONS  Interaction-level scores with their molecules.
    fid = fopen(file, 'w', 'n', 'UTF-8');
    if fid < 0
        error('Cannot write file: %s', file);
    end
    fprintf(fid, 'Pathway\tInteraction_ID\tInput\tAgent\tInhibitor\tOutput');
    fprintf(fid, '\t%s', cols{:});
    fprintf(fid, '\n');
    f = [repmat('\t%.6g', 1, size(X,2)) '\n'];
    for k = 1:size(X,1)
        fprintf(fid, '%s\t%s\t%s\t%s\t%s\t%s', Labels{k,:});
        fprintf(fid, f, X(k,:));
    end
    fclose(fid);
end
