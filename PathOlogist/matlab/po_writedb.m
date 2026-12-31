function po_writedb(file, P)
%PO_WRITEDB  The pathway annotation in use: a table with 12 columns.
    fid = fopen(file, 'w', 'n', 'UTF-8');
    if fid < 0
        error('Cannot write file: %s', file);
    end
    fprintf(fid, 'Pathway\tPathway_number\tMolecule_type\tMolecule\tMolecule_number\tGene_IDs\tState\tModification\tLocation\tRole\tInteraction_ID\tInteraction_type\n');
    R = P.DB;
    R(:,2) = arrayfun(@(x) sprintf('%d',x), P.PwNum, 'UniformOutput', false);
    R(:,5) = arrayfun(@(x) sprintf('%d',x), P.MolNum, 'UniformOutput', false);
    R = R';
    fprintf(fid, '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n', R{:});
    fclose(fid);
end
