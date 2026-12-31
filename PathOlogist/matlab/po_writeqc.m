function po_writeqc(file, Q)
%PO_WRITEQC  Sample QC: measures per sample, plus <name>_components.txt (variance)
%   and <name>_metadata.txt (what the metadata explain).
    k = min(5, size(Q.Scores,2));
    fid = fopen(file, 'w', 'n', 'UTF-8');
    fprintf(fid, 'Sample');
    fprintf(fid, '\t%s', Q.TableCols{:});
    fprintf(fid, '\tPC%d', 1:k);
    fprintf(fid, '\tCheck\n');
    for i = 1:numel(Q.Cols)
        f = Q.Flags{i};
        if isempty(f)
            f = 'ok';
        end
        fprintf(fid, '%s', Q.Cols{i});
        fprintf(fid, '\t%.6g', Q.Table(i,:), Q.Scores(i,1:k));
        fprintf(fid, '\t%s\n', f);
    end
    fclose(fid);
    [d, b] = fileparts(file);
    fid = fopen(fullfile(d, [b '_components.txt']), 'w', 'n', 'UTF-8');
    fprintf(fid, 'Component\tVariance_percent\n');
    fprintf(fid, 'PC%d\t%.6g\n', [1:numel(Q.Share); 100*Q.Share(:)']);
    fclose(fid);
    if isempty(Q.Links)
        return;
    end
    fid = fopen(fullfile(d, [b '_metadata.txt']), 'w', 'n', 'UTF-8');
    fprintf(fid, 'Metadata\tComponent\tType\tR_squared\tP_value\n');
    L = Q.Links';
    fprintf(fid, '%s\tPC%d\t%s\t%.6g\t%.4e\n', L{:});
    fclose(fid);
end
