function po_writematrix(file, X, rows, cols, corner, fmt)
%PO_WRITEMATRIX  Tab-delimited matrix with labels (replaces the cd/fopen/fprintf blocks).
    if nargin < 5
        corner = '-';
    end
    if nargin < 6
        fmt = '%1.6f';
    end
    fid = fopen(file, 'w', 'n', 'UTF-8');
    if fid < 0
        error('Cannot write file: %s', file);
    end
    fprintf(fid, '%s', corner);
    fprintf(fid, '\t%s', cols{:});
    fprintf(fid, '\n');
    f = [repmat(['\t' fmt], 1, size(X,2)) '\n'];
    for r = 1:size(X,1)
        fprintf(fid, '%s', rows{r});
        s = sprintf(f, X(r,:));
        if any(X(r,:) == 0)
            s = regexprep(s, '\t-?0\.0+(?=[\t\n])', '\t0');
        end
        fprintf(fid, '%s', s);
    end
    fclose(fid);
end
