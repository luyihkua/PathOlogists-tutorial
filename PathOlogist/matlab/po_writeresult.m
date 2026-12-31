function po_writeresult(file, R, samples, info)
%PO_WRITERESULT  Ranked pathways (write_data) plus <name>_samples.txt.
%   info: cell {column name, values} describing the samples used.
%   The columns: PO_RESULTTABLE.  The picture of the first row is <name>_first.png.
    [H, T] = po_resulttable(R);
    po_writetable(file, H, T);
    [d, b] = fileparts(file);
    fid = fopen(fullfile(d, [b '_samples.txt']), 'w', 'n', 'UTF-8');
    fprintf(fid, 'Sample');
    if ~isempty(info)
        fprintf(fid, '\t%s', info{:,1});
    end
    fprintf(fid, '\n');
    for i = 1:numel(samples)
        fprintf(fid, '%s', samples{i});
        for c = 1:size(info,1)
            v = info{c,2};
            if iscell(v)
                fprintf(fid, '\t%s', v{i});
            else
                fprintf(fid, '\t%g', v(i));
            end
        end
        fprintf(fid, '\n');
    end
    fclose(fid);
    if isempty(R.Names)
        return;
    end
    po_viewresult(R, 1, R.Names{1}, fullfile(d, [b '_first.png']));
end
