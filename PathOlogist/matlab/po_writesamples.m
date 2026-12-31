function po_writesamples(file, ids, Q, M)
%PO_WRITESAMPLES  Sample, Label, Condition, Value, Survival, Censor and the metadata M
%   (Names, Values) that are not already among them.
    fid = fopen(file, 'w', 'n', 'UTF-8');
    f = {'Label','Class','Value','Survival','Censor'};
    fprintf(fid, 'Sample');
    fprintf(fid, '\t%s', 'Label','Condition','Value','Survival','Censor');
    n = M.Names;
    k = ismember(n, {'Label','Condition','Value','Survival','Censor'});
    n(k) = cellfun(@(x) [x ' (metadata)'], n(k), 'UniformOutput', false);
    if ~isempty(n)
        fprintf(fid, '\t%s', n{:});
    end
    fprintf(fid, '\n');
    for i = 1:numel(ids)
        fprintf(fid, '%s', ids{i});
        for t = f
            v = Q.(t{1});
            if isempty(v)
                fprintf(fid,'\t');
            elseif iscell(v)
                fprintf(fid,'\t%s',v{i});
            elseif isnan(v(i))
                fprintf(fid,'\tnan');
            else
                fprintf(fid,'\t%g',v(i));
            end
        end
        for j = 1:numel(M.Names)
            fprintf(fid, '\t%s', M.Values{j}{i});
        end
        fprintf(fid, '\n');
    end
    fclose(fid);
end
