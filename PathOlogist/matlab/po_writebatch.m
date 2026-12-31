function po_writebatch(path, what, B, A)
%PO_WRITEBATCH  Tables of the batch correction: 'genes' (effect in every
%   gene) or 'summary' (samples per batch and condition; and the variance explained, in
%   batch_effect_variance.txt).  A: gene columns, see PO_DESCRIBE.
    f = fopen(path, 'w', 'n', 'UTF-8');
    if strcmp(what, 'genes')
        A(cellfun('isempty', A)) = {'NA'};
        fprintf(f, '%s', strjoin(po_genehead(), sprintf('\t')));
        fprintf(f, '\tEffect_log2_%s', B.Levels{:});
        t = '\tUnshrunken_log2_%s';
        if strcmp(B.Method,'combat_seq')
            t = '\tDispersion_%s';
        elseif strcmp(B.Method,'combat')
            t = '\tSpread_ratio_%s';
        end
        fprintf(f, t, B.Levels{:});
        fprintf(f, '\tCorrected\n');
        m = numel(B.Levels);
        for i = 1:size(A,1)
            if B.Keep(i)
                t = [sprintf('\t%.6g', B.Factor(i,:), B.Second(i,:)) sprintf('\tyes')];
            else
                t = [repmat(sprintf('\tNA'),1,2*m) sprintf('\tno')];
            end
            fprintf(f, '%s\t%s\t%s\t%s\t%s%s\n', A{i,:}, t);
        end
    else
        [b, c, T] = po_batchtable(B.Batch, B.Condition);
        fprintf(f, 'Batch');
        fprintf(f, '\t%s', c{:});
        fprintf(f, '\n');
        for i = 1:numel(b)
            fprintf(f, '%s', b{i});
            fprintf(f, '\t%d', T(i,:));
            fprintf(f, '\n');
        end
        fclose(f);
        [d, b] = fileparts(path);
        n = 'batch_effect_variance.txt';
        if ~strcmp(b, 'batch_effect_samples')   % a file name of the user
            n = [b '_variance.txt'];
        end
        f = fopen(fullfile(d, n), 'w', 'n', 'UTF-8');
        fprintf(f, 'Explained_by\tPercent_before\tPercent_after\tPercent_by_chance\n');
        for i = 1:numel(B.Names)
            fprintf(f, '%s\t%.4g\t%.4g\t%.4g\n', B.Names{i}, 100*B.Share(i,:));
        end
    end
    fclose(f);
end
