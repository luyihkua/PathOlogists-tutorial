function po_writefilter(file, S)
%PO_WRITEFILTER  One line per gene of the count matrix: mean normalized count and samples with
%   no or low expression in every condition, and whether the gene stays in the gene analysis.
%   The last column names the conditions in which no sample is low.
    Y = S.Y;
    if ~isempty(S.Batch)
        Y = S.Batch.Counts;
    end
    N = po_tmmcounts(Y, S.Norm.Library.*S.Norm.Factors);
    [keep, off] = po_genefilter(N, S.Genes.Size, S.Genes.Low);
    c = S.Smp.Class(:);
    if numel(c) ~= numel(S.Cols)
        c = repmat({'all_samples'}, numel(S.Cols), 1);
    end
    u = unique(c);
    m = numel(u);
    M = zeros(size(N,1), m);
    K = M;
    for i = 1:m
        g = strcmp(c, u{i});
        M(:,i) = mean(N(:,g),2);
        K(:,i) = sum(off(:,g),2);
    end
    r = {'left out','kept'};
    f = fopen(file, 'w', 'n', 'UTF-8');
    h = po_genehead();
    fprintf(f, '%s\t', h{:});
    A = S.Annot;
    A(cellfun('isempty', A)) = {'NA'};
    fprintf(f, 'Mean_normalized_count_%s\t', u{:});
    fprintf(f, 'No_or_low_samples_%s\t', u{:});
    fprintf(f, 'No_or_low_samples\tResult\tExpressed_in_all_samples_of\n');
    for i = 1:numel(S.Rows)
        t = strjoin(reshape(u(K(i,:) == 0),1,[]), ', ');
        if isempty(t)
            t = '-';
        end
        fprintf(f, '%s\t', A{i,:});
        fprintf(f, '%.6g\t', M(i,:));
        fprintf(f, '%d\t', K(i,:));
        fprintf(f, '%d\t%s\t%s\n', sum(K(i,:)), r{1+keep(i)}, t);
    end
    fclose(f);
end
