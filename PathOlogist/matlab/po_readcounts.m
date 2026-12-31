function [Y, rows, cols, symbols, note] = po_readcounts(file)
%PO_READCOUNTS  Raw count matrix: gene IDs in column 1, one column per sample.
%   Annotation columns of featureCounts, nf-core and similar tables are left out
%   (gene_name is kept as SYMBOLS).  Values that cannot be raw counts are refused.
    C = po_readcells(file, [], true);
    C = C(cellfun(@(s) isempty(s) || s(1) ~= '#', C(:,1)),:);
    C = regexprep(C, '^"|"$', '');
    if size(C,1) < 2
        error('The file has no data rows.');
    end
    while size(C,2) > 2 && all(cellfun('isempty', C(:,end))) && ~isempty(C{1,1})
        C(:,end) = [];
    end
    head = C(1,:);
    C = C(2:end,:);
    if isempty(head{end}) && ~isempty(head{1})
        head = [{''} head(1:end-1)];
    end
    known = {'chr','start','end','strand','length','effective_length','geneid','gene_id', ...
        'gene_name','gene_symbol','symbol','hugo','hgnc_symbol','description','biotype', ...
        'gene_biotype','gene_type','entrez','entrezid','entrezgene','entrezgene_id', ...
        'chromosome','width'};
    h = lower(strtrim(head));
    drop = ismember(h, known);
    drop(1) = true;
    m = min(200,size(C,1));
    symbols = {};
    note = {};
    for j = find(~drop)
        drop(j) = mean(isnan(str2double(C(1:m,j)))) > .5;
    end
    j = find(ismember(h(2:end), {'gene_name','gene_symbol','symbol','hugo','hgnc_symbol'}), 1)+1;
    if ~isempty(j)
        symbols = C(:,j);
        symbols(strcmp(symbols,'NA')) = {''};
    end
    if all(drop)
        error('No numeric data found. Is the file tab-delimited?');
    end
    rows = strtrim(C(:,1));
    cols = strtrim(head(~drop));
    D = C(:,~drop);
    s = sprintf('%s ', D{:});
    Y = sscanf(s, '%f');
    if numel(Y) ~= numel(D)
        Y = str2double(D(:));
    end
    Y = reshape(Y, size(D));
    lib = sum(Y,1);
    if any(drop(2:end))
        note{end+1} = ['Left out: ' strjoin(head([false drop(2:end)]), ', ')];
    end
    if numel(unique(rows)) < numel(rows)
        error('Row names occur more than once. Use unique gene IDs, or add the counts of repeated genes first.');
    end
    if numel(unique(cols)) < numel(cols) || any(cellfun('isempty',cols))
        error('Sample names must be unique and not empty.');
    end
    if any(isnan(Y(:)))
        error('%d cells are empty or not numeric. Raw counts need a number in every cell (0 if no read was found).', ...
            sum(isnan(Y(:))));
    end
    if any(Y(:) < 0 | isinf(Y(:)))
        error('Negative or infinite values found: these are not raw counts.');
    end
    if any(lib == 0)
        error('No reads at all in: %s', strjoin(cols(lib == 0), ', '));
    end
    frac = mean(Y(:) ~= floor(Y(:)));
    if max(Y(:)) < 50 || (frac > 0 && max(lib)-min(lib) < 1e-3*mean(lib))
        error('These values look normalized already. Raw counts are needed.');
    end
    if frac > 0
        note{end+1} = sprintf('%.1f%% of the values are not whole numbers; accepted as estimated counts.', ...
            100*frac);
    end
    if numel(cols) < 10
        note{end+1} = sprintf('Only %d samples: two states can rarely be separated.', numel(cols));
    end
end
