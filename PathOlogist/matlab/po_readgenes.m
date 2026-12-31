function [ids, entrez, symbols, kind, more] = po_readgenes(file)
%PO_READGENES  Gene annotation file: gene ID -> Entrez ID and/or symbol.
%   GTF/GFF (chromosome, gene_id, gene_name, description), a table with a header (gene ID
%   first; columns such as symbol, gene_name, entrez, entrezgene_id, chr, ensgene, description),
%   or two columns: row name and Entrez gene ID.  .gz is accepted.  The first line of every
%   gene counts.  more: cell {chromosome, Ensembl ID, description}, '' if not in the file.
    t = po_readtext(file);
    L = regexp(t, '\n', 'split')';
    L = L(~cellfun('isempty', strtrim(L)));
    L = L(cellfun(@(s) s(1) ~= '#', L));
    if ~isempty(regexpi(file, '\.(gtf|gff|gff3)(\.gz)?$', 'once'))
        kind = 'GTF/GFF';
        g = regexp(L, 'gene_id[ =]"?([^";]+)', 'tokens', 'once');
        k = ~cellfun('isempty', g) & cellfun(@(s) sum(s == sprintf('\t')) >= 8, L);
        L = L(k);
        g = g(k);
        if isempty(g)
            error('No gene_id was found in this GTF/GFF file.');
        end
        ids = strip(strtrim(cellfun(@(q) q{1}, g, 'UniformOutput', false)));
        [ids, i] = first(ids);
        L = L(i);
        entrez = field(L, 'GeneID:(\d+)');
        symbols = strtrim(field(L, '(?:gene_name|gene|Name)[ =]"?([^";]+)'));
        more = [chromosome(field(L, '^([^\t]*)')) repmat({''},numel(L),1) ...
            strtrim(regexprep(field(L, '(?:description|product)[ =]"?([^";]+)'), '\s+', ' '))];
        return
    end
    sep = ',';
    if ~isempty(L) && any(L{1} == sprintf('\t'))
        sep = sprintf('\t');
    end
    T = cellfun(@(s) regexprep(strtrim(regexp(s, sep, 'split')), '^"|"$', ''), L, ...
        'UniformOutput', false);
    none = 'No gene annotation found. Use a GTF file, a table with the columns gene ID, symbol and/or entrez, or two columns: row name and Entrez gene ID.';
    if isempty(T)
        error(none);
    end
    h = lower(T{1});
    s = find(ismember(h(2:end), {'gene_name','gene_symbol','symbol','hugo','hgnc_symbol','name', ...
        'genename'}), 1)+1;
    z = find(ismember(h(2:end), {'entrez','entrezid','entrez_id','entrezgene','entrezgene_id', ...
        'ncbi_gene_id','geneid','gene_id_entrez'}), 1)+1;
    w = {{'chr','chrom','chromosome','chromosome_name','seqname'}, ...
        {'ensgene','ensembl','ensembl_id','ensembl_gene_id','gene_id'}, {'description', ...
        'gene_description','gene_title','genename_full','full_name'}};
    kind = 'table with a header';
    if isempty(s) && isempty(z)
        z = 2;
        kind = 'two columns';
        w = {{},{},{}};
    else
        T = T(2:end);
    end
    ids = cellfun(@(r) r{1}, T, 'UniformOutput', false);
    entrez = cells(T, z);
    symbols = cells(T, s);
    more = repmat({''}, numel(T), 3);
    for j = 1:3
        more(:,j) = cells(T, find(ismember(h(2:end), w{j}), 1)+1);
    end
    more(:,1) = chromosome(more(:,1));
    more(:,2) = strip(more(:,2));
    k = ~cellfun('isempty', ids) & (~cellfun('isempty', entrez) | ~cellfun('isempty', ...
        symbols)) & (cellfun('isempty', entrez) | ~cellfun('isempty', ...
        regexp(entrez, '^\d+(\.0)?$', 'once')));
    if ~any(k)
        error(none);
    end
    [ids, i] = first(strip(ids(k)));
    entrez = regexprep(entrez(k), '\..*$', '');
    entrez = entrez(i);
    symbols = symbols(k);
    symbols = symbols(i);
    more = more(k,:);
    more = more(i,:);
end

function c = chromosome(c)
    % 'chr1' and '1' are the same; 'M' is 'MT'.
    c = regexprep(strtrim(c(:)), '^chr(?=[0-9XYM])', '', 'ignorecase');
    c(strcmp(c,'M')) = {'MT'};
end

function g = strip(g)
    g = regexprep(g, '(?<=\d)\.\d+$', '');   % version number of the gene ID
end

function [u, i] = first(x)
    [u, i] = unique(x(:), 'first');
    i = sort(i);
    u = x(i);
    u = u(:);
end

function v = field(L, p)
    v = regexp(L, p, 'tokens', 'once');
    k = cellfun('isempty', v);
    v(k) = {{''}};
    v = cellfun(@(q) q{1}, v, 'UniformOutput', false);
end

function c = cells(T, k)
    c = repmat({''}, numel(T), 1);
    if isempty(k)
        return;
    end
    for i = 1:numel(T)
        if numel(T{i}) >= k && ~any(strcmp(T{i}{k}, {'NA','nan'}))
            c{i} = T{i}{k};
        end
    end
end
