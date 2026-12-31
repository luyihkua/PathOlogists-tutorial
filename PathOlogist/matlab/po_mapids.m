function [links, symbols, entrez, kind, species] = po_mapids(kind, rows, weight, symbols, species)
%PO_MAPIDS  Link row names to NCBI Entrez Gene IDs.
%   kind: 'auto', 'ensembl', 'symbol', 'entrez' or a gene annotation file (GTF, a
%   table with a header, or two columns; see PO_READGENES).  With such a file the row
%   names can be of any species.
%   species: 'human', 'mouse' or 'rat'; '' (default): found from the IDs.
%   LINKS {row name, Entrez ID}: if several rows are the same gene, the row with
%   the most reads is used (a copy without reads would set the gene to 0).
    if nargin < 4
        symbols = {};
    end
    if nargin < 5
        species = '';
    end
    rows = rows(:);
    m = numel(rows);
    r = strtrim(rows);
    q = r(1:min(5000,m));
    f = @(p) mean(~cellfun('isempty', regexp(q, p, 'once')));
    known = {'human','^ENSG\d{6,}'; 'mouse','^ENSMUSG\d{6,}'; 'rat','^ENSRNOG\d{6,}'};
    found = 'symbol';
    from = '';
    for i = 1:3
        if f(known{i,2}) > .5
            found = 'ensembl';
            from = known{i,1};
        end
    end
    own = ~any(strcmp(kind, {'auto','ensembl','symbol','entrez'}));
    if isempty(from)
        if ~own && f('^ENS[A-Z]{3,4}G\d{6,}') > .5
            error('These are Ensembl IDs of another species. The program knows human, mouse and rat; for other species give a two-column file (row name, human Entrez gene ID).');
        elseif f('^\d+$') > .9
            found = 'entrez';
        end
    end
    if strcmp(kind,'auto')
        kind = found;
    end
    if ~isempty(from) && ~isempty(species) && ~strcmp(from, species)
        error('These are Ensembl IDs of %s, but the species is set to %s.', from, species);
    end
    if isempty(species)
        species = from;
    end
    entrez = repmat({''}, m, 1);
    bare = regexprep(r, '\..*$', '');
    if own
        [id, ez, sy] = po_readgenes(kind);
        w = regexprep(r, '(?<=\d)\.\d+$', '');
        [tf, k] = ismember(r, id);
        [t2, k2] = ismember(w, id);
        k(~tf) = k2(~tf);
        tf = tf | t2;
        if ~any(tf)
            error('None of the row names was found in the gene annotation file. The first column (or gene_id) must hold the same IDs as the count matrix.');
        end
        symbols = repmat({''}, m, 1);
        symbols(tf) = sy(k(tf));
        entrez(tf) = ez(k(tf));
        if isempty(species) && all(cellfun('isempty', entrez))
            species = species_of(symbols, 3);
        elseif isempty(species)
            species = species_of(entrez, 2);
        end
    elseif isempty(species) && strcmp(kind,'symbol')
        species = species_of(r, 3);
    elseif isempty(species)
        species = species_of(bare, 2);
    end
    T = genes_of(species);
    S = T(~cellfun('isempty', T(:,3)),:);
    switch kind
        case 'ensembl'
            [tf, k] = first_match(regexprep(r, '[._|].*$', ''), T(:,1));
            entrez(tf) = T(k(tf),2);
        case 'symbol'
            [tf, k] = first_match(upper(r), upper(S(:,3)));
            entrez(tf) = S(k(tf),2);
        case 'entrez'
            tf = ~cellfun('isempty', regexp(bare, '^\d+$', 'once'));
            entrez(tf) = bare(tf);
        otherwise
            e = cellfun('isempty', entrez);
            [t2, k2] = first_match(w, T(:,1));
            entrez(e & t2) = T(k2(e & t2),2);
            e = cellfun('isempty', entrez) & ~cellfun('isempty', symbols);
            [t2, k2] = first_match(upper(symbols), upper(S(:,3)));
            entrez(e & t2) = S(k2(e & t2),2);
            e = cellfun('isempty', symbols) & ~cellfun('isempty', entrez);
            [t2, k2] = first_match(entrez, S(:,2));
            symbols(e & t2) = S(k2(e & t2),3);
    end
    if isempty(symbols)
        if strcmp(kind,'symbol')
            symbols = rows;
        else
            symbols = repmat({''}, m, 1);
            [tf, k] = first_match(entrez, S(:,2));
            symbols(tf) = S(k(tf),3);
        end
    end
    i = find(~cellfun('isempty', entrez));
    [q, o] = sort(-weight(i));  %#ok<ASGLU>
    i = i(o);
    [u, a] = unique(entrez(i), 'first');  %#ok<ASGLU>
    links = [rows(i(a)) u(:)];
end

function T = genes_of(species)
    T = po_genetable(species);
end

function s = species_of(ids, column)
    % The species that knows most of these Entrez IDs (column 2) or symbols (3).
    k = {'human','mouse','rat'};
    n = zeros(1,3);
    ids = unique(ids(~cellfun('isempty', ids)));
    for i = 1:3
        T = genes_of(k{i});
        T = T(~cellfun('isempty', T(:,3)),:);
        if column == 3
            % the first symbol of every Entrez ID
            [u, a] = unique(T(:,2), 'first');  %#ok<ASGLU>
            T = T(a,:);
        end
        n(i) = sum(ismember(ids, T(:,column)));
    end
    [q, i] = max(n);  %#ok<ASGLU>
    s = k{i};
end

function [tf, k] = first_match(a, b)
    [u, i] = unique(b, 'first');
    [tf, k] = ismember(a, u);
    k(tf) = i(k(tf));
end
