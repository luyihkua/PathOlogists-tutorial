function A = po_describe(rows, entrez, symbols, kind, species)
%PO_DESCRIBE  Chromosome, Ensembl ID, Entrez ID, symbol and description of the rows of a count
%   matrix (columns of PO_GENEHEAD).  entrez, symbols, kind, species: as found by PO_MAPIDS.
%   A gene annotation file (kind) comes first; what it does not have is taken from the table
%   of the species (PO_GENETABLE), by the Ensembl ID or the Entrez Gene ID.  A row that is in none
%   of them keeps its name as symbol.  If a gene has several Ensembl IDs, the one on a
%   chromosome is used rather than one on an additional contig.
    rows = rows(:);
    entrez = entrez(:);
    symbols = symbols(:);
    m = numel(rows);
    none = repmat({''}, m, 1);
    own = repmat({''}, m, 3);     % chromosome, Ensembl ID, description of the file
    r = strtrim(rows);
    if ~isempty(kind) && ~any(strcmp(kind, {'auto','ensembl','symbol','entrez'}))
        [id, q, q, q, more] = po_readgenes(kind);  %#ok<ASGLU>
        [t, k] = ismember(r, id);
        [t2, k2] = ismember(regexprep(r, '(?<=\d)\.\d+$', ''), id);
        k(~t) = k2(~t);
        t = t | t2;
        own(t,:) = more(k(t),:);
    end
    [q, T] = po_genetable(species);  %#ok<ASGLU>
    e = regexprep(regexprep(r, '[_|].*$', ''), '(?<=\d)\.\d+$', '');
    t = cellfun('isempty', regexp(e, '^ENS[A-Z]*G\d{6,}$', 'once'));
    e(t) = own(t,2);
    p = struct('human','^ENSG\d{6,}$', 'mouse','^ENSMUSG\d{6,}$', 'rat','^ENSRNOG\d{6,}$');
    other = ~cellfun('isempty', e) & cellfun('isempty', regexp(e, p.(species), 'once'));
    % by Ensembl ID
    [u, i] = unique(T(:,2), 'first');
    [t, k] = ismember(e, u);
    t = t & ~cellfun('isempty', e);
    G = repmat({''}, m, 5);
    G(t,:) = T(i(k(t)),:);
    % by Entrez ID, chromosomes before additional contigs
    Q = T(~cellfun('isempty', T(:,3)),:);
    main = cellfun(@numel, Q(:,1)) < 3;
    Q = [Q(main,:); Q(~main,:)];
    [u, i] = unique(Q(:,3), 'first');
    [t2, k] = ismember(entrez, u);
    Z = repmat({''}, m, 5);
    Z(t2,:) = Q(i(k(t2)),:);
    G(~t,:) = Z(~t,:);
    % other species: the chromosome of the human gene is not theirs
    c = G(:,1);
    c(other) = {''};
    s = symbols;
    f = cellfun('isempty', s);
    s(f) = G(f,4);
    f = cellfun('isempty', s) & cellfun('isempty', entrez) & cellfun('isempty', e);
    s(f) = rows(f);
    d = first(own(:,3), first(G(:,5), first(Z(:,5), none)));
    A = [first(own(:,1), c) first(e, G(:,2)) entrez s d];
end

function a = first(a, b)
    k = cellfun('isempty', a);
    a(k) = b(k);
end
