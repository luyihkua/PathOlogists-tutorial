function [C, S, H] = po_checkpathways(P, path)
%PO_CHECKPATHWAYS  Is everything there that activity and consistency need?
%   C: one line per pathway: name, source, interactions, with an enzyme or regulator,
%   with an inhibitor, without an output, interactions that cannot be scored because no
%   input, agent or inhibitor has a known gene, genes, and the molecules without a gene
%   (they are skipped).
%   S: the same numbers per source; H: headers.  With PATH both tables are written, the
%   second one as <name>_sources.txt.
    H = {'Pathway','Source','Interactions','With_enzyme_or_regulator','With_inhibitor', ...
        'Without_output','Not_scorable','Genes','Molecules_without_gene'};
    l = P.DB(:,6);
    l(cellfun('isempty',l)) = {''};
    [u, q, at] = unique(l);  %#ok<ASGLU>
    g = cell(numel(u),1);
    for k = 1:numel(u)
        t = regexp(u{k}, 'LL:([A-Za-z0-9]+)', 'tokens');
        g{k} = cellfun(@(x) x{1}, t, 'UniformOutput', false);
    end
    none = cellfun('isempty', g);
    bad = none(at) & ~ismember(P.DB(:,3), {'compound','dna'});
    g(none) = {{}};
    no_gene = ismember(P.DB(:,3), {'compound','dna'});
    [in, first] = po_firstrank(strcat(P.DB(:,2), {char(1)}, P.DB(:,11)));
    n = numel(first);
    r = regexprep(regexprep(P.DB(:,10), '^(agetn|agentt|agemt|agetnt)$', 'agent'), ...
        '^(outpu|ouput)$', 'output');
    has = @(x) accumarray(in, double(x), [n 1]) > 0;
    in_ = ~no_gene & ~strcmp(r,'output');
    F = [ones(n,1) has(strcmp(r,'agent')) has(strcmp(r,'inhibitor')) ~has(strcmp(r, ...
        'output')) has(in_) & ~has(in_ & ~bad)];
    num = P.PwNum(first);
    m = numel(P.Names);
    C = cell(m,9);
    [tf, pos] = ismember(num, P.Nums);
    T = zeros(m,5);
    for j = 1:5
        T(:,j) = accumarray(pos(tf), double(F(tf,j)), [m 1]);
    end
    [tf, pos] = ismember(P.PwNum, P.Nums);  %#ok<ASGLU>
    pos(~tf) = m+1;
    [q, o] = sort(pos);  %#ok<ASGLU>
    e = cumsum(accumarray(pos,1,[m+1 1]));
    b = [1; e(1:end-1)+1];
    s = regexp(P.Names, '\(([^()]*)\)$', 'tokens', 'once');
    for k = 1:m
        i = o(b(k):e(k));
        if numel(s{k}) > 0
            t = upper(s{k}{1});
        else
            t = 'OWN FILE';
        end
        x = g(at(i(~no_gene(i))));
        x = unique([x{:}]);
        y = P.DB(i(bad(i)),4);
        [q, w] = unique(y, 'first');  %#ok<ASGLU>
        y = y(sort(w));
        C(k,:) = [P.Names(k) {t} num2cell(T(k,:)) {numel(x)} {strjoin(reshape(y,1,[]), '; ')}];
    end
    [u, q, i] = unique(C(:,2));  %#ok<ASGLU>
    V = zeros(numel(u),6);
    V(:,1) = accumarray(i(:),1);
    for j = 1:5
        V(:,j+1) = accumarray(i(:), T(:,j));
    end
    S = [u(:) num2cell(V)];
    if nargin < 2
        return;
    end
    [d, b] = fileparts(path);
    f = fopen(fullfile(d, [b '_sources.txt']), 'w', 'n', 'UTF-8');
    if f < 0
        error('Cannot write file: %s', path);
    end
    fprintf(f, '%s\n', strjoin([{'Source','Pathways'} H(3:7)], sprintf('\t')));
    Q = S';
    fprintf(f, '%s\t%d\t%d\t%d\t%d\t%d\t%d\n', Q{:});
    fclose(f);
    f = fopen(path, 'w', 'n', 'UTF-8');
    fprintf(f, '%s\n', strjoin(H, sprintf('\t')));
    Q = C';
    fprintf(f, '%s\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%s\n', Q{:});
    fclose(f);
end
