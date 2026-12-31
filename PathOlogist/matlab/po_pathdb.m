function r = po_pathdb(action, varargin)
%PO_PATHDB  The pathway databases in one file, data/pathway_database.txt (tab-delimited text).
%   T = po_pathdb('table', name, n)  one of the small tables, with the names of the columns in
%                                    the first row;  n: number of columns (optional)
%   T = po_pathdb('rows', database, species)
%                                    the rows of 'reactome', 'nci', 'biocarta', 'kegg' or
%                                    'original' with 12 columns, see PO_LOADDB
%   po_pathdb('save', S, L, keep)    writes new tables;  S: {name, table with the names of the
%                                    columns};  L: {database, rows of human, mouse, rat}.  All
%                                    other lines stay as they are.  keep: the former file goes
%                                    to data/previous
%   k = po_pathdb('stamp')           text that changes when the file changes
%   The main table has one line per molecule in an interaction, with the genes of human, mouse
%   and rat in three columns:  Database, Pathway, Pathway_number, Molecule_type, Molecule,
%   Molecule_number, Genes_human, Genes_mouse, Genes_rat, State, Modification, Location, Role,
%   Interaction_ID, Interaction_type.  Above it are the small tables; their lines begin with ##
%   and the name of the table.  Lines with a single # are comments.  The file can be changed
%   with a text editor; the Python program reads the same file.
    persistent key small
    f = fullfile(po_datadir(), 'pathway_database.txt');
    a = dir(f);
    now_ = sprintf('%s %.10f %d', f, a.datenum, a.bytes);
    switch action
        case 'stamp'
            r = now_;
        case 'table'
            if ~strcmp(key, now_)
                small = small_tables(f);
                key = now_;
            end
            r = small{strcmp(small(:,1), varargin{1}),2};
            if nargin > 2 && size(r,2) < varargin{2}
                r(:,end+1:varargin{2}) = {''};
            end
        case 'rows'
            r = rows_(f, varargin{:});
        case 'save'
            save_(f, varargin{:});
            key = '';
            r = f;
    end
end

function N = databases()
    % key, name in the first column, source at the end of the pathway names (those of the
    % original database have it already)
    N = {'reactome','Reactome','REACTOME'; 'nci','NCI/Nature','NCI/NATURE'; ...
        'biocarta','BioCarta','BIOCARTA'; 'kegg','KEGG','KEGG'; 'original','PathOlogist 2011',''};
end

function [b, s, e] = lines_(f)
    % Bytes of the file, first and last byte of its lines.
    h = fopen(f, 'r');
    b = fread(h, Inf, 'uint8=>uint8')';
    fclose(h);
    b(b == 13) = [];
    if numel(b) >= 3 && all(b(1:3) == [239 187 191])
        b = b(4:end);
    end
    if b(end) ~= 10
        b(end+1) = 10;
    end
    e = find(b == 10);
    s = [1 e(1:end-1)+1];
end

function k = begins(b, s, e, t)
    % Lines that begin with the text t.
    t = uint8([t sprintf('\t')]);
    k = find(e-s >= numel(t));
    for i = 1:numel(t)
        k = k(b(s(k)+i-1) == t(i));
    end
end

function x = bytes_(b, s, e, k)
    % The lines k, in the order of the file.
    if isempty(k)
        x = b([]);
        return;
    end
    a = [1 find(diff(k) ~= 1)+1];
    z = [a(2:end)-1 numel(k)];
    x = arrayfun(@(i) b(s(k(a(i))):e(k(z(i)))), 1:numel(a), 'UniformOutput', false);
    x = [x{:}];
end

function S = small_tables(f)
    [b, s, e] = lines_(f);
    k = find(b(s) == '#');
    k = k(e(k)-s(k) > 2);
    k = k(b(s(k)+1) == '#');
    b = b(1:e(k(end)));
    s = s(1:k(end));
    e = e(1:k(end));
    n = cell(1,numel(k));
    for i = 1:numel(k)
        n{i} = strtok(char(b(s(k(i))+2:min(s(k(i))+60, e(k(i))-1))), sprintf('\t'));
    end
    [u, q, j] = unique(n);  %#ok<ASGLU>
    S = cell(numel(u),2);
    for i = 1:numel(u)
        T = po_readcells(bytes_(b, s, e, k(j == i)));
        w = find(~cellfun('isempty', T(1,:)), 1, 'last');
        S(i,:) = {u{i}, T(:,2:w)};
    end
end

function T = rows_(f, database, species)
    if nargin < 3 || isempty(species)
        species = 'human';
    end
    N = databases();
    N = N(strcmp(N(:,1), database),:);
    [b, s, e] = lines_(f);
    T = po_readcells(bytes_(b, s, e, begins(b, s, e, N{2})), 15);
    T = T(:,[2:6 6+find(strcmp(species, {'human','mouse','rat'})) 10:15]);
    t = N{3};
    if ~isempty(t)
        if ~strcmp(species, 'human')
            t = [t '-INFERRED'];
        end
        T(:,1) = strcat(T(:,1), ['(' t ')']);
    end
end

function save_(f, S, L, keep)
    if nargin < 3
        L = cell(0,4);
    end
    [b, s, e] = lines_(f);
    N = databases();
    W = cell(size(S,1)+size(L,1), 3);   % first line, lines, new text
    m = begins(b, s, e, 'Database');
    for i = 1:size(S,1)
        T = S{i,2};
        T = [repmat({['##' S{i,1}]}, size(T,1), 1) T];  %#ok<AGROW>
        W(i,:) = {m(1), begins(b, s, e, ['##' S{i,1}]), text_(T)};
    end
    for i = 1:size(L,1)
        q = N(strcmp(N(:,1), L{i,1}),:);
        H = L{i,2};
        c = 0;
        if ~isempty(q{3})
            c = numel(q{3})+2;
        end
        n = cellfun(@(x) x(1:end-c), H(:,1), 'UniformOutput', false);
        T = [repmat(q(2), size(H,1), 1) n H(:,2:5) H(:,6) L{i,3}(:,6) L{i,4}(:,6) H(:,7:12)];
        W(size(S,1)+i,:) = {numel(s)+1, begins(b, s, e, q{2}), text_(T)};
    end
    for i = 1:size(W,1)
        if ~isempty(W{i,2})
            W{i,1} = W{i,2}(1);
        end
    end
    [q, o] = sort([W{:,1}]);
    old = true(1, numel(s));
    old([W{:,2}]) = false;
    new = regexprep(f, 'txt$', 'new');
    h = fopen(new, 'w');
    if h < 0
        error('po:input', 'Cannot write %s.', new);
    end
    at = 1;
    for i = 1:numel(o)
        k = at:q(i)-1;
        fwrite(h, bytes_(b, s, e, k(old(k))), 'uint8');
        fwrite(h, W{o(i),3}, 'uint8');
        at = q(i);
    end
    k = at:numel(s);
    fwrite(h, bytes_(b, s, e, k(old(k))), 'uint8');
    fclose(h);
    if nargin > 3 && keep
        p = fullfile(fileparts(f), 'previous');
        if ~exist(p, 'dir')
            mkdir(p);
        end
        copyfile(f, p);
    end
    [ok, t] = movefile(new, f, 'f');
    if ~ok
        error('po:input', 'Cannot write %s: %s', f, t);
    end
end

function b = text_(T)
    T = T';
    b = unicode2native(sprintf([strjoin(repmat({'%s'},1,size(T,1)), '\t') '\n'], T{:}), 'UTF-8');
end
