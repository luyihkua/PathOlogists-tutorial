function r = po_versions(action, varargin)
%PO_VERSIONS  Versions of the pathway databases and gene tables; update of the databases.
%   T = po_versions('table')          the table versions with its header line
%   v = po_versions('reactome')       release of the built-in Reactome pathways
%   t = po_versions('check')          asks Reactome and Ensembl for their present release and
%                                     updates the table; one line of text per database
%   T = po_versions('formats')        the files that are accepted (table file_formats)
%   t = po_versions('update', files)  puts files into the built-in tables; what they are is
%                                     found from the files.  Reactome: biopax.zip or
%                                     Homo_sapiens.owl of a newer release (without a file it
%                                     is downloaded).  KEGG: KGML files of human (hsa*.xml);
%                                     every map replaces the map with the same number, or is
%                                     added.  Diseases and drugs are left out (PO_EXCLUDED), the other
%                                     databases stay as they are, and the pathways of mouse and
%                                     rat are made again.  The former file is kept in
%                                     data/previous.
%   v = po_versions('release', file)  number of the Reactome release of a BioPAX file
%   The tables are in data/pathway_database.txt (PO_PATHDB); the Python program reads the
%   same file, so an update in one of them serves both.
    d = po_datadir();
    switch action
        case 'table'
            r = po_pathdb('table', 'versions');
        case 'formats'
            r = po_pathdb('table', 'file_formats');
        case 'reactome'
            T = po_pathdb('table', 'versions');
            r = T{strcmp(T(:,1),'reactome'),3};
        case 'check'
            get_ = @fetch;
            if ~isempty(varargin)
                get_ = varargin{1};
            end
            r = check(get_);
        case 'release'
            r = release(varargin{1});
        case 'update'
            r = update_any(d, varargin{:});
    end
end

function t = fetch(url)
    try
        t = webread(url, weboptions('ContentType','text', 'Timeout',30));
    catch ME
        if exist('webread', 'file')
            rethrow(ME);
        end
        t = urlread(url);  %#ok<URLRD>
    end
end

function t = check(get_)
    T = po_pathdb('table', 'versions');
    was = T;
    t = {};
    A = {'reactome','https://reactome.org/ContentService/data/database/version', ...
        '^\s*(\d+)\s*$','%s'; 'genes', ...
        'https://rest.ensembl.org/info/software?content-type=application/json', ...
        '"release"\s*:\s*"?(\d+)','Ensembl %s'};
    for i = 1:size(A,1)
        k = find(strcmp(T(:,1), A{i,1}));
        w = '';
        try
            m = regexp(get_(A{i,2}), A{i,3}, 'tokens', 'once');
            if isempty(m)
                w = 'unexpected answer';
            end
        catch ME
            w = strtok(ME.message, sprintf('\n'));
        end
        if ~isempty(w)
            q = regexp(A{i,2}, '/', 'split');
            t{end+1} = sprintf('%s: not checked (%s: %s)', T{k,2}, q{3}, w);  %#ok<AGROW>
            continue;
        end
        n = sprintf(A{i,4}, m{1});
        if number(n) ~= number(T{k,5})
            T(k,5:6) = {n, ''};
        end
        T{k,7} = today_();
        T{k,8} = 'newer version available';
        if number(T{k,3}) >= number(n)
            T{k,8} = 'current';
        end
        t{end+1} = sprintf('%s: in use %s, newest %s, %s', T{k,2}, T{k,3}, T{k,5}, T{k,8});  %#ok<AGROW>
    end
    if ~isequal(T, was)
        po_pathdb('save', {'versions',T});
    end
end

function v = release(file)
    n = lower(file);
    if numel(n) > 3 && (strcmp(n(end-3:end),'.zip') || strcmp(n(end-2:end),'.gz'))
        x = tempname();
        mkdir(x);
        tidy = onCleanup(@() clean(x));
        if strcmp(n(end-3:end),'.zip')
            L = unzip(file, x);
            L = L(~cellfun('isempty', regexpi(L, '\.(owl|xml)$', 'once')));
            k = ~cellfun('isempty', regexpi(L, 'homo.sapiens', 'once'));
            L = [L(k) L(~k)];
        else
            copyfile(file, fullfile(x,'x.gz'));
            gunzip(fullfile(x,'x.gz'), x);
            L = {fullfile(x,'x')};
        end
        v = '';
        if ~isempty(L)
            q = L{1};
            if ~exist(q, 'file')
                q = fullfile(x, q);
            end
            v = release(q);
        end
        return;
    end
    h = fopen(file, 'r');
    if h < 0
        error('po:input', 'Cannot open file: %s', file);
    end
    t = fread(h, 4000, 'uint8=>char')';
    fclose(h);
    m = regexp(t, 'reactome\.org/biopax/(\d+)/', 'tokens', 'once');
    v = '';
    if ~isempty(m)
        v = m{1};
    end
end

function t = update_any(d, files)
    % Reactome or KEGG, found from the files.
    if nargin < 2 || isempty(files)
        t = update(d);
        return;
    end
    if ischar(files)
        files = {files};
    end
    M = cell(numel(files),3);
    for i = 1:numel(files)
        M(i,:) = kegg_map(files{i});
    end
    kegg = ~cellfun('isempty', M(:,2));
    if all(kegg)
        t = update_kegg(d, files, M);
        return;
    end
    known = ~any(kegg);
    for i = 1:numel(files)*known
        try
            known = known && ~isempty(release(files{i}));
        catch
            known = false;
        end
    end
    if ~known
        error('po:input', 'These files cannot update a built-in database. Accepted are: biopax.zip or Homo_sapiens.owl of Reactome (BioPAX Level 3), or KGML files of KEGG for human (hsa*.xml). Use "Load pathway files" for files of other sources.');
    end
    t = update(d, files);
end

function m = kegg_map(file)
    % {organism, map number, year in which the file was made} of a KGML file; empty cells
    % for other files.
    m = {'','',NaN};
    [q, q, e] = fileparts(file);  %#ok<ASGLU>
    if ~strcmpi(e,'.xml')
        return;
    end
    t = po_readtext(file, 4000);
    p = regexp(t, '<pathway\s[^>]*>', 'match', 'once');
    if isempty(p)
        return;
    end
    a = regexp(p, '(\w+)="([^"]*)"', 'tokens');
    a = vertcat(a{:});
    v = {'','',''};
    n = {'org','number','name'};
    for i = 1:3
        k = find(strcmp(a(:,1), n{i}), 1);
        if ~isempty(k)
            v{i} = a{k,2};
        end
    end
    if isempty(v{2})
        v{2} = v{3};
    end
    y = regexp(t, 'Creation date:[^>]*?\D(20\d\d)\D', 'tokens', 'once');
    if isempty(y)
        y = {'NaN'};
    end
    m = {v{1}, regexprep(v{2}, '\D', ''), str2double(y{1})};
end

function s = section(n, T)
    % KEGG section of a map: from the table of the maps, or from its number.
    k = find(strcmp(T(:,1), n), 1);
    if ~isempty(k)
        s = T{k,4};
    else
        s = po_excluded(n);
        if isempty(s)
            s = 'New map';
        end
    end
end

function t = update_kegg(d, files, M)
    if ~all(strcmp(M(:,1),'hsa'))
        error('po:input', 'The built-in KEGG pathways are updated with the maps of human (hsa*.xml); those of mouse and rat are made from them. Use "Load pathway files" for other organisms.');
    end
    y = [M{:,3}];
    k = find(y < 2021);
    if ~isempty(k)
        q = sort(arrayfun(@(i) sprintf('%s (%d)', M{i,2}, y(i)), k, 'UniformOutput', false));
        error('po:input', 'These maps are older than the built-in ones of late 2021, so they were not used: %s. Download them again.', ...
            strjoin(q, ', '));
    end
    T = po_pathdb('table', 'kegg_maps', 6);
    head = T(1,:);
    T = T(2:end,:);
    G = po_genetable('human', d);
    new = cell(0,3);
    left = {};
    for i = 1:numel(files)
        s = section(M{i,2}, T);
        if any(strcmp(s, {'Human Diseases','Drug Development'}))
            left{end+1} = M{i,2};  %#ok<AGROW>
            continue;
        end
        R = po_readpathways(files{i}, G, Inf);
        if po_excluded(R(1,1))
            left{end+1} = M{i,2};  %#ok<AGROW>
            continue;
        end
        new = new(~strcmp(new(:,1), M{i,2}),:);
        new(end+1,:) = {M{i,2}, R, s};  %#ok<AGROW>
    end
    if isempty(new)
        error('po:input', 'These maps belong to diseases or drugs, which are not used.');
    end
    name_ = @(R) R{1,1}(1:end-6);   % without (KEGG)
    gone = cellfun(name_, new(:,2), 'UniformOutput', false);
    gone = [gone; T(ismember(T(:,1), new(:,1)),2)];
    old = po_pathdb('rows', 'kegg');
    kept = old(~ismember(old(:,1), strcat(gone,'(KEGG)')),:);
    H = po_mergepathways([{kept} new(:,2)'], {}, 7);
    L = {'kegg', H, po_convertpathways(H,'mouse'), po_convertpathways(H,'rat')};
    for i = 1:size(new,1)
        T = T(~strcmp(T(:,1), new{i,1}),:);
        n = name_(new{i,2});
        T(end+1,:) = {new{i,1}, n, n, new{i,3}, 'yes', today_()};  %#ok<AGROW>
    end
    [q, i] = sort(strcat(T(:,1), char(1), T(:,2)));  %#ok<ASGLU>
    T = T(i,:);
    S = {'kegg_maps', [head; T]};
    u = firstnames(H(:,1));
    S(2,:) = {'categories', renew('KEGG', 'section of the KEGG map', u, ...
        [T(:,2) strrep(T(:,4),'New map','')])};
    V = po_pathdb('table', 'versions');
    r = find(strcmp(V(:,1), 'kegg'));
    k = sum(~cellfun('isempty', T(:,6)));
    s = {'s',''};
    V{r,3} = sprintf('late 2021; %d map%s renewed', k, s{1+(k == 1)});
    V{r,7} = today_();
    po_pathdb('save', [S; {'versions',V}], L, true);
    c = @(X) numel(unique(X(:,1)));
    t = sprintf('KEGG: %d map%s read, %d of the former maps replaced; now %d pathways (before: %d).', ...
        size(new,1), s{1+(size(new,1) == 1)}, c(old)-c(kept), c(H), c(old));
    if ~isempty(left)
        t = sprintf('%s Left out, diseases or drugs: %s.', t, strjoin(sort(left), ', '));
    end
    t = [t ' The pathways of mouse and rat were made again. The former database file is in data/previous.'];
end

function T = renew(source, basis, names, C)
    % The table of the categories after an update of one database.  names: its pathways;
    % C: {name without the source, category}.
    T = po_pathdb('table', 'categories', 4);
    n = regexprep(po_category('plain', names), '\t.*$', '');
    k = lower(C(:,1));
    N = [repmat({source},numel(n),1) regexprep(names(:), '\([^()]*\)$', '') ...
        repmat({'not classified'},numel(n),1) repmat({basis},numel(n),1)];
    [t, i] = ismember(n, k);
    N(t,3) = C(i(t),2);
    s = strcmp(T(:,1), source);
    % a file that does not say what is above a pathway: the former category stays
    b = strcmpi(N(:,3), n) | cellfun('isempty', N(:,3)) | strcmp(N(:,3), 'not classified');
    W = T(s,:);
    [t, i] = ismember(n, regexprep(po_category('plain', strcat(W(:,2),'(x)')), '\t.*$', ''));
    N(b & t,3) = W(i(b & t),3);
    N(cellfun('isempty', N(:,3)),3) = {'not classified'};
    a = find([s; true], 1);
    T = [T(1:a-1,:); N; T(a-1+find(~s(a:end)),:)];
end

function u = firstnames(x)
    [q, i] = unique(x, 'first');  %#ok<ASGLU>
    u = x(sort(i));
end

function t = update(d, file)
    if nargin < 2 || isempty(file)
        x = tempname();
        mkdir(x);
        tidy = onCleanup(@() clean(x));
        file = fullfile(x, 'biopax.zip');
        u = 'https://reactome.org/download/current/biopax.zip';
        if exist('websave', 'file')
            websave(file, u, weboptions('Timeout',600));
        else
            urlwrite(u, file);  %#ok<URLWR>
        end
    end
    if ischar(file)
        file = {file};
    end
    new = release(file{1});
    if isempty(new)
        error('po:input', 'This is not a pathway file of Reactome. Use biopax.zip or Homo_sapiens.owl from reactome.org/download-data (BioPAX Level 3).');
    end
    V = po_pathdb('table', 'versions');
    r = find(strcmp(V(:,1), 'reactome'));
    was = V{r,3};
    if number(new) < number(was)
        error('po:input', 'This file is release %s; release %s is in use already.', new, was);
    end
    G = po_genetable('human', d);
    T = cell(1, numel(file));
    ids = T;
    top = cell(0,2);
    gone = 0;
    for i = 1:numel(file)
        [T{i}, q, I] = po_readpathways(file{i}, G);  %#ok<ASGLU>
        ids{i} = I.Ids;
        top = [top; I.Tops];  %#ok<AGROW>
        gone = gone+I.Section;
    end
    % the files that are numbered together; KEGG has its own numbers
    n = {'reactome','nci','biocarta'};
    old = cell(1,3);
    for i = 1:3
        old{i} = po_pathdb('rows', n{i});
    end
    n0 = numel(unique(old{1}(:,1)));
    q = vertcat(ids{:});
    n1 = numel(unique(q(:,2)));
    if n1 < .7*n0
        error('po:input', 'Only %d pathways were found in this file (%d are in use), so it was not used. Is the file complete?', ...
            n1, n0);
    end
    A = po_mergepathways([T {[old{2}; old{3}]}], {}, 8, ids);
    s = {'(REACTOME)','(NCI/NATURE)','(BIOCARTA)'};
    L = cell(3,4);
    for i = 1:3
        R = A(~cellfun('isempty', regexp(A(:,1), [regexptranslate('escape',s{i}) '$'], 'once')),:);
        L(i,:) = {n{i}, R, po_convertpathways(R,'mouse'), po_convertpathways(R,'rat')};
    end
    % several pathways of one name: all their categories
    k = regexprep(po_category('plain', top(:,1)), '\t.*$', '');
    [k, q, j] = unique(k);  %#ok<ASGLU>
    c = cell(numel(k),1);
    for i = 1:numel(k)
        q = cellfun(@(x) x(:)', top(j == i,2), 'UniformOutput', false);
        c{i} = strjoin(unique([q{:}]), '; ');
    end
    C = renew('Reactome', ...
        'top level of the Reactome hierarchy', firstnames(L{1,2}(:,1)), [k c]);
    if ~strcmp(new, was)
        a = '';
        if number(new) == number(V{r,5})
            a = V{r,6};
        end
        V(r,3:4) = {new, a};
        if number(new) >= number(V{r,5})
            V(r,[5 6 8]) = {new, a, 'current'};
        end
        V{r,7} = today_();
    end
    po_pathdb('save', {'versions',V; 'categories',C}, L, true);
    t = sprintf('Reactome %s replaced by %s: %d pathways (before: %d). Left out, diseases or drugs: %d. The pathways of mouse and rat were made again. The former database file is in data/previous.', ...
        was, new, n1, n0, gone);
end

function v = number(t)
    v = str2double(regexprep(t, '\D+', ''));
    if isnan(v)
        v = 0;
    end
end

function t = today_()
    try
        t = char(datetime('now', 'Format','yyyy-MM-dd'));
    catch
        t = datestr(now, 'yyyy-mm-dd');  %#ok<TNOW1,DATST>
    end
end

function clean(x)
    if exist(x, 'dir')
        [q, w] = rmdir(x, 's');  %#ok<ASGLU>
    end
end
