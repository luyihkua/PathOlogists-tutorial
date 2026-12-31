function P = po_loaddb(repair, files, keep, source, max_sub, species)
%PO_LOADDB  PwData: pathway database and names.  Genes are NCBI Entrez Gene IDs.
%   DB columns: 1 pathway, 2 pathway no., 3 molecule type, 4 molecule name,
%   5 molecule no., 6 genes (LL:Entrez ID), 7 state, 8 modification, 9 location,
%   10 role, 11 interaction ID, 12 interaction type.
%   repair: repair misspelled roles and malformed links of the original database.
%   files: own pathway annotation (BioPAX Level 3, KEGG KGML or 12-column tables,
%   see PO_READPATHWAYS); keep: use it together with the built-in pathways.
%   source: 'all' (default; Reactome, NCI/Nature, BioCarta, KEGG), 'nokegg', one of
%   'reactome', 'nci', 'biocarta', 'kegg', or 'original'; max_sub: Reactome files, largest
%   number of pathways inside a pathway (default 2; Inf: take all pathways).
%   species: 'human' (default), 'mouse' or 'rat'.  The pathways of mouse and rat were made
%   from the human ones with orthologs; the original database is human only.
%   P.Formats: {file, format, pathways, interactions} per own file;  P.Skipped:
%   pathways left out per own file (no own reactions, too many pathways inside, diseases
%   and drugs).  Pathways of diseases and drugs are not used, see PO_EXCLUDED.
%   P.NoId: molecules of own files without an Entrez Gene ID; they are skipped.
%   P.Cats: {pathway, category} of own files, see PO_CATEGORY.
%   po_loaddb('sources') returns {source, text, parts of data/pathway_database.txt}.
    v = ['Reactome ' po_versions('reactome')];
    n = [v ', NCI/Nature, BioCarta'];
    F = {'reactome','nci','biocarta','kegg'};
    B = {'all',[n ', KEGG'],F; 'nokegg',n,F(1:3); 'reactome',v,F(1); 'nci','NCI/Nature',F(2); ...
        'biocarta','BioCarta',F(3); 'kegg','KEGG',F(4); 'original', ...
        'Original PathOlogist database',{'original'}};
    if nargin > 0 && ischar(repair)
        P = B;
        return;
    end
    if nargin < 1
        repair = false;
    end
    if nargin < 2
        files = {};
    end
    if nargin < 3
        keep = true;
    end
    if nargin < 4 || isempty(source)
        source = 'all';
    end
    source = regexprep(source, {'^2026$','^2026\+KEGG$'}, {'nokegg','all'});   % former names
    if nargin < 5
        max_sub = 2;
    end
    if nargin < 6 || isempty(species)
        species = 'human';
    end
    b = find(strcmp(B(:,1), source));
    if isempty(b)
        error('po:input', 'Pathway databases: %s', strjoin(B(:,1)', ', '));
    end
    label = B{b,2};
    if ~strcmp(species,'human')
        if strcmp(source,'original')
            error('po:input', 'The original PathOlogist database is human only.');
        end
        label = sprintf('%s (%s, inferred from human)', label, species);
    end
    if ischar(files)
        files = {files};
    end
    d = po_datadir();
    old = strcmp(source, 'original');
    repair = repair && old;
    P = struct('Files',{files}, 'BuiltIn',keep || isempty(files), 'Formats',{cell(0,4)}, ...
        'Skipped',zeros(0,3), 'Own',{cell(0,1)}, 'OwnNums',zeros(0,1), 'Cats',{cell(0,2)}, 'Label','', 'Source', ...
        source, 'Old',old, 'MaxSub',max_sub, 'Species',species);
    DB = repmat({''},0,12);
    if P.BuiltIn
        DB = cellfun(@(k) po_pathdb('rows', k, species), B{b,3}(:), 'UniformOutput', false);
        DB = vertcat(DB{:});
    end
    if P.BuiltIn
        DB = DB(~po_excluded(DB(:,1)),:);   % none of diseases or drugs
    end
    if old
        null = strcmp('null', DB(:,4));
        DB(null,4) = DB(null,6);
    end
    P.Repaired = 0;
    if repair
        fix = {'outpu','output'; 'ouput','output'; 'agetn','agent'; 'agentt','agent'; 'agemt', ...
            'agent'; 'agetnt','agent'};
        for k = 1:size(fix,1)
            i = strcmp(DB(:,10), fix{k,1});
            DB(i,10) = fix(k,2);
            P.Repaired = P.Repaired + sum(i);
        end
        bad = find(~cellfun('isempty', DB(:,6)) & cellfun('isempty', ...
            regexp(DB(:,6), '^(LL|NOID):[^,:. ]+(,(LL|NOID):[^,:. ]+)*$', 'once')));
        for k = bad'
            u = regexp(strrep(DB{k,6},'LL:',' LL:'), '(?<![A-Za-z0-9])(?:LL:)?(\d+)', 'tokens');
            s = cellfun(@(t) ['LL:' t{1} ','], u, 'UniformOutput', false);
            s = [s{:}];
            if isempty(s)
                s = ' ';
            end
            DB{k,6} = s(1:end-1);
        end
        P.Repaired = P.Repaired + numel(bad);
    end
    num = str2double(DB(:,2));
    mol = str2double(DB(:,5));
    pw = repmat({''},0,2);
    if P.BuiltIn && old
        pw = po_pathdb('table', 'original_pathways');
        pw = pw(2:end,:);
        pw = pw(~po_excluded(pw(:,2)),:);
    elseif P.BuiltIn
        [q, i] = unique(num, 'first');  %#ok<ASGLU>
        pw = DB(sort(i),[2 1]);
    end
    P.NoId = 0;
    if ~isempty(files)
        G = po_genetable(species, d);
        O = cell(0,2);
        T = cell(1,numel(files));
        ids = T;
        for k = 1:numel(files)
            [T{k}, f, I] = po_readpathways(files{k}, G, max_sub, species);  %#ok<ASGLU>
            ids{k} = I.Ids;
            O = [O; I.Tops];  %#ok<AGROW>
            P.Skipped(k,:) = [I.NoReaction I.TooMany I.Section];
            [q, a, e] = fileparts(files{k});  %#ok<ASGLU>
            P.Formats(k,:) = {[a e], f, numel(unique(T{k}(:,1))), ...
                numel(unique(strcat(T{k}(:,1), char(1), T{k}(:,11))))};
        end
        T = regexprep(po_mergepathways(T, pw(:,2), 9, ids), '^ +', '');
        if old
            k = strcmp('null', T(:,4));
            T(k,4) = T(k,6);
        end
        [q, i] = po_firstrank(T(:,2));  %#ok<ASGLU>
        P.Cats = own_categories(O);
        P.Own = T(i,1);
        P.OwnNums = str2double(T(i,2));
        k = ~ismember(T(:,3), {'compound','dna'}) & cellfun('isempty', regexp(T(:,6), 'LL:', 'once'));
        P.NoId = numel(unique(T(k,5)));
        pw = [pw; T(i,[2 1])];
        DB = [DB; T];
        num = [num; str2double(T(:,2))];
        mol = [mol; str2double(T(:,5))];
    end
    P.DB = DB;
    P.PwNum = num;
    P.MolNum = mol;
    t = P.Formats(:,1)';
    if P.BuiltIn
        t = [{label} t];
    end
    P.Label = strjoin(t, ' + ');
    [P.Names, ix] = sort(lower(pw(:,2)));
    P.Nums = str2double(pw(ix,1));
end

function C = own_categories(O)
    % The pathways at the top of the files, without the top pathways themselves.
    C = cell(0,2);
    for k = 1:size(O,1)
        n = regexprep(po_category('plain', O(k,1)), '\t.*$', '');
        t = O{k,2}(~strcmpi(O{k,2}, n{1}));
        if ~isempty(t) && ~any(strcmp(C(:,1), n{1}))
            C(end+1,:) = {n{1}, strjoin(t(:)', '; ')};  %#ok<AGROW>
        end
    end
end
