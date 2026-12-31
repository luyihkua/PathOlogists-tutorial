function [R, kind, info] = po_readpathways(file, ids, max_sub, species)
%PO_READPATHWAYS  Pathway annotation file -> rows of the 12-column table.
%   Every interaction lists its molecules by role (input, agent, inhibitor,
%   output), as in the NCI Pathway Interaction Database and the original PathOlogist:
%     format            input        agent                   inhibitor             output
%     12-column table   input        agent                   inhibitor             output
%     KEGG KGML         substrate    enzyme of the reaction  -                     product
%       relation        target       source (activation)     source (inhibition)   target
%     BioPAX Level 3    left         controller (Catalysis,  controller (control-  right
%       (Reactome ...)               ACTIVATION)             Type INHIBITION...)
%   The gene column keeps how a molecule is built, see PO_JOINGENES: genes joined by a
%   comma are all needed (complex); (a|b) are alternatives (gene family).
%   ids: cell {Ensembl ID, Entrez ID, symbol} (PO_GENETABLE), used to turn
%   gene numbers into symbols and symbols into gene numbers.  UniProt numbers are not used:
%   a file that has no Entrez Gene ID is read by its gene symbols;  NOID: marks a molecule
%   without an Entrez Gene ID, it is skipped.  max_sub (default 2): Reactome, see BIOPAX.
%   info.Ids: {pathway, Reactome ID}; info.Tops: {pathway, cell with the pathways at the top of
%   the hierarchy above it, or the section of the KEGG map}; info.NoReaction, info.TooMany, info.Section (diseases
%   and drugs): pathways left out.
%   species: 'human' (default), 'mouse' or 'rat'.
%   Files: plain, .gz, or the biopax.zip of Reactome (the file of the species is used).
    if nargin < 4
        species = 'human';
    end
    if nargin < 2 || isempty(ids)
        ids = po_genetable(species);
    end
    if nargin < 3
        max_sub = 2;
    end
    info = struct('Ids',{cell(0,2)}, 'Tops',{cell(0,2)}, 'NoReaction',0, 'TooMany',0, 'Section',0);
    shown = file;
    if numel(file) > 3 && strcmpi(file(end-3:end), '.zip')
        [file, tidy] = from_zip(file, species);
    end  %#ok<NASGU>
    top = po_readtext(file, 4000);
    t = top;
    g = ~cellfun('isempty', ids(:,3)) & ~cellfun('isempty', regexp(ids(:,2), '^\d+$', 'once'));
    ids = ids(g,2:3);
    if ~isempty(regexp(top, '<!DOCTYPE pathway|<pathway\s', 'once'))
        [u, i] = unique(ids(:,1), 'first');
        kind = 'KEGG KGML';
        t = regexp(top, '<pathway\s[^>]*number="(\d+)"', 'tokens', 'once');
        if ~isempty(t) && ~isempty(po_excluded(t{1}))
            only_left_out();
        end
        R = kgml(file, containers.Map(u, ids(i,2)));
        if ~isempty(t)
            T = po_pathdb('table', 'kegg_maps', 4);
            j = find(strcmp(T(:,1), t{1}), 1);
            if ~isempty(j) && ~isempty(R)
                info.Tops = {R{1,1}, T(j,4)};
            end
        end
    elseif ~isempty(strfind(top, 'biopax-level3'))
        %#ok<*STREMP>
        [u, i] = unique(upper(ids(:,2)), 'first');
        kind = 'BioPAX Level 3';
        [R, info] = biopax(file, containers.Map(u, ids(i,1)), max_sub, info, ...
            shown, organism(species));
    elseif ~isempty(strfind(top, 'biopax-level2')) || ~isempty(strfind(top, '<sbml')) ...
        || ~isempty(strfind(top, 'http://pathvisio.org'))
        error('This format cannot be read. Use BioPAX Level 3 (Reactome, Pathway Commons), KEGG KGML or the 12-column table.');
    else
        kind = 'PathOlogist table';
        R = repmat({''}, 0, 12);
        if any(top == sprintf('\t'))
            R = po_readcells(file);
        end
        if size(R,2) < 12
            R(:,end+1:12) = {''};
        end
        R = R(:,1:12);
        R(:,6) = regexprep(R(:,6), 'UP:[A-Za-z0-9-]+', 'NOID:protein');
        R = R(ismember(strtrim(R(:,10)), {'input','agent','inhibitor','output'}) & ...
            ~cellfun('isempty', R(:,11)),:);
        if isempty(R)
            error('No interaction found. A pathway annotation is a KEGG KGML file, a BioPAX Level 3 file or a tab-separated table with 12 columns: pathway, pathway number, molecule type, molecule name, molecule number, Entrez Gene IDs (LL:...), state, modification, location, role (input, agent, inhibitor, output), interaction number, interaction type.');
        end
    end
    % pathways of diseases and drugs are left out
    k = po_excluded(R(:,1));
    if any(k)
        info.Section = info.Section+numel(unique(R(k,1)));
        R = R(~k,:);
        if isempty(R)
            only_left_out();
        end
        if ~isempty(info.Ids)
            info.Ids = info.Ids(~po_excluded(info.Ids(:,1)),:);
        end
    end
end

function only_left_out()
    error('po:input', 'This file holds only pathways of diseases or drugs. They are not used (see the tab "Left out").');
end

function [f, tidy] = from_zip(file, species)
    % The BioPAX file of the species in a zip file, unpacked into a temporary folder.
    d = tempname();
    mkdir(d);
    tidy = onCleanup(@() clean(d));
    L = unzip(file, d);
    L = L(~cellfun('isempty', regexpi(L, '\.(owl|xml)$', 'once')));
    o = organism(species);
    k = find(~cellfun('isempty', regexpi(L, strrep(o{1},' ','.'), 'once')), 1);
    if isempty(k) && numel(L) == 1
        k = 1;
    end
    if isempty(k)
        error('No BioPAX file (.owl) for %s was found in this zip file.', species);
    end
    f = L{k};
    if ~exist(f,'file')
        f = fullfile(d, f);
    end
end

function clean(d)
    try
        if exist('OCTAVE_VERSION','builtin')
            confirm_recursive_rmdir(false, 'local');
        end
        rmdir(d, 's');
    catch
    end  %#ok<NOCOM>
end

% ------------------------------------------------------------ rows of the table
function r = rows(action, x)
    % The table is collected here, in one place, so that it is not copied for every line.
    persistent C n
    switch action
        case 'start'
            C = cell(1000,12);
            n = 0;
            r = 0;
        case 'add'
            k = size(x,1);
            if n+k > size(C,1)
                C{2*size(C,1)+k,1} = [];
            end
            C(n+1:n+k,:) = x;
            n = n+k;
            r = n;
        case 'get'
            r = C(1:n,:);
            C = {};
            n = 0;
    end
end

function k = add(k, pathway, kind, M)
    % k: number of interactions so far.  M: one line per molecule: role, type, name, link,
    % state, modification, location.
    if isempty(M) || ~any(ismember(M(:,1), {'input','output'}))
        return;
    end
    k = k+1;
    m = size(M,1);
    R = cell(m,12);
    seen = cell(1,m);
    q = false(1,m);
    for i = 1:m
        key = strjoin(M(i,2:7), char(1));
        seen{i} = [M{i,1} char(1) key];
        if any(strcmp(seen{i}, seen(1:i-1)))
            continue;
        end
        q(i) = true;
        R(i,:) = {pathway, '1', M{i,2}, M{i,3}, key, M{i,4}, M{i,5}, M{i,6}, M{i,7}, M{i,1}, ...
            sprintf('%d',k), kind};
    end
    rows('add', R(q,:));
end

function R = finish()
    % The same molecule always gets the same number.
    R = rows('get');
    R(:,5) = arrayfun(@(x) sprintf('%d',x), po_firstrank(R(:,5)), 'UniformOutput', false);
end

% -------------------------------------------------------------------- KEGG KGML
function R = kgml(file, symbol_of)
    % Reactions: substrate -> input, product -> output, enzyme -> agent.  Relations:
    % the target is input and output, the source is agent or inhibitor; gene expression
    % has the DNA as input (as in the PathOlogist database).
    X = po_xml(file);
    rows('start');
    W = 0;
    [q, C.Order] = sort(X.Parent);
    C.First = ones(numel(q),1);
    C.Last = zeros(numel(q),1);
    [u, a] = unique(q, 'first');
    [u, b] = unique(q, 'last');
    C.First(u(u > 0)) = a(u > 0);
    C.Last(u(u > 0)) = b(u > 0);
    C.Tag = X.Tag;
    root = find(strcmp(X.Tag,'pathway'), 1);
    title_ = po_attr(X.Attr{root}, 'title');
    if isempty(title_)
        title_ = po_attr(X.Attr{root}, 'name');
    end
    title_ = [title_ '(KEGG)'];
    e = find(strcmp(X.Tag, 'entry'));
    id = cellfun(@(a) po_attr(a,'id'), X.Attr(e), 'UniformOutput', false);
    [id, k] = unique(id, 'last');
    e = e(k);
    [e, k] = sort(e);
    id = id(k);
    n = numel(e);
    at = containers.Map('KeyType','char', 'ValueType','double');
    for i = 1:n
        at(id{i}) = i;
    end
    E = cell(n,3);
    type_ = cell(n,1);
    reacts = cell(n,1);
    for i = 1:n
        a = X.Attr{e(i)};
        q = words(po_attr(a,'name'));
        g = q(~cellfun('isempty', regexp(q, '^[a-z]{3,4}:\d+$', 'once')) & ~strncmp(q,'cpd',3));
        g = regexprep(g, '^.*:', '');
        p = kids(C,e(i), 'graphics');
        lab = '';
        if ~isempty(p)
            lab = po_attr(X.Attr{p(1)}, 'name');
        end
        lab = regexprep(regexprep(lab, ',.*$', ''), '\.+$', '');
        if isempty(lab)
            lab = strjoin(regexprep(q, '^.*:', ''), ' ');
        end
        type_{i} = po_attr(a,'type');
        reacts{i} = words(po_attr(a,'reaction'));
        switch type_{i}
            case 'compound'
                E(i,:) = {'compound', lab, ''};
            case {'gene','ortholog','enzyme'}
                if ~isempty(g) && all(isKey(symbol_of, g))
                    lab = strjoin(values(symbol_of, g), ',');
                end
                % several genes in one box: alternatives
                l = strjoin(strcat('LL:', g), '|');
                if numel(g) > 1
                    l = ['(' l ')'];
                end
                E(i,:) = {'protein', lab, l};
        end
    end
    % reaction name -> enzymes
    by = containers.Map('KeyType','char','ValueType','any');
    for i = find(ok_type(E, type_))'
        for q = unique(reacts{i})
            if isKey(by,q{1})
                by(q{1}) = [by(q{1}) i];
            else
                by(q{1}) = i;
            end
        end
    end
    for i = 1:n
        if ~strcmp(type_{i}, 'group')
            continue;
        end
        c = arrayfun(@(j) po_attr(X.Attr{j},'id'), kids(C,e(i),'component'), 'UniformOutput', ...
            false);
        c = c(isKey(at, c));
        c = cellfun(@(j) at(j), c);
        c = c(~cellfun('isempty', E(c,1)));
        l = E(c,3);
        E(i,:) = {'complex', strjoin(E(c,2)','/'), strjoin(l(~cellfun('isempty',l))',',')};
    end
    member = @(role, i) [{role} E(i,:) {'','',''}];
    ok = ~cellfun('isempty', E(:,1));
    react = find(strcmp(X.Tag,'reaction'))';
    for r = react
        names = words(po_attr(X.Attr{r},'name'));
        S = cell(0,7);
        for t = {'substrate','product'; 'input','output'}
            for j = kids(C,r, t{1})
                q = po_attr(X.Attr{j}, 'id');
                if ~isempty(q) && isKey(at, q) && ok(at(q))
                    S(end+1,:) = member(t{2}, at(q));  %#ok<AGROW>
                else
                    S(end+1,:) = {t{2}, 'compound', regexprep(po_attr(X.Attr{j},'name'), '^.*:', ...
                        ''), '', '', '', ''};
                end
            end
        end
        z = zeros(1,0);
        for q = names
            if isKey(by,q{1})
                z = [z by(q{1})];
            end
        end
        z = reshape(unique(z),1,[]);
        if isempty(z)
            W = add(W, title_, 'reaction', S);
        end
        % alternative enzymes: one interaction each
        for i = z
            W = add(W, title_, 'reaction', [S; member('agent', i)]);
        end
    end
    order = {'phosphorylation','dephosphorylation','ubiquitination','methylation', ...
        'glycosylation','inhibition','repression','activation','expression', ...
        'binding/association','dissociation','indirect effect','state change', ...
        'missing interaction'};
    for r = find(strcmp(X.Tag,'relation'))'
        a = X.Attr{r};
        s = po_attr(a,'entry1');
        d = po_attr(a,'entry2');
        t = po_attr(a,'type');
        if ~isKey(at,s) || ~isKey(at,d) || strcmp(t,'maplink') ...
            || (strcmp(t,'ECrel') && ~isempty(react))
            continue;
        end
        s = at(s);
        d = at(d);
        if ~ok(s) || ~ok(d)
            continue;
        end
        q = arrayfun(@(j) po_attr(X.Attr{j},'name'), kids(C,r,'subtype'), 'UniformOutput', false);
        k = find(ismember(order, q), 1);
        kind = 'interaction';
        if ~isempty(k)
            kind = order{k};
        end
        if strcmp(kind,'repression')
            kind = 'expression';
        end
        role = 'agent';
        if any(ismember({'inhibition','repression'}, q))
            role = 'inhibitor';
        end
        f = member('input', d);
        if strcmp(t,'GErel') || strcmp(kind,'expression')
            f = {'input','dna','dna','','','',''};
        end
        W = add(W, title_, kind, [f; member('output', d); member(role, s)]);
    end
    if W == 0
        error('No reaction or relation was found in this KGML file.');
    end
    R = finish();
end

function k = kids(C, p, tag)
    % Child elements with this tag, in document order.
    k = C.Order(C.First(p):C.Last(p));
    k = reshape(k(strcmp(C.Tag(k), tag)), 1, []);
end

function k = ok_type(E, type_)
    k = ~cellfun('isempty', E(:,1)) & ~strcmp(type_, 'compound');
end

function w = words(t)
    w = regexp(strtrim(t), '\s+', 'split');
    w = w(~cellfun('isempty', w));
    if isempty(w)
        w = cell(1,0);
    end
end

% --------------------------------------------------------------- BioPAX Level 3
function [R, info] = biopax(file, entrez_of, max_sub, info, shown, own)
    % Conversion: left -> input, right -> output.  Catalysis, Control, Modulation and
    % TemplateReactionRegulation: controller -> agent, or inhibitor if the controlType
    % starts with INHIBITION.
    %   Alternative enzymes give one interaction each.  A regulator that is no enzyme is a
    %   further agent of these interactions; without any enzyme, every regulator gives one.
    %   A complex needs all its parts, a family (memberPhysicalEntity) is a list of
    %   alternatives.  Genes: Entrez Gene ID from the file, otherwise from the symbol.
    %   Reactome: only pathways with reactions of their own and at most max_sub pathways
    %   inside, counted at all levels (Inf: all pathways).
    % Elements alternate: object, property, object ...
    X = po_xml(file, {'comment','PublicationXref','PathwayStep','pathwayOrder', ...
        'Stoichiometry','participantStoichiometry','componentStoichiometry','SequenceSite', ...
        'SequenceInterval','sequenceIntervalBegin','sequenceIntervalEnd'});
    n = numel(X.Tag);
    obj = mod(X.Depth,2) == 0;
    B = struct();
    no = zeros(n,1);
    B.Base = po_attr(X.Attr{1}, 'xml:base');
    w = find(obj);
    q = cell(numel(w),1);
    for k = 1:numel(w)
        a = X.Attr{w(k)};
        t = po_attr(a, '\w+:about');
        if isempty(t)
            t = po_attr(a, '\w+:ID');
        end
        t = regexprep(t, '^#+', '');
        if isempty(t)
            t = sprintf('_%d', w(k));
        end
        q{k} = t;
    end
    [g, f] = po_firstrank(q);
    no(w) = g;
    id = q(f);
    B.Type = X.Tag(w(f));
    B.Map = containers.Map(id, num2cell((1:numel(id))'), 'UniformValues', false);
    B.Id = id;
    p = find(~obj & X.Depth > 1 & ~strcmp(X.Tag,'comment'));
    v = cell(numel(p),1);
    who = zeros(numel(p),1);
    has = false(n,1);
    has(X.Parent(obj & X.Depth > 2)) = true;
    for k = 1:numel(p)
        i = p(k);
        who(k) = no(X.Parent(i));
        q = '';
        if any(X.Attr{i} == '#') || ~isempty(strfind(X.Attr{i}, ':resource'))
            q = po_attr(X.Attr{i}, '\w+:resource');
        end  %#ok<STREMP>
        if ~isempty(q)
            v{k} = regexprep(q, '^#+', '');
        elseif has(i)
            v{k} = '';
        else
            v{k} = X.Text{i};
        end
    end
    c = find(obj & X.Depth > 2);
    % nested objects count as values of their property
    who = [who; no(X.Parent(X.Parent(c)))];
    nm = [X.Tag(p); X.Tag(X.Parent(c))];
    v = [v; id(no(c))];
    pos = [p; c];
    k = ~cellfun('isempty', v);
    who = who(k);
    nm = nm(k);
    v = v(k);
    pos = pos(k);
    clear X
    [q, o] = sortrows([who pos]);
    who = q(:,1);
    B.Name = nm(o);
    B.Val = v(o);
    m = numel(id);
    B.First = ones(m,1);
    B.Last = zeros(m,1);
    [u, a] = unique(who, 'first');
    [u, b] = unique(who, 'last');
    B.First(u) = a;
    B.Last(u) = b;
    memo('start', 0, m);
    B.Entrez = entrez_of;
    B.Own = own;
    B.Ctl = cell(m,1);
    T = types();
    [B.IsMol, q] = ismember(B.Type, T(:,1));
    k = find(B.IsMol)';
    t = cell(1,numel(k));
    g = t;
    for j = 1:numel(k)
        q = genes(B,k(j),0);
        if ~isempty(q)
            t{j} = [val(B,k(j),'displayName') val(B,k(j),'name')];
            g{j} = repmat({q}, 1, numel(t{j}));
        end
    end
    t = [t{:}];
    g = [g{:}];
    [t, i] = unique(t, 'first');
    B.ByName = containers.Map('KeyType','char','ValueType','any');
    if ~isempty(t)
        B.ByName = containers.Map(t, g(i), 'UniformValues', false);
    end
    for i = 1:m
        if isempty(val(B,i,'controlled')) || isempty(val(B,i,'controller'))
            continue;
        end
        for c = refs(B,i,'controlled')
            B.Ctl{c}(end+1) = i;
        end
    end
    conv = {'BiochemicalReaction','reaction'; 'ComplexAssembly','binding'; 'Transport', ...
        'translocation'; 'TransportWithBiochemicalReaction','translocation'; 'Degradation', ...
        'degradation'; 'Conversion','conversion'; 'TemplateReaction','expression'};
    [B.Conv, B.Kind] = ismember(B.Type, conv(:,1));
    P = zeros(1,0);
    plan = {};
    src = {};
    used = false(m,1);
    % Reactome: the pathways of the sections Disease and Drug ADME are not used
    up = cell(m,1);
    for k = find(strcmp(B.Type,'Pathway'))'
        for c = refs(B, k, 'pathwayComponent')
            if strcmp(B.Type{c},'Pathway')
                up{c}(end+1) = k;
            end
        end
    end
    out = false(m,1);
    for k = find(strcmp(B.Type,'Pathway'))'
        if any(strcmp(name(B,k), {'Disease','Drug ADME'})) && strcmp(source(B,k),'REACTOME')
            out([k below(B, k, zeros(1,0))]) = true;
        end
    end
    for k = find(strcmp(B.Type,'Pathway'))'
        in = below(B, k, zeros(1,0));
        in = in(in ~= k);
        own = steps(B, k);
        s = own;
        for j = in
            s = [s steps(B,j)];  %#ok<AGROW>
        end
        [q, j] = unique(s, 'first');  %#ok<ASGLU>
        s = s(sort(j));
        used(s) = true;
        w = source(B, k);
        if out(k)
            info.Section = info.Section+1;
            continue;
        end
        if isempty(s) || (~isempty(strfind(w,'REACTOME')) && isfinite(max_sub) && isempty(own))
            info.NoReaction = info.NoReaction+1;
            continue;
        end  %#ok<STREMP>
        if ~isempty(strfind(w,'REACTOME')) && numel(in) > max_sub
            info.TooMany = info.TooMany+1;
            continue;
        end  %#ok<STREMP>
        P(end+1) = k;  %#ok<AGROW>
        plan{end+1} = s;
        src{end+1} = w;
    end
    rest = find(B.Conv & ~used)';
    if ~isempty(rest) && ~any(used)
        P = 0;
        plan = {rest};
        src = {'BIOPAX'};
    end
    rows('start');
    W = 0;
    taken = containers.Map('KeyType','char','ValueType','double');
    for k = 1:numel(P)
        if P(k) > 0
            t = name(B, P(k));
        else
            [q, a, b] = fileparts(shown);  %#ok<ASGLU>
            t = regexprep([a b], '\.(owl|xml|rdf)(\.gz)?$', '', 'ignorecase');
        end
        a = [t '(' src{k} ')'];
        if isKey(taken,a)
            taken(a) = taken(a)+1;
            j = find(a == '(', 1, 'last');
            t = sprintf('%s [%d]%s', a(1:j-1), taken(a), a(j:end));
        else
            taken(a) = 1;
            t = a;
        end
        if P(k) > 0
            r = '';
            for x = refs(B,P(k),'xref')
                v = val(B,x,'id');
                v = v(~cellfun('isempty', regexp(v, '^R-[A-Z]{3}-\d+$', 'once')));
                if ~isempty(v)
                    r = v{1};
                    break;
                end
            end
            info.Ids(end+1,:) = {t, r};
            q = tops_(up, P(k), zeros(1,0));
            q = unique(arrayfun(@(x) name(B,x), q, 'UniformOutput', false));
            info.Tops(end+1,:) = {t, q(~ismember(q, {'Disease','Drug ADME'}))};
        end
        for c = plan{k}
            d = conv{B.Kind(c),2};
            if strcmp(src{k},'REACTOME')
                d = name(B,c);
            end
            W = one(B, W, t, d, c, ~isempty(strfind(src{k},'KEGG')));
        end  %#ok<STREMP>
    end
    if W == 0
        t = '.';
        if info.NoReaction+info.TooMany+info.Section > 0
            t = ' that fits the Reactome rule.';
        end
        error('No pathway with input and output molecules was found in this BioPAX file%s', t);
    end
    R = finish();
end

function t = tops_(up, p, seen)
    % The pathways at the top of the hierarchy above p (or p itself).
    q = up{p}(~ismember(up{p}, seen));
    if isempty(q)
        t = p;
        return;
    end
    t = zeros(1,0);
    for k = q
        t = [t tops_(up, k, [seen p])];  %#ok<AGROW>
    end
end

function T = types()
    T = {'Protein','protein'; 'Complex','complex'; 'SmallMolecule','compound'; 'Dna', ...
        'dna'; 'DnaRegion','dna'; 'Rna','rna'; 'RnaRegion','rna'; 'PhysicalEntity','protein'};
end

function t = source(B, p)
    % Database of a pathway, as in the names of the original database.
    t = '';
    d = refs(B, p, 'dataSource');
    if ~isempty(d)
        t = upper(regexprep(name(B,d(1)), '[^A-Za-z0-9 /_-]', ''));
    end
    if ~isempty(strfind(B.Base,'pid.nci')) ...
        || ~isempty(strfind(t,'PATHWAY INTERACTION DATABASE')) || strcmp(t,'PID')
        t = 'NCI/NATURE';  %#ok<*STREMP>
    elseif strncmp(t,'KEGG',4)
        t = 'KEGG';
    elseif ~isempty(strfind(B.Base,'reactome'))
        t = 'REACTOME';
    else
        t = strtrim(t(1:min(end,20)));
        if isempty(t)
            t = 'BIOPAX';
        end
    end
end

function W = one(B, W, t, kind, c, kegg)
    % One conversion with its controllers.
    tr = strcmp(B.Type{c}, 'TemplateReaction');
    if tr
        a = refs(B,c,'template');
        b = refs(B,c,'product');
    else
        a = refs(B,c,'left');
        b = refs(B,c,'right');
    end
    left = strcmpi(strjoin(val(B,c,'conversionDirection'),' '), 'RIGHT-TO-LEFT');
    for q = B.Ctl{c}
        left = left || strcmpi(strjoin(val(B,q,'catalysisDirection'),' '), 'RIGHT-TO-LEFT');
    end
    if left
        [a, b] = deal(b, a);
    end
    In = members(B,'input',a);
    if isempty(In) && tr
        In = {'input','dna','dna','','','',''};
    end
    [M, neg, cat_] = controllers(B, c, kegg, 0);
    down = members(B, 'inhibitor', [M{neg}]);
    up = M(~neg & cat_);
    more = members(B, 'agent', [M{~neg & ~cat_}]);
    if isempty(up)
        up = M(~neg);
        more = cell(0,7);
    end
    if isempty(up)
        up = {zeros(1,0)};
    end
    out = members(B,'output',b);
    for k = 1:numel(up)
        W = add(W, t, kind, [In; members(B,'agent',up{k}); more; down; out]);
    end
end

function v = val(B, i, p)
    k = B.First(i):B.Last(i);
    v = reshape(B.Val(k(strcmp(B.Name(k), p))), 1, []);
end

function r = refs(B, i, p)
    % Objects named in property p.
    v = val(B,i,p);
    r = zeros(1,0);
    for k = 1:numel(v)
        if isKey(B.Map, v{k})
            r(end+1) = B.Map(v{k});  %#ok<AGROW>
            continue;
        end
        q = {regexprep(v{k},'^.*#',''), [B.Base '#' v{k}]};
        for j = 1:2
            if ~isempty(q{j}) && isKey(B.Map, q{j})
                r(end+1) = B.Map(q{j});  %#ok<AGROW>
                break;
            end
        end
    end
end

function t = name(B, i)
    for p = {'displayName','standardName','name'}
        v = val(B,i,p{1});
        if ~isempty(v)
            t = v{1};
            return;
        end
    end
    t = regexprep(B.Id{i}, '^.*[#/:]', '');
end

function [tf, v] = memo(what, i, v)
    % Genes and molecules that are already known.
    persistent G M a b
    switch what
        case 'start'
            G = cell(v,1);
            M = G;
            a = false(v,1);
            b = a;
            tf = true;
        case 'gene'
            if nargin > 2
                G{i} = v;
                a(i) = true;
                tf = true;
            else
                tf = a(i);
                v = G{i};
            end
        case 'molecule'
            if nargin > 2
                M{i} = v;
                b(i) = true;
                tf = true;
            else
                tf = b(i);
                v = M{i};
            end
    end
end

function g = genes(B, i, depth)
    % Gene structure of a molecule (PO_JOINGENES): its own gene, all parts of a complex,
    % any member of a family.
    [tf, g] = memo('gene', i);
    if tf
        return;
    end
    memo('gene', i, []);
    g = [];
    k = B.Type{i};
    if any(strcmp(k, {'SmallMolecule','Dna','DnaRegion'})) || depth > 20
        return;
    end
    c = refs(B,i,'component');
    L = cell(1,numel(c));
    for j = 1:numel(c)
        L{j} = genes(B,c(j),depth+1);
    end
    g = po_joingenes('and', L);
    if isempty(g)
        c = refs(B,i,'memberPhysicalEntity');
        L = cell(1,numel(c));
        for j = 1:numel(c)
            L{j} = genes(B,c(j),depth+1);
        end
        g = po_joingenes('or', L);
    end
    if isempty(g) && ~strcmp(k, 'Complex')
        n = [val(B,i,'displayName') val(B,i,'name')];
        for r = refs(B,i,'entityReference')
            own = reference(B, r, n);
            c = refs(B,r,'memberEntityReference');
            L = cell(1,0);
            if isempty(own) || strncmp(own{2}{1},'NOID:',5)
                for j = 1:numel(c)
                    L{j} = reference(B, c(j), {});
                end
                g = po_joingenes('or', L);
            end
            if isempty(g)
                g = own;
            end
            if ~isempty(g)
                break;
            end
        end
        if isempty(g) && any(strcmp(k, {'Rna','RnaRegion'}))
            g = by_symbol(B, n);
        end
    end
    memo('gene', i, g);
end

function g = reference(B, r, names)
    % Gene ID of a reference.
    protein = ~isempty(strfind(lower(B.Id{r}), 'uniprot'));
    g = [];
    for x = refs(B,r,'xref')
        db = lower(strjoin(val(B,x,'db'),' '));
        k = strjoin(val(B,x,'id'),' ');
        protein = protein || ~isempty(strfind(db,'uniprot'));
        if ~isempty(regexp(db, 'entrez|ncbi gene|geneid', 'once')) ...
            && ~isempty(regexp(k, '^\d+$', 'once'))
            if isempty(g)
                g = {'id',{['LL:' k]}};
            end
        elseif ~isempty(strfind(db,'hgnc symbol')) && isKey(B.Entrez, upper(k))
            if isempty(g)
                g = {'id',{['LL:' B.Entrez(upper(k))]}};
            end
        end
    end
    n = [val(B,r,'displayName') val(B,r,'standardName') val(B,r,'name') names];
    if isempty(g) && own_species(B,r)
        g = by_symbol(B, n);
    end
    if isempty(g) && (protein || (~isempty(n) && strncmp(n{1},'NOID:',5)))
        t = '';
        if ~isempty(n)
            t = regexprep(regexprep(n{1}, coded(), ''), '^NOID:', '');
        end
        t = regexprep(regexprep(t, '[^A-Za-z0-9]+', '_'), '^_+|_+$', '');
        if isempty(t)
            t = 'protein';
        end
        g = {'id',{['NOID:' t]}};
    end
end

function p = coded()
    % Start of a name such as 'UniProt:Q13158 FADD'.
    p = '^(UniProt|ENSEMBL|NCBI RefSeq|EMBL|miRBase):\S+\s+';
end

function o = organism(species)
    % Name in lower case and taxonomy number.
    T = {'human','homo sapiens','9606'; 'mouse','mus musculus','10090'; 'rat', ...
        'rattus norvegicus','10116'};
    o = T(strcmp(T(:,1), species), 2:3);
end

function tf = own_species(B, r)
    % Gene symbols are used only for molecules of the species, not e.g. of a virus.
    o = refs(B,r,'organism');
    tf = isempty(o);
    for q = o
        for x = [q refs(B,q,'xref')]
            if any(strcmp(B.Own{2}, val(B,x,'id'))) ...
                || ~isempty(strfind(lower(name(B,x)), B.Own{1}))
                tf = true;
                return;
            end
        end
    end
end

function g = by_symbol(B, names)
    % Reactome puts the present symbol after the accession; the names that follow are old
    % ones, which can be the present symbol of another gene.
    g = [];
    use = names;
    k = find(~cellfun('isempty', regexp(names, coded(), 'once')), 1);
    if ~isempty(k)
        use = names(k);
    end
    % proteins that are made by several identical genes, e.g. histone H4: all of these genes
    % are names of the protein in the file, and they are used as a gene family
    same = '^(H2AC|H2BC|H3C|H3-3|H4C|HBA|CGB|GSTT2|USP17L|NXF2|OR4F|OR2A)\d*[A-Z]?$';
    for n = use
        for x = {regexprep(n{1}, coded(), ''), n{1}}
            t = upper(strtrim(regexprep(x{1}, '\s+(pre-mRNA|mRNA|gene|RNA)$', '')));
            if isempty(t) || ~isKey(B.Entrez, t)
                continue;
            end
            a = {t};
            if ~isempty(regexp(t, same, 'once'))
                y = upper(names);
                a = [a y(~cellfun('isempty', regexp(y, same, 'once')))];
                a = a(cellfun(@(q) isKey(B.Entrez,q), a));
            end
            g = po_joingenes('or', cellfun(@(q) {'id',{['LL:' B.Entrez(q)]}}, a, ...
                'UniformOutput', false));
            return;
        end
    end
end

function tf = silent(B, i, depth)
    % No gene can be expected: small molecules, DNA, polymers, and complexes of these.
    k = B.Type{i};
    tf = any(strcmp(k, {'SmallMolecule','Dna','DnaRegion'}));
    if tf
        return;
    end
    q = [refs(B,i,'component') refs(B,i,'memberPhysicalEntity')];
    tf = (strcmp(k,'PhysicalEntity') || ~isempty(q)) && depth < 20;
    for c = q
        if ~tf
            return;
        end
        tf = silent(B,c,depth+1);
    end
end

function M = members(B, role, ix)
    M = cell(0,7);
    for i = ix
        [tf, m] = memo('molecule', i);
        if ~tf
            m = member(B, i);
            memo('molecule', i, m);
        end
        M(end+1,:) = [{role} m];  %#ok<AGROW>
    end
end

function m = member(B, i)
    % Type, name, genes, state, modification and location of a molecule.
    T = types();
    k = find(strcmp(T(:,1), B.Type{i}));
    t = 'protein';
    if ~isempty(k)
        t = T{k,2};
    end
    g = genes(B,i,0);
    s = isempty(g) && silent(B,i,0);
    % e.g. a PID complex whose parts are listed elsewhere under the same name
    if isempty(g) && ~s
        for n = [val(B,i,'displayName') val(B,i,'name')]
            if isKey(B.ByName, n{1})
                g = B.ByName(n{1});
                break;
            end
        end
    end
    if s && ~strcmp(t,'dna') && isempty(g)
        t = 'compound';
    elseif strcmp(B.Type{i},'PhysicalEntity') && ~isempty(g) && strcmp(g{1},'and')
        t = 'complex';
    end
    lo = '';
    for q = refs(B,i,'cellularLocation')
        v = val(B,q,'term');
        if ~isempty(v)
            lo = v{1};
            break;
        end
    end
    mo = {};
    for f = refs(B,i,'feature')
        for q = refs(B,f,'modificationType')
            v = val(B,q,'term');
            mo = [mo v(1:min(1,end))];  %#ok<AGROW>
        end
    end
    if isempty(mo)
        mo = '';
    else
        mo = strjoin(unique(mo), ', ');
    end
    l = '';
    if ~any(strcmp(t,{'compound','dna'}))
        l = po_joingenes(g);
    end
    m = {t, name(B,i), l, '', mo, lo};
end

function [M, neg, enz] = controllers(B, i, kegg, depth)
    % One entry per control: controllers, inhibits, is an enzyme (Catalysis).  Controllers
    % of one control are all needed; in files made from KEGG they are alternatives.
    M = {};
    neg = false(1,0);
    enz = neg;
    if depth >= 4
        return;
    end
    for c = B.Ctl{i}
        q = refs(B,c,'controller');
        q = q(B.IsMol(q));
        q = reshape(q,1,[]);
        if kegg
            L = num2cell(q);
        elseif isempty(q)
            L = {};
        else
            L = {q};
        end
        M = [M L];  %#ok<AGROW>
        neg = [neg repmat(strncmpi(strjoin(val(B,c,'controlType'),' '), 'INHIBITION', 10), 1, ...
            numel(L))];
        enz = [enz repmat(strcmp(B.Type{c},'Catalysis'), 1, numel(L))];  %#ok<AGROW>
        [a, b, d] = controllers(B,c,kegg,depth+1);
        M = [M a];  %#ok<AGROW>
        neg = [neg b];  %#ok<AGROW>
        enz = [enz d];  %#ok<AGROW>
    end
end

function s = steps(B, p)
    % Reactions of the pathway itself.
    s = zeros(1,0);
    for c = refs(B,p,'pathwayComponent')
        if B.Conv(c)
            s(end+1) = c;  %#ok<AGROW>
        elseif ~strcmp(B.Type{c},'Pathway')
            q = refs(B,c,'controlled');
            s = [s q(B.Conv(q))];  %#ok<AGROW>
        end
    end
end

function s = below(B, p, s)
    % All pathways inside a pathway, at any depth.
    for c = refs(B,p,'pathwayComponent')
        if strcmp(B.Type{c},'Pathway') && ~any(s == c)
            s = below(B, c, [s c]);
        end
    end
end
