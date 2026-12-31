function r = po_project(action, S, file)
%PO_PROJECT  Project file: everything of one analysis in a single file.
%   f = po_project('save', S, file)   write the session to one file (.mat)
%   S = po_project('load', S, file)   continue a saved analysis; nothing is calculated again
%   T = po_project('contents', S)     {section, data, state, details}: what is in memory, what
%                                     can be calculated now, what is missing first
%   The file holds the inputs (count matrix as it was read, sample metadata, gene annotation,
%   pathway annotation), all results in memory, the settings, the seed and the
%   record of the steps.  It is a MATLAB data file of version 7; the Python version of the
%   program reads and writes the same file.  Matrices are ordinary numeric variables.  A list
%   of texts is stored as UTF-8 bytes (uint8) in which every entry ends with a line feed;
%   tables of text have tabs between the columns.  'settings' is such a table: name, value.
%   Positions are counted from 1.  A variable that is missing means: not in memory.
    switch action
        case 'save'
            r = save_(S, file);
        case 'load'
            r = load_(S, file);
        case 'contents'
            r = contents(S);
    end
end

% ------------------------------------------------------------------- variables
function b = pack(c)
    c = clean(c);
    if isempty(c)
        b = zeros(1,0,'uint8');
        return;
    end
    q = [reshape(c,1,[]); repmat({sprintf('\n')},1,numel(c))];
    b = reshape(uint8(unicode2native([q{:}], 'UTF-8')),1,[]);
end

function c = clean(c)
    % One line per entry; numbers with all digits.
    if ischar(c)
        c = {c};
    end
    k = ~cellfun(@ischar, c);
    c(k) = cellfun(@number, c(k), 'UniformOutput', false);
    k = ~cellfun('isempty', regexp(c, '[\r\n]', 'once'));
    c(k) = regexprep(c(k), '\r?\n|\r', ' ');
end

function s = number(x)
    s = '';
    if ~isempty(x)
        s = sprintf('%.17g', double(x));
    end
end

function b = pack_table(T)
    % A cell array as lines with tabs.
    if isempty(T)
        b = pack({});
        return;
    end
    T = clean(T);
    [m, n] = size(T);
    q = cell(2*n,m);
    q(1:2:end,:) = T';
    q(2:2:end,:) = {sprintf('\t')};
    q(end,:) = {sprintf('\n')};
    b = reshape(uint8(unicode2native([q{:}], 'UTF-8')),1,[]);
end

function c = unpack(V, name)
    c = cell(0,1);
    if ~isfield(V,name) || isempty(V.(name))
        return;
    end
    t = native2unicode(reshape(uint8(V.(name)),1,[]), 'UTF-8');
    c = regexp(t, '\n', 'split');
    c = reshape(c(1:end-1),[],1);
    c(cellfun('isempty',c)) = {''};
end

function T = unpack_table(V, name, n)
    T = cell(0,n);
    if isfield(V,name) && ~isempty(V.(name))
        T = po_readcells(V.(name), n);
        T(cellfun('isempty',T)) = {''};
    end
end

function v = get_(K, name, other)
    v = '';
    if nargin > 2
        v = other;
    end
    i = find(strcmp(K(:,1), name), 1);
    if ~isempty(i)
        v = K{i,2};
    end
end

function v = value(K, name)
    v = str2double(get_(K, name));
end

function X = matrix(V, name, m)
    X = double(V.(name));
    if nargin > 2 && size(X,1) ~= m
        error('po:input', 'The project file is damaged: %s has %d rows, not %d.', name, size(X,1), m);
    end
end

function c = row_(c)
    c = reshape(c,1,[]);
end

% ---------------------------------------------------------------------- saving
function f = save_(S, f)
    [d, b, e] = fileparts(f);
    if ~strcmpi(e,'.mat')
        f = fullfile(d, [b e '.mat']);
    end
    V = struct();
    K = {'format','PathOlogist project'; 'format_version',1; 'program', ...
        'PathOlogist 2026.19 (MATLAB)'; 'saved',datestr(now,'yyyy-mm-dd HH:MM:SS'); ...
        'seed',S.Seed};  %#ok<TNOW1,DATST>
    [V, K] = put_input(V, K, S);
    [V, K] = put_metadata(V, K, S);
    [V, K] = put_pathways(V, K, S.Db);
    [V, K] = put_batch(V, K, S.Batch);
    [V, K] = put_expression(V, K, S);
    [V, K] = put_scores(V, K, S);
    [V, K] = put_deg(V, K, S.Deg);
    [V, K] = put_gsea(V, K, S);
    V = put_tests(V, S.Results);
    [V, K] = put_kept(V, K, S);
    for n = fieldnames(V)'
        x = V.(n{1});
        q = whos('x');
        if q.bytes > 2^31-1024
            error('po:input', '%s is too large for one project file (%.1f GB; the limit is 2.1 GB per table). Save the results of the sections instead.', ...
                n{1}, q.bytes/1e9);
        end
    end
    old = po_output('notes');
    po_output('log', ['project saved: ' f]);
    V.log = pack(po_output('notes'));
    V.settings = pack_table(K);
    % an existing file is replaced only when the new one is complete
    t = [f '.part'];
    try
        save(t, '-struct', 'V', '-v7');
        [ok, m] = movefile(t, f, 'f');
        if ~ok
            error('po:input', 'The file could not be written: %s', m);
        end
    catch ME
        po_output('notes', old);
        if exist(t,'file')
            delete(t);
        end
        rethrow(ME);
    end
    po_output('saved');
end

function [V, K] = put_input(V, K, S)
    F = S.File;
    if ~isempty(F.X)
        V.input_values = F.X;
        V.input_rows = pack(F.Rows);
        if ~isempty(F.Symbols)
            V.input_symbols_given = pack(F.Symbols);
        end
        V.input_entrez = pack(F.Entrez);
        V.input_symbols = pack(F.Names);
        V.input_annotation = pack_table(F.Annot);
        V.input_used = uint8(F.Used(:));
        t = {'udp','counts'};
        K(end+1,:) = {'input_type', t{1+~isempty(S.Y)}};
        K(end+1,:) = {'one_row_per_gene', strcmp(S.Heads{1},'Entrez_ID')};
        V.genes = pack(S.Rows);
        V.entrez = pack(S.Entrez);
        V.symbols = pack(S.Symbols);
        V.names_in_file = pack(S.InFile);
        V.links = pack_table(S.Links);
        V.samples = pack(S.Cols);
        K(end+1,:) = {'gene_ids', S.Kind};
    end
    K(end+1,:) = {'source', S.Source};
    K(end+1,:) = {'species', S.Species};
    K(end+1,:) = {'use_entrez', S.UseEntrez};
    V.remarks = pack(S.Remarks);
end

function [V, K] = put_metadata(V, K, S)
    M = S.Meta;
    if ~isempty(M.Names)
        V.metadata_columns = pack(M.Names);
        v = cellfun(@(x) reshape(x,[],1), M.Values, 'UniformOutput', false);
        V.metadata_values = pack(vertcat(v{:}));
    end
    for f = fieldnames(S.Role)'
        K(end+1,:) = {['role.' f{1}], S.Role.(f{1})};  %#ok<AGROW>
    end
    n = {'Label','label'; 'Class','condition'; 'Value','value'; 'Survival','survival'; ...
        'Censor','censor'};
    for i = 1:5
        x = S.Smp.(n{i,1});
        if isempty(x)
            continue;
        end
        if i < 3
            V.(['sample_' n{i,2}]) = pack(x);
        else
            V.(['sample_' n{i,2}]) = x(:);
        end
    end
    w = S.MetaWait;
    if ~isempty(w)
        V.metadata_file = pack_table(w.Cells);
        K(end+1,:) = {'metadata_file', w.File};
        K(end+1,:) = {'metadata_condition', w.Condition};
    end
    K(end+1,:) = {'batch_column', S.BatchCol};
end

function [V, K] = put_pathways(V, K, D)
    T = D.DB;
    T(:,2) = num_text(D.PwNum);
    T(:,5) = num_text(D.MolNum);
    V.pathway_table = pack_table(T);
    V.pathway_list = pack_table([D.Names(:) num_text(D.Nums)]);
    V.pathway_own = pack_table([D.Own(:) num_text(D.OwnNums)]);
    V.pathway_own_categories = pack_table(D.Cats);
    V.pathway_files = pack(D.Files);
    V.pathway_formats = pack_table(D.Formats);
    V.pathway_skipped = pack_table([D.Formats(1:size(D.Skipped,1),1) num2cell(D.Skipped)]);
    n = {'source','Source'; 'species','Species'; 'label','Label'; 'no_id','NoId'; ...
        'repaired','Repaired'; 'built_in','BuiltIn'};
    for i = 1:6
        K(end+1,:) = {['pathways.' n{i,1}], D.(n{i,2})};  %#ok<AGROW>
    end
    x = D.MaxSub;
    if ~isfinite(x)
        x = '';
    end
    K(end+1,:) = {'pathways.max_sub', x};
end

function c = num_text(x)
    c = arrayfun(@(v) sprintf('%d',v), x(:), 'UniformOutput', false);
end

function [V, K] = put_batch(V, K, B)
    if isempty(B)
        return;
    end
    V.batch_counts = B.Counts;
    V.batch_factor = B.Factor;
    V.batch_second = B.Second;
    V.batch_levels = pack(B.Levels);
    V.batch_of_sample = pack(B.Batch);
    V.batch_condition = pack(B.Condition);
    V.batch_names = pack(B.Names);
    V.batch_share = B.Share;
    K = [K; {'batch.method',B.Method; 'batch.column',B.Column; 'batch.corrected',B.Corrected; ...
        'batch.unchanged',B.Unchanged}];
    [V, K] = put_qc(V, K, B.Before, 'before_');
    [V, K] = put_qc(V, K, B.After, 'after_');
end

function [V, K] = put_qc(V, K, Q, p)
    V.([p 'similarity']) = Q.Similarity;
    V.([p 'scores']) = Q.Scores;
    V.([p 'share']) = Q.Share(:);
    V.([p 'genes']) = Q.Genes(:);
    V.([p 'measures']) = Q.Table;
    V.([p 'measure_names']) = pack(Q.TableCols);
    V.([p 'flags']) = pack(Q.Flags);
    V.([p 'links']) = pack_table(Q.Links);
    K = [K; {[p 'how'],Q.How; [p 'top'],Q.Top; [p 'scale'],Q.Scale}];
end

function [V, K] = put_expression(V, K, S)
    N = S.Norm;
    if ~isempty(N)
        V.expression = N.Expression;
        V.voom_log2cpm = N.LogCPM;
        V.library_size = N.Library(:);
        V.tmm_factor = N.Factors(:);
        K(end+1,:) = {'offset', N.Offset};
    end
    if ~isempty(S.Genes)
        G = S.Genes;
        V.gene_analysis_rows = G.Rows(:);
        K = [K; {'gene_filter.low',G.Low; 'gene_filter.samples',G.Size; 'gene_filter.rule',G.Rule}];
    end
    if ~isempty(S.U)
        V.udp = S.U;
        c = S.Cfg;
        K = [K; {'udp_from_file',~kept('udp'); 'udp.max_overlap',c.MaxOverlap; ...
            'udp.min_size',c.MinSize; 'udp.size_unit',c.SizeUnit; 'udp.random_starts',c.RandomStarts; ...
            'udp.single_cutoff',c.SingleCutoff; 'udp.seed',c.Seed}];
    end
    if ~isempty(S.Fits)
        for f = fieldnames(S.Fits)'
            V.(['fit_' lower(f{1})]) = S.Fits.(f{1});
        end
    end
    if ~isempty(S.Qc)
        [V, K] = put_qc(V, K, S.Qc, 'qc_');
        w = S.QcView;
        if ~isempty(w.Groups)
            V.qc_groups = pack(w.Groups);
            K(end+1,:) = {'qc_by', w.By};
        end
        if ~isempty(w.Names)
            V.qc_names = pack(w.Names);
        end
    end
end

function tf = kept(key)
    r = po_output('list');
    tf = any(strcmp({r.Key}, key));
end

function [V, K] = put_scores(V, K, S)
    if isempty(S.Names)
        return;
    end
    V.pathway_names = pack(S.Names);
    V.score_samples = pack(S.MCols);
    K(end+1,:) = {'scores_from_file', S.FromFile};
    if ~isempty(S.A)
        V.activity = S.A;
    end
    if ~isempty(S.C)
        V.consistency = S.C;
    end
    R = S.R;
    if ~isempty(R)
        V.coverage = R.Coverage;
        V.interactions = pack_table(R.Labels);
        V.interaction_activity = R.IntActivity;
        V.interaction_consistency = R.IntConsistency;
    end
end

function [V, K] = put_deg(V, K, D)
    if isempty(D)
        return;
    end
    V.deg_rows = D.Rows(:);
    V.deg_columns = pack(D.Cols);
    V.deg_table = D.Values;
    V.deg_values = D.E;
    V.deg_group = D.Group(:);
    V.deg_group_names = pack(D.Names2);
    V.deg_samples = pack(D.Samples);
    n = {'x','X'; 'y','Y'; 'line_x','LineX'; 'line_y','LineY'};
    for i = 1:4
        V.(['deg_trend_' n{i,1}]) = reshape(D.Trend.(n{i,2}),[],1);
    end
    z = {'as limma','kept at 0'};
    K = [K; {'deg.genes_tested',size(D.Values,1); 'deg.genes_filtered',D.Filtered; ...
        'deg.df_prior',D.DfPrior; 'deg.s2_prior',D.S2Prior; 'deg.span',D.Trend.Span; ...
        'deg.zeros',z{1+D.KeepZero}; 'deg.batch',D.Batch; 'deg.lfc',D.Lfc; 'deg.fdr',D.Fdr}];
end

function [V, K] = put_gsea(V, K, S)
    G = S.Gsea;
    if isempty(G)
        return;
    end
    V.gsea_names = pack(G.Names);
    V.gsea_columns = pack(G.Cols);
    V.gsea_table = G.Values;
    V.gsea_leading = pack(G.Leading);
    n = {'core','Core'; 'members','Members'};
    for i = 1:2
        x = cellfun(@(q) q(:), G.(n{i,2}), 'UniformOutput', false);
        V.(['gsea_' n{i,1}]) = vertcat(x{:});
        V.(['gsea_' n{i,1} '_size']) = cellfun('prodofsize', x(:));
    end
    V.gsea_statistic = G.Stats(:);
    V.gsea_genes = pack(G.Genes);
    V.gsea_symbols = pack(G.Symbols);
    K = [K; {'gsea.compared',G.Compared; 'gsea.not_estimable',G.NotEstimable}];
    for f = fieldnames(S.Dots)'
        d = S.Dots.(f{1});
        K(end+1,:) = {['dotplot.' f{1}], sprintf('%d %s', d.Top, d.By)};  %#ok<AGROW>
    end
end

function V = put_tests(V, T)
    for f = fieldnames(T)'
        R = T.(f{1});
        p = sprintf('test_pathway_%s_', R.Test);
        L = cell(numel(R.Names),1);
        L(R.Order) = R.Names;
        V.([p 'labels']) = pack(L);
        V.([p 'order']) = R.Order(:);
        V.([p 'columns']) = pack(R.Cols);
        V.([p 'table']) = R.Values;
        V.([p 'samples']) = pack(R.Samples);
        switch R.Test
            case 'binary'
                V.([p 'group']) = R.Group(:);
                V.([p 'group_names']) = pack(R.GroupNames);
            case 'correlation'
                V.([p 'values']) = R.Value(:);
            case 'survival'
                V.([p 'time']) = R.Time(:);
                V.([p 'censor']) = R.Censor(:);
                G = zeros(numel(R.Group), numel(R.Time));
                for i = find(~cellfun('isempty', R.Group(:)))'
                    G(i,:) = R.Group{i};
                end
                V.([p 'groups']) = G;
        end
        if isfield(R,'States')
            for s = fieldnames(R.States)'
                V.([p 'state_' lower(s{1})]) = double(R.States.(s{1}));
            end
        end
    end
end

function [V, K] = put_kept(V, K, S)
    for f = fieldnames(S.Heat)'
        k = f{1};
        H = S.Heat.(k);
        V.([k '_x']) = H.X;
        V.([k '_rows']) = pack(H.Rows);
        V.([k '_columns']) = pack(H.Cols);
        if ~isempty(H.Classes)
            V.([k '_groups']) = pack(H.Classes);
        end
        K = [K; {[k '.title'],H.Title; [k '.cluster'],H.Cluster; [k '.standardize'], ...
            H.Standardize}];  %#ok<AGROW>
        if isfield(H,'Limits')
            V.([k '_limits']) = H.Limits(:);
        end
        if isfield(H,'What')
            K(end+1,:) = {[k '.what'], H.What};  %#ok<AGROW>
        end
    end
    r = po_output('list');
    g = cell(0,2);
    n = 0;
    for i = 1:numel(r)
        q = r(i).Info;
        if isempty(q)
            continue;
        end
        if isfield(q,'Row')
            g(end+1,:) = {r(i).Key(6:end), q.Row};  %#ok<AGROW>
        elseif isfield(q,'Pathway')
            K = [K; {'calculation.pathway',q.Pathway; 'calculation.sample',q.Sample}];  %#ok<AGROW>
        elseif isfield(q,'Net')
            n = n+1;
            p = sprintf('network_%d', n);
            V.(p) = pack_table(q.Net.Rows);
            K = [K; {[p '.name'],q.Name; [p '.title'],q.Net.Title; [p '.sample'],q.Sample; ...
                [p '.scores'],~isempty(q.Net.Score)}];  %#ok<AGROW>
        end
    end
    if ~isempty(g)
        V.kept_genes = pack_table(g);
    end
end

% --------------------------------------------------------------------- loading
function S = load_(old, f)
    [d, b, e] = fileparts(f);  %#ok<ASGLU>
    n = [b e];
    if ~exist(f,'file')
        error('po:input', 'Cannot open file: %s', f);
    end
    try
        V = load(f, '-mat');
        K = unpack_table(V, 'settings', 2);
        ok = strcmp(get_(K,'format'), 'PathOlogist project');
    catch
        error('po:input', '%s is not a project file, or it is not complete.', n);
    end
    if ~ok
        error('po:input', '%s is not a project file of this program.', n);
    end
    if value(K,'format_version') > 1
        error('po:input', '%s was saved by a newer version (%s). Update the program.', n, ...
            get_(K,'program'));
    end
    try
        S = empty_(old);
        S.Seed = value(K,'seed');
        S.Db = get_pathways(V, K);
        S.Repair = S.Db.Repaired > 0;
        S = get_input(S, V, K);
        S = get_batch(S, V, K);
        S = get_expression(S, V, K);
        S = get_scores(S, V, K);
        S = get_metadata(S, V, K);
        S = get_deg(S, V, K);
        S = get_gsea(S, V, K);
        S = get_tests(S, V);
        S = get_heat(S, V, K);
    catch ME
        if strncmp(ME.identifier,'po:',3)
            rethrow(ME);
        end
        error('po:input', 'The project file is damaged (%s). Nothing was loaded.', ME.message);
    end
    % from here on the new project replaces what was in memory
    r = po_output('list');
    po_output('forget', {r.Key});
    po_setseed(S.Seed);
    register(S, V, K);
    po_output('notes', unpack(V,'log'));
    po_output('log', sprintf('project loaded: %s; saved=%s; saved_by=%s', f, get_(K,'saved'), ...
        get_(K,'program')));
    po_output('saved');
end

function S = empty_(S)
    % The fields of a session without data.
    n = struct('Y',[], 'Norm',[], 'X',[], 'Genes',[], 'U',[], 'Fits',[], 'Rows',{{}}, ...
        'Cols',{{}}, 'InFile',{{}}, 'Heads',{{'Gene','Symbol','Entrez_ID'}}, 'Third',{{}}, 'Annot',{cell(0,5)}, ...
        'Entrez',{{}}, 'Symbols',{{}}, 'Links',{cell(0,2)}, 'Kind','', 'Source','', ...
        'Remarks',{{}}, 'Role',struct(), 'MetaWait',[], 'Batch',[], 'BatchCol','', 'Qc',[], ...
        'QcView',[], 'Heat',struct(), 'A',[], 'C',[], 'R',[], 'Names',{{}}, 'MCols',{{}}, ...
        'FromFile',false, 'Results',struct(), 'Deg',[], 'DegShown',1, ...
        'Gsea',[], 'Dots',struct());
    n.File = struct('X',[], 'Rows',{{}}, 'Symbols',{{}}, 'Entrez',{{}}, 'Names',{{}}, 'Used',[], ...
        'Annot',{cell(0,5)});
    n.Smp = struct('Label',{{}}, 'Class',{{}}, 'Value',[], 'Survival',[], 'Censor',[]);
    n.Meta = struct('Names',{{}}, 'Values',{{}});
    n.Cfg = po_settings(0);
    for f = fieldnames(n)'
        S.(f{1}) = n.(f{1});
    end
end

function P = get_pathways(V, K)
    DB = unpack_table(V, 'pathway_table', 12);
    L = unpack_table(V, 'pathway_list', 2);
    O = unpack_table(V, 'pathway_own', 2);
    F = unpack_table(V, 'pathway_formats', 4);
    Q = unpack_table(V, 'pathway_skipped', 4);
    g = @(k) get_(K, ['pathways.' k]);
    F(:,3:4) = num2cell(str2double(F(:,3:4)));
    x = str2double(g('max_sub'));
    if isnan(x)
        x = Inf;
    end
    P = struct('Files',{row_(unpack(V,'pathway_files'))}, 'BuiltIn',strcmp(g('built_in'),'1'), ...
        'Formats',{F}, 'Skipped',str2double(Q(:,2:4)), 'Own',{O(:,1)}, 'OwnNums', ...
        str2double(O(:,2)), 'Label',g('label'), 'Source',g('source'), 'Old', ...
        strcmp(g('source'),'original'), 'MaxSub',x, 'Species',g('species'));
    P.Cats = unpack_table(V, 'pathway_own_categories', 2);
    P.Repaired = str2double(g('repaired'));
    P.NoId = str2double(g('no_id'));
    P.DB = DB;
    P.PwNum = str2double(DB(:,2));
    P.MolNum = str2double(DB(:,5));
    P.Names = L(:,1);
    P.Nums = str2double(L(:,2));
end

function S = get_input(S, V, K)
    S.Source = get_(K,'source');
    S.Species = get_(K,'species');
    S.UseEntrez = strcmp(get_(K,'use_entrez'),'1');
    r = row_(unpack(V,'remarks'));
    k = strncmp(r,'Entrez:',7) | cellfun('isempty', strfind(r,'Entrez Gene ID'));  %#ok<STRCL1>
    r(~k) = strcat({'Entrez: '}, r(~k));
    S.Remarks = r;
    if ~isfield(V,'input_values')
        return;
    end
    r = unpack(V,'input_rows');
    X = matrix(V, 'input_values', numel(r));
    S.Cols = row_(unpack(V,'samples'));
    if size(X,2) ~= numel(S.Cols)
        error('po:input', 'The project file is damaged: samples and values do not fit.');
    end
    used = V.input_used(:) > 0;
    y = unpack(V,'input_symbols_given');
    if isempty(y)
        y = {};
    end
    S.File = struct('X',X, 'Rows',{r}, 'Symbols',{y}, 'Entrez',{unpack(V,'input_entrez')}, ...
        'Names',{unpack(V,'input_symbols')}, 'Used',used);
    S.Rows = unpack(V,'genes');
    S.Entrez = unpack(V,'entrez');
    S.Symbols = unpack(V,'symbols');
    S.InFile = unpack(V,'names_in_file');
    S.Links = unpack_table(V,'links',2);
    S.Kind = get_(K,'gene_ids');
    S.Third = S.Entrez;
    % chromosome and description: not in projects of former versions
    if isfield(V,'input_annotation')
        S.File.Annot = unpack_table(V,'input_annotation',5);
    else
        s = S.Species;
        if isempty(s)
            s = S.Db.Species;
        end
        S.File.Annot = po_describe(r, S.File.Entrez, S.File.Names, '', s);
    end
    S.Annot = S.File.Annot;
    if strcmp(get_(K,'one_row_per_gene'),'1')
        S.Third = S.InFile;
        S.Heads = {'Entrez_ID','Symbol','Name_in_file'};
        X = X(used,:);
        S.Annot = S.Annot(used,:);
    end
    if strcmp(get_(K,'input_type'),'counts')
        S.Y = X;
    end
end

function S = get_metadata(S, V, K)
    c = S.MCols;
    if isempty(c)
        c = S.Cols;
    end
    n = numel(c);
    a = unpack(V,'metadata_columns');
    v = unpack(V,'metadata_values');
    if numel(v) ~= n*numel(a)
        error('po:input', 'The project file is damaged: samples and metadata do not fit.');
    end
    for j = 1:numel(a)
        S.Meta.Names{1,j} = a{j};
        S.Meta.Values{1,j} = v((j-1)*n+(1:n));
    end
    q = {'Label','label'; 'Class','condition'; 'Value','value'; 'Survival','survival'; ...
        'Censor','censor'};
    for i = 1:5
        k = ['sample_' q{i,2}];
        if isfield(V,k) && i < 3
            S.Smp.(q{i,1}) = unpack(V,k);
        elseif isfield(V,k)
            S.Smp.(q{i,1}) = double(V.(k)(:));
        end
        t = get_(K, ['role.' q{i,1}]);
        if ~isempty(t)
            S.Role.(q{i,1}) = t;
        end
    end
    S.BatchCol = get_(K,'batch_column');
    if isfield(V,'metadata_file')
        C = unpack_table(V,'metadata_file',[]);
        h = C(1,:);
        S.MetaWait = struct('File',get_(K,'metadata_file'), 'Cells',{C}, 'Columns', ...
            {h(~cellfun('isempty',h))}, 'Rows',size(C,1)-1, 'Condition', ...
            get_(K,'metadata_condition'));
    end
end

function Q = get_qc(V, K, p, cols)
    n = numel(cols);
    L = unpack_table(V, [p 'links'], 5);
    L(:,[2 4 5]) = num2cell(str2double(L(:,[2 4 5])));
    f = unpack(V, [p 'flags']);
    F = false(n,3);
    t = {'low library size','few genes found','low correlation'};
    for j = 1:3
        F(:,j) = ~cellfun('isempty', strfind(f, t{j}));
    end
    Q = struct('Similarity',matrix(V,[p 'similarity'],n), 'How',get_(K,[p 'how']), 'Scores', ...
        matrix(V,[p 'scores'],n), 'Share',double(V.([p 'share'])(:)), 'Genes', ...
        double(V.([p 'genes'])(:)), 'Top',value(K,[p 'top']), 'Scale', ...
        strcmp(get_(K,[p 'scale']),'1'), 'Cols',{row_(cols)}, 'Table', ...
        matrix(V,[p 'measures'],n), 'TableCols',{row_(unpack(V,[p 'measure_names']))}, ...
        'Flags',{f}, 'Low',F, 'Links',{L});
end

function S = get_batch(S, V, K)
    if ~isfield(V,'batch_counts')
        return;
    end
    m = numel(S.Rows);
    B = struct('Counts',matrix(V,'batch_counts',m), 'Factor',matrix(V,'batch_factor',m), ...
        'Second',matrix(V,'batch_second',m), 'Levels',{unpack(V,'batch_levels')}, 'Method', ...
        get_(K,'batch.method'), 'Column',get_(K,'batch.column'), 'Batch', ...
        {unpack(V,'batch_of_sample')}, 'Condition',{unpack(V,'batch_condition')}, 'Names', ...
        {row_(unpack(V,'batch_names'))}, 'Share',matrix(V,'batch_share'), 'Corrected', ...
        value(K,'batch.corrected'), 'Unchanged',value(K,'batch.unchanged'));
    if isempty(B.Condition)
        B.Condition = {};
    end
    B.Keep = ~isnan(B.Factor(:,1));
    B.Before = get_qc(V, K, 'before_', S.Cols);
    B.After = get_qc(V, K, 'after_', S.Cols);
    S.Batch = B;
end

function S = get_expression(S, V, K)
    m = numel(S.Rows);
    if isfield(V,'expression')
        Y = S.Y;
        if ~isempty(S.Batch)
            Y = S.Batch.Counts;
        end
        S.Norm = struct('Expression',matrix(V,'expression',m), 'LogCPM', ...
            matrix(V,'voom_log2cpm',m), 'Zero',Y == 0, 'Library', ...
            row_(double(V.library_size)), 'Factors',row_(double(V.tmm_factor)), 'Offset', ...
            value(K,'offset'));
        S.X = S.Norm.Expression;
    end
    if isfield(V,'gene_analysis_rows')
        k = double(V.gene_analysis_rows(:));
        S.Genes = struct('Rows',k, 'Norm',po_takegenes(S.Norm,k), 'Low', ...
            value(K,'gene_filter.low'), 'Size',value(K,'gene_filter.samples'), 'Rule', ...
            get_(K,'gene_filter.rule'));
    elseif isfield(V,'expression') && (isfield(V,'qc_scores') || isfield(V,'deg_table') ...
            || isfield(V,'test_gene_binary_table') || isfield(V,'heatmap_genes_x'))
        S.Remarks{end+1} = ['This project was made before version 2026.15, without the gene filter on normalized counts. ' ...
            'Its gene results were not loaded: press "Normalize, filter, transform" in the Gene analysis and run them again. The pathway results are complete.'];
    end
    if isfield(V,'udp')
        S.U = matrix(V,'udp',m);
        c = {'MaxOverlap','max_overlap'; 'MinSize','min_size'; 'RandomStarts', ...
            'random_starts'; 'SingleCutoff','single_cutoff'; 'Seed','seed'};
        for i = 1:5
            S.Cfg.(c{i,1}) = value(K, ['udp.' c{i,2}]);
        end
        S.Cfg.SizeUnit = get_(K,'udp.size_unit','percent');
        old = value(K,'udp.min_fraction');
        if ~isnan(old)
            % before the size was a setting: at least 3 samples and at least this share
            S.Cfg.MinSize = 100*old;
            if old*size(S.U,2) <= 3
                S.Cfg.MinSize = 3;
                S.Cfg.SizeUnit = 'samples';
            end
        end
    end
    if isfield(V,'fit_status')
        n = {'Status','Overlap','BIC1','BIC2','AIC1','AIC2','Shape','Scale','Weight', ...
            'Shape1','Scale1','Shift','Zeros'};
        T = struct();
        for i = 1:numel(n)
            T.(n{i}) = matrix(V, ['fit_' lower(n{i})], m);
        end
        S.Fits = T;
    end
    if isfield(V,'qc_scores') && ~isempty(S.Genes)
        S.Qc = get_qc(V, K, 'qc_', S.Cols);
        S.QcView = struct('Groups',{{}}, 'By',get_(K,'qc_by'), 'Names',{{}});
        if isfield(V,'qc_groups')
            S.QcView.Groups = unpack(V,'qc_groups');
        end
        if isfield(V,'qc_names')
            S.QcView.Names = row_(unpack(V,'qc_names'));
        end
    end
end

function S = get_scores(S, V, K)
    if ~isfield(V,'pathway_names')
        return;
    end
    S.Names = unpack(V,'pathway_names');
    S.MCols = row_(unpack(V,'score_samples'));
    S.FromFile = strcmp(get_(K,'scores_from_file'),'1');
    m = numel(S.Names);
    if isfield(V,'activity')
        S.A = matrix(V,'activity',m);
    end
    if isfield(V,'consistency')
        S.C = matrix(V,'consistency',m);
    end
    if isfield(V,'coverage')
        L = unpack_table(V,'interactions',6);
        n = size(L,1);
        S.R = struct('Names',{S.Names}, 'Activity',S.A, 'Consistency',S.C, 'Coverage', ...
            matrix(V,'coverage',m), 'Labels',{L}, 'IntActivity', ...
            matrix(V,'interaction_activity',n), 'IntConsistency', ...
            matrix(V,'interaction_consistency',n));
    end
end

function S = get_deg(S, V, K)
    if ~isfield(V,'deg_table') || isempty(S.Genes)
        return;
    end
    k = double(V.deg_rows(:));
    D = struct('Cols',{row_(unpack(V,'deg_columns'))}, 'Values',matrix(V,'deg_table',numel(k)), ...
        'Rows',k, 'E',matrix(V,'deg_values',numel(k)), 'Group',double(V.deg_group(:)), ...
        'Filtered',value(K,'deg.genes_filtered'));
    D.Trend = struct('X',double(V.deg_trend_x(:)), 'Y',double(V.deg_trend_y(:)), 'LineX', ...
        double(V.deg_trend_line_x(:)), 'LineY',double(V.deg_trend_line_y(:)), 'Span', ...
        value(K,'deg.span'));
    D.DfPrior = value(K,'deg.df_prior');
    D.S2Prior = value(K,'deg.s2_prior');
    D.KeepZero = strcmp(get_(K,'deg.zeros'),'kept at 0');
    D.Batch = get_(K,'deg.batch');
    D.Names2 = row_(unpack(V,'deg_group_names'));
    D.Samples = unpack(V,'deg_samples');
    D.Genes = S.Rows(k);
    D.Symbols = S.Symbols(k);
    D.Entrez = S.Entrez(k);
    D.InFile = S.InFile(k);
    D.Heads = S.Heads;
    D.Third = S.Third(k);
    D.Annot = S.Annot(k,:);
    D.Reads = sum(S.Y(k,:),2);
    D.Labels = D.Symbols;
    e = cellfun('isempty', D.Labels);
    D.Labels(e) = D.Genes(e);
    D.SampleLabels = D.Samples;
    if ~isempty(S.Smp.Label)
        c = S.MCols;
        if isempty(c)
            c = S.Cols;
        end
        [tf, i] = ismember(D.Samples, c);
        D.SampleLabels(tf) = S.Smp.Label(i(tf));
    end
    D.Fdr = value(K,'deg.fdr');
    D.Lfc = value(K,'deg.lfc');
    S.Deg = D;
    S.DegShown = 1;
end

function S = get_gsea(S, V, K)
    if ~isfield(V,'gsea_table') || isempty(S.Genes)
        return;
    end
    n = unpack(V,'gsea_names');
    G = struct('Names',{n}, 'Cols',{row_(unpack(V,'gsea_columns'))}, 'Values', ...
        matrix(V,'gsea_table',numel(n)), 'Leading',{unpack(V,'gsea_leading')});
    q = {'Core','core'; 'Members','members'};
    for i = 1:2
        G.(q{i,1}) = mat2cell(double(V.(['gsea_' q{i,2}])(:)), ...
            double(V.(['gsea_' q{i,2} '_size'])(:)), 1);
    end
    G.Stats = double(V.gsea_statistic(:));
    G.Genes = unpack(V,'gsea_genes');
    G.NotEstimable = value(K,'gsea.not_estimable');
    G.Symbols = unpack(V,'gsea_symbols');
    G.Compared = get_(K,'gsea.compared');
    S.Gsea = G;
    w = {'activated','suppressed'};
    for i = 1:2
        t = regexp(get_(K,['dotplot.' w{i}]), ' ', 'split');
        if numel(t) == 2
            S.Dots.(w{i}) = struct('Sign',3-2*i, 'Top',str2double(t{1}), 'By',t{2});
        end
    end
end

function S = get_tests(S, V)
    for t = {'binary','correlation','survival'}
        p = sprintf('test_pathway_%s_', t{1});
        if ~isfield(V,[p 'table'])
            continue;
        end
        L = unpack(V,[p 'labels']);
        R = struct('Test',t{1}, 'Cols',{row_(unpack(V,[p 'columns']))}, 'Order', ...
            double(V.([p 'order'])(:)), 'Values',matrix(V,[p 'table'],numel(L)));
        R.Names = L(R.Order);
        R.Samples = unpack(V,[p 'samples']);
        R.Info = cell(0,2);
        % the scores of these samples
        [q, X, a, cols] = po_level(S, 'pathway');  %#ok<ASGLU>
        M = vertcat(X{ismember(a, unique(cellfun(@(z) z(1:4), L, 'UniformOutput', false)))});
        [tf, k] = ismember(R.Samples, cols);
        R.Data = M(:,k(tf));
        R.Keep = ismember(cols, R.Samples)';
        switch t{1}
            case 'binary'
                R = rmfield(R,'Keep');
                R.Group = row_(double(V.([p 'group'])));
                R.GroupNames = row_(unpack(V,[p 'group_names']));
                R.Info = {'Group', reshape(R.GroupNames(R.Group),[],1)};
            case 'correlation'
                R.Value = double(V.([p 'values'])(:));
                R.Info = {'Value', R.Value};
            case 'survival'
                R.Time = double(V.([p 'time'])(:));
                R.Censor = double(V.([p 'censor'])(:));
                G = matrix(V,[p 'groups'],numel(L));
                R.Group = cell(numel(L),1);
                for i = find(G(:,1) > 0)'
                    R.Group{i} = G(i,:);
                end
                R.Info = {'Survival',R.Time; 'Censor',R.Censor};
        end
        if isfield(V,[p 'state_p'])
            for s = {'Ok','P','On1','On2','Cutoff'}
                x = double(V.([p 'state_' lower(s{1})])(:));
                if strcmp(s{1}, 'Ok')
                    x = x > 0;
                end
                R.States.(s{1}) = x;
            end
        end
        R.Categories = po_category(cellfun(@(z) z(5:end), R.Names, ...
            'UniformOutput', false), S.Db.Cats);
        k = cellfun('isempty', strfind(R.Cols, 'Bonferroni'));  %#ok<STRCL1>
        R.Cols = R.Cols(k);
        R.Values = R.Values(:,k);
        S.Results.(['top_pathways_' t{1}]) = R;
    end
end

function S = get_heat(S, V, K)
    for f = {'heatmap_samples','heatmap_genes','heatmap_deg','heatmap_pathways'}
        k = f{1};
        if ~isfield(V,[k '_x']) || ~strcmp(k,'heatmap_pathways') && isempty(S.Genes)
            continue;
        end
        H = struct('X',matrix(V,[k '_x']), 'Rows',{unpack(V,[k '_rows'])}, 'Cols', ...
            {row_(unpack(V,[k '_columns']))}, 'Classes',{row_(unpack(V,[k '_groups']))}, ...
            'Cluster',strcmp(get_(K,[k '.cluster']),'1'), 'Standardize', ...
            strcmp(get_(K,[k '.standardize']),'1'), 'Title',get_(K,[k '.title']));
        if isempty(H.Classes)
            H.Classes = {};
        end
        if isfield(V,[k '_limits'])
            H.Limits = row_(double(V.([k '_limits'])));
        end
        if ~isempty(get_(K,[k '.what']))
            H.What = get_(K,[k '.what']);
        end
        S.Heat.(k) = H;
    end
end

function register(S, V, K)
    % All results that can be saved, as PO_SESSION does it after every step.
    po_keep('database', S);
    if ~isempty(S.Rows)
        po_keep('annotation', S);
    end
    if ~isempty(S.Meta.Names) || any(structfun(@(x) ~isempty(x), S.Smp))
        po_keep('samples', S);
    end
    if ~isempty(S.Batch)
        po_keep('batch', S);
    end
    if ~isempty(S.Norm)
        po_keep('expression', S);
    end
    if ~isempty(S.Genes)
        po_keep('normalize', S);
    end
    if ~isempty(S.Qc)
        po_keep('qc', S);
        po_keep('qcview', S);
    end
    if ~isempty(S.U) && ~strcmp(get_(K,'udp_from_file'),'1')
        po_keep('updown', S);
    end
    if ~isempty(S.Names)
        po_keep('scores', S);
    end
    if ~isempty(S.Deg)
        po_keep('deg', S);
    end
    if ~isempty(S.Gsea)
        po_keep('gsea', S);
        for f = fieldnames(S.Dots)'
            po_keep('dotplot', S, f{1});
        end
    end
    for f = fieldnames(S.Heat)'
        po_keep('heatmap', S, f{1});
    end
    for f = fieldnames(S.Results)'
        po_keep('test', S, f{1});
    end
    g = str2double(unpack_table(V,'kept_genes',2));
    if isempty(S.Genes) && ~isempty(S.Y)
        g = zeros(0,2);
    end
    for i = 1:size(g,1)
        po_keep('gene', S, g(i,2));
    end
    i = 1;
    while isfield(V, sprintf('network_%d',i))
        p = sprintf('network_%d', i);
        M = [];
        c = {};
        if strcmp(get_(K,[p '.scores']),'1')
            M = po_model(S.U, S.Rows, S.Links, S.X);
            c = S.Cols;
        end
        N = po_network(unpack_table(V,p,12), get_(K,[p '.title']), M, c);
        po_keep('network', S, N, get_(K,[p '.name']), min(value(K,[p '.sample']), numel(c)));
        i = i+1;
    end
    n = get_(K,'calculation.pathway');
    if ~isempty(n)
        po_session('explain', S, find(strcmp(S.Db.Names,n),1), ...
            find(strcmp(S.Cols,get_(K,'calculation.sample')),1));
    end
end

% -------------------------------------------------------------------- contents
function T = contents(S)
    x = @(M,w) sprintf('%d %s x %d samples', size(M,1), w, size(M,2));
    c = ~isempty(S.Y);
    e = ~isempty(S.Norm);
    u = ~isempty(S.U);
    two = numel(unique(S.Smp.Class)) > 1;
    n = numel(S.MCols);
    if n == 0
        n = numel(S.Cols);
    end
    T = cell(0,4);
    T = add(T, 1, 'Raw gene expression', c, x(S.Y,'genes'), 'load a file');
    t = sprintf('%d samples, %d columns', n, numel(S.Meta.Names));
    if ~isempty(S.MetaWait)
        t = sprintf('%d lines, not matched yet', S.MetaWait.Rows);
    end
    T = add(T, 1, 'Sample metadata', ~isempty(S.Meta.Names) || ~isempty(S.MetaWait) ...
        || any(structfun(@(q) ~isempty(q), S.Smp)), t, 'load a file');
    q = row_(unique(S.Smp.Class));
    if isempty(q)
        q = {''};
    end
    T = add(T, 1, 'Conditions', ~isempty(S.Smp.Class), strjoin(q(1:min(6,end)), ', '), ...
        'choose the condition column');
    T = add(T, 1, 'Gene annotation', ~isempty(S.Rows), sprintf('%d genes with an Entrez Gene ID, %s', ...
        size(S.Links,1), S.Db.Species), 'needs raw counts');
    T = add(T, 1, 'Pathway annotation', true, sprintf('%s: %d pathways', S.Db.Label, ...
        numel(S.Db.Names)), '');
    t = '';
    if ~isempty(S.Batch)
        t = sprintf('column %s, %d batches', S.Batch.Column, numel(S.Batch.Levels));
    end
    T = add(T, 1, 'Batch-corrected counts (optional)', ~isempty(S.Batch), t, ...
        ready(c && ~isempty(S.Meta.Names), 'raw counts and metadata'));
    t = '';
    a = ~isempty(S.Genes);
    if a
        t = x(S.Genes.Norm.Expression,'genes');
    end
    T = add(T, 2, 'Normalized expression of the genes kept by the filter', a, t, ready(c, 'raw counts'));
    T = add(T, 2, 'Sample QC', ~isempty(S.Qc), sprintf('%d samples', numel(S.Cols)), ...
        ready(a, 'normalized expression'));
    t = '';
    if ~isempty(S.Deg)
        t = sprintf('%d genes, %s against %s', size(S.Deg.Values,1), S.Deg.Names2{:});
    end
    T = add(T, 2, 'Differential expression test', ~isempty(S.Deg), t, ...
        ready(c && two, 'raw counts and two conditions'));
    t = '';
    if ~isempty(S.Gsea)
        t = sprintf('%d gene sets', numel(S.Gsea.Names));
    end
    T = add(T, 2, 'Enrichment (GSEA)', ~isempty(S.Gsea), t, ...
        ready(~isempty(S.Deg), 'the differential expression test'));
    f = {'',', from a file'};
    T = add(T, 3, 'Normalized expression of all genes', e, x(S.X,'genes'), ready(c, 'raw counts'));
    T = add(T, 3, 'Gene up/down states', u, [x(S.U,'genes') f{1+(u && ~kept('udp'))}], ...
        ready(c, 'raw counts'));
    T = add(T, 3, 'Pathway activity', ~isempty(S.A), [x(S.A,'pathways') f{1+S.FromFile}], ...
        ready(u, 'gene up/down states'));
    T = add(T, 3, 'Pathway consistency', ~isempty(S.C), [x(S.C,'pathways') f{1+S.FromFile}], ...
        ready(u, 'gene up/down states'));
    T = add(T, 3, 'Pathway tests', ~isempty(fieldnames(S.Results)), ...
        tests(S), ready(~isempty(S.Names) && two, 'pathway scores and two conditions'));
    r = po_output('list');
    k = [numel(fieldnames(S.Heat)) sum(strncmp({r.Key},'network:',8)) sum(strncmp({r.Key}, ...
        'gene:',5))];
    T = add(T, 3, 'Pictures kept (heatmaps, networks, gene profiles)', any(k), ...
        sprintf('heatmaps: %d, networks: %d, genes: %d', k), '-');

end

function T = add(T, i, name, on, text, other)
    a = {'Input','Gene analysis','Pathway analysis'};
    s = {'not in memory','in memory'};
    if ~on
        text = other;
    end
    T(end+1,:) = {a{i}, name, s{1+on}, text};
end

function t = ready(on, what)
    t = ['needs ' what];
    if on
        t = 'can be calculated now';
    end
end

function t = tests(S)
    g = struct('binary','two conditions', 'correlation','correlation', 'survival','survival');
    t = {};
    for z = fieldnames(S.Results)'
        t{end+1} = g.(S.Results.(z{1}).Test);  %#ok<AGROW>
    end
    t = strjoin(t, ', ');
end
