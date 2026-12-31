function [S, x, H] = po_session(action, S, varargin)
%PO_SESSION  One analysis, held in memory; every step of the window as a command.
%   The same steps, results and file names as pathologist.session in Python.
%   Nothing is written to disk until po_output('save', keys, folder) is called.
%
%     S = po_session('new');                                    % default seed: 1234
%     S = po_session('counts', S, 'counts.txt');                % raw counts
%     S = po_session('samples', S, 'metadata.txt');             % sample metadata
%     S = po_session('designate', S, 'Condition', 'Treatment'); % column with the condition
%     S = po_session('batch', S, 'Run');                        % optional: correct a known batch
%     % pathway analysis: all genes
%     S = po_session('updown', S);  S = po_session('pathways', S);
%     % gene analysis: TMM, gene filter on normalized counts, transformation
%     S = po_session('normalize', S);                           % or: ..., S, 10, 5)
%     S = po_session('qc', S);                                  % sample QC, PCA
%     S = po_session('deg', S, struct('Group1','B', 'Group2','A'));
%     S = po_session('showgene', S, 'TP53');                    % gene of the scatter plot
%     S = po_session('gsea', S);  S = po_session('dotplots', S);
%     S = po_session('test', S, 'class', struct('Group1','B', 'Group2','A'));  % pathways
%     r = po_output('list'); po_output('save', {r.Key}, 'results');
%     po_output('save', {'deg'}, 'results', {'deg','B_against_A'});   % own file name
%     po_session('save', S, 'my_study.mat');                    % everything in one file
%     S = po_session('load', po_session('new'), 'my_study.mat');
%
%   Input:    counts, ids, udp, score, samples (metadata), designate,
%             annotation (pathways), batchcolumn, batch, unbatch, clear
%   Genes:    normalize, qc, qcview, updown, keepgene, deg, showgene, cutoffs, degheatmap,
%             gsea, dotplots
%   Pathways: pathways, network, test; [R, d, H] = po_session('explain', S, pathway, sample) and
%             po_session('examples', S): the calculation step by step (PO_EXPLAIN)
%   Both:     heatmap (level 'gene' or 'pathway')
%   Project:  save, load (PO_PROJECT)
    switch action
        case 'new'
            if nargin < 2
                S = [];
            end
            S = new_session(S, varargin{:});
        case 'clear'
            S = clear_all(S);
        case 'seed'
            S.Seed = varargin{1};
            po_setseed(S.Seed);
            po_output('log', sprintf('seed = %d', S.Seed));
        case 'counts'
            S = load_counts(S, varargin{:});
        case 'ids'
            S = set_ids(S, varargin{:});
        case 'annotation'
            S = set_pathways(S, varargin{:});
        case 'udp'
            S = load_udp(S, varargin{:});
        case 'score'
            S = load_score(S, varargin{:});
        case 'samples'
            S = set_samples(S, varargin{:});
        case 'designate'
            S = designate(S, varargin{:});
        case 'batchcolumn'
            S = set_batch(S, varargin{:});
        case 'batch'
            S = correct_batch(S, varargin{:});
        case 'unbatch'
            S = undo_batch(S);
        case 'qc'
            S = sample_qc(S, varargin{:});
        case 'qcview'
            S = qc_view(S, varargin{:});
        case 'normalize'
            S = normalize_genes(S, varargin{:});
        case 'updown'
            S = updown(S, varargin{:});
        case 'keepgene'
            S = keep_gene(S, varargin{:});
        case {'explain','examples'}
            [S, x, H] = calculation(action, S, varargin{:});
        case 'pathways'
            S = pathways(S, varargin{:});
        case 'network'
            S = network(S, varargin{:});
        case 'test'
            S = run_test(S, varargin{:});
        case 'heatmap'
            S = heat(S, varargin{:});
        case 'deg'
            S = differential(S, varargin{:});
        case 'showgene'
            [S, x] = show_gene(S, varargin{:});
        case 'cutoffs'
            S.Deg.Fdr = varargin{1};
            S.Deg.Lfc = varargin{2};
            po_keep('deg', S);
        case 'degheatmap'
            S = deg_heat(S, varargin{:});
        case 'gsea'
            S = enrichment(S, varargin{:});
        case 'dotplots'
            S = dotplots(S, varargin{:});
        case 'save'
            po_project('save', S, varargin{1});
        case 'load'
            S = po_project('load', S, varargin{1});
        otherwise
            error('Unknown step: %s', action);
    end
end

% ------------------------------------------------------------------ bookkeeping
function S = new_session(seed, repair, source, species, use_entrez)
    % species: 'human', 'mouse', 'rat' or '' (default: found from the gene IDs);
    % use_entrez: see set_ids.
    if isempty(seed)
        seed = 1234;
    end
    if nargin < 2
        repair = false;
    end
    if nargin < 3
        source = 'all';
    end
    if nargin < 4
        species = '';
    end
    if nargin < 5
        use_entrez = true;
    end
    r = po_output('list');
    po_output('forget', {r.Key});
    po_setseed(seed);
    S = struct('Seed',seed, 'Repair',repair, 'Species',species, ...
        'UseEntrez',use_entrez, 'Db',po_loaddb(repair,{},true,source,2,species));
    S = clear_all(S);
    po_keep('database', S);
    po_output('log', sprintf('session started; seed = %d; PathOlogist 2026.19; %s', seed, ...
        version()));
end

function S = clear_all(S)
    r = po_output('list');
    k = {r.Key};
    po_output('forget', k(~strncmp(k,'pathway_annotation',18) & ~strcmp(k,'pathway_check')));
    S.Y = [];
    S.Norm = [];
    S.X = [];
    S.Genes = [];   % genes of the gene analysis; Norm and X hold all genes
    S.U = [];
    S.Fits = [];
    S.Cfg = po_settings(S.Seed);
    S.Rows = {};
    S.Cols = {};
    % the file as it was read, and its gene annotation
    S.File = struct('X',[], 'Rows',{{}}, 'Symbols',{{}}, 'Entrez',{{}}, 'Names',{{}}, 'Used',[], ...
        'Annot',{cell(0,5)});
    S.InFile = {};
    S.Heads = {'Gene','Symbol','Entrez_ID'};
    S.Third = {};
    S.Annot = cell(0,5);   % columns of the gene tables, see PO_DESCRIBE
    S.Entrez = {};
    S.Symbols = {};
    S.Links = cell(0,2);
    S.Kind = '';
    S.Source = '';
    S.Remarks = {};
    S.Smp = no_samples();
    S.Meta = no_meta();
    S.Role = struct();
    S.MetaWait = [];
    S.Batch = [];
    S.BatchCol = '';
    S.Qc = [];
    S.QcView = [];
    S.Heat = struct();
    S = clear_genes(S,'deg');
    S = clear_metrics(S);
end

function q = no_samples()
    q = struct('Label',{{}}, 'Class',{{}}, 'Value',[], 'Survival',[], 'Censor',[]);
end

function m = no_meta()
    m = struct('Names',{{}}, 'Values',{{}});
end

function S = clear_metrics(S, keep)
    % Forget the pathway scores, tests and heatmaps that depend on data that has changed.
    % keep: the heatmap of the genes stays.
    if nargin < 2
        keep = false;
    end
    S.A = [];
    S.C = [];
    S.R = [];
    S.Names = {};
    S.MCols = {};
    S.FromFile = false;
    stay = {'heatmap_deg','heatmap_samples'};
    if keep
        stay{end+1} = 'heatmap_genes';
    end
    S.Results = struct();
    h = struct();
    if isfield(S,'Heat')
        for k = fieldnames(S.Heat)'
            if any(strcmp(stay, k{1}))
                h.(k{1}) = S.Heat.(k{1});
            end
        end
    end
    S.Heat = h;
    r = po_output('list');
    k = {r.Key};
    k = k((strncmp(k,'top_',4) | strcmp(k,'heatmap_genes') | strcmp(k,'heatmap_pathways')) ...
        & ~ismember(k, stay));
    po_output('forget', [{'activity','consistency','coverage','calculation','interaction_*', ...
        'scores_plot','activity_result','consistency_result','state_counts','network:*'} k]);
end

function S = clear_genes(S, from)
    % Forget the differential expression test, or only the GSEA (from 'gsea'), and what follows.
    if strcmp(from,'deg')
        S.Deg = [];
        po_output('forget', {'deg','volcano_deg','scatter_deg','trend_deg','heatmap_deg'});
        if isfield(S,'Heat') && isfield(S.Heat,'heatmap_deg')
            S.Heat = rmfield(S.Heat,'heatmap_deg');
        end
    end
    S.Gsea = [];
    S.Dots = struct();
    po_output('forget', {'gsea','dotplot_*'});
end

function c = samples(S)
    % Samples of the pathway scores if there are any, otherwise all.
    c = S.MCols;
    if isempty(c)
        c = S.Cols;
    end
    c = reshape(c,1,[]);
end

function stop(varargin)
    error('po:input', varargin{:});
end

% ------------------------------------------------------------------------ input
function S = load_counts(S, file, ids)
    % Raw counts, genes x samples.  ids: see PO_MAPIDS (default: detect).
    if nargin < 3
        ids = 'auto';
    end
    [Y, rows, cols, symbols, note] = po_readcounts(file);
    old = S;
    S = clear_all(S);
    S.Y = Y;
    S.File = struct('X',Y, 'Rows',{rows(:)}, 'Symbols',{symbols});
    S.Cols = cols(:)';
    S.Source = file;
    S.Remarks = note;
    po_output('log', sprintf('raw counts: %s; genes=%d; samples=%d; zeros=%.1f%%', file, ...
        size(Y), 100*mean(Y(:) == 0)));
    S = set_ids(S, ids);
    S = metadata_back(S, old);
end

function S = metadata_back(S, old)
    % After new data: metadata of the same samples stay; a metadata file that was loaded
    % before the data is matched now, and dropped if it belongs to other samples.
    a = samples(old);
    w = old.MetaWait;
    if ~isempty(a) && isequal(a, samples(S)) ...
        && (~isempty(old.Meta.Names) || any(structfun(@(x) ~isempty(x), old.Smp)))
        S.Smp = old.Smp;
        S.Meta = old.Meta;
        S.Role = old.Role;
        S.BatchCol = old.BatchCol;
        S = keep_samples(S);
    elseif ~isempty(w)
        S.MetaWait = [];
        try
            S = set_samples(S, w);
            if ~isempty(w.Condition)
                S = designate(S, 'Class', w.Condition);
            end
        catch ME
            if isempty(S.Meta.Names)
                t = 'The metadata file does not fit these samples. ';
            else
                t = 'Condition not set. ';
            end
            S.Remarks{end+1} = [t ME.message];
        end
    end
end

function S = set_ids(S, ids, species, use_entrez)
    % Give every row its NCBI Entrez Gene ID (ids: see PO_MAPIDS; default: detect).
    % species: 'human', 'mouse', 'rat', or 'auto' to find it from the IDs.
    % use_entrez = true (default): all steps, for genes and for pathways, work with one row
    % per Entrez Gene ID.  If several rows of the file are the same gene, the row with the
    % most reads is used; rows without an Entrez Gene ID are left out.  false: the rows of
    % the file are kept for the gene analysis; the pathways use the Entrez Gene IDs.
    if nargin < 2 || isempty(ids)
        ids = 'auto';
    end
    if nargin > 2 && ~isempty(species)
        S.Species = species;
        if strcmp(species,'auto')
            S.Species = '';
        end
    end
    if nargin > 3
        S.UseEntrez = use_entrez;
    end
    X = S.File.X;
    r = S.File.Rows;
    x = X;
    x(isnan(x)) = 0;
    [L, y, e, S.Kind, found] = po_mapids(ids, r, sum(x,2), S.File.Symbols, S.Species);
    k = ~strncmp(S.Remarks, 'Entrez:', 7);
    S.Remarks = S.Remarks(k);
    if ~strcmp(found, S.Db.Species)
        S = other_species(S, found);
    end
    used = ismember(r, L(:,1));
    n = numel(r);
    m = sum(used);
    y = y(:);
    S.Heads = {'Gene','Symbol','Entrez_ID'};
    A = po_describe(r, e, y, S.Kind, found);
    S.Annot = A;
    if S.UseEntrez && m > 0
        S.Annot = A(used,:);
        S.Entrez = e(used);
        S.Symbols = y(used);
        S.InFile = r(used);
        S.Rows = S.Entrez;
        S.Third = S.InFile;
        S.Links = [S.Entrez S.Entrez];
        S.Heads = {'Entrez_ID','Symbol','Name_in_file'};
        X = X(used,:);
        if m < n
            z = sum(cellfun('isempty', e));
            S.Remarks{end+1} = sprintf('Entrez: %d of %d rows are used, one per Entrez Gene ID (%d rows have none, %d are further rows of a gene).', ...
                m, n, z, n-z-m);
        end
    else
        S.Entrez = e;
        S.Symbols = y;
        S.InFile = r;
        S.Rows = r;
        S.Third = e;
        S.Links = L;
        if m == 0
            S.Remarks{end+1} = 'Entrez: no row name could be linked to an Entrez Gene ID.';
        end
    end
    if ~isempty(S.U) && isempty(S.Y)
        S.U = X;
        S = clear_genes(S,'deg');
        S = clear_metrics(S);
        po_output('forget', 'gene:*');
    else
        S.Y = X;
        S = new_counts(S);
    end
    S.File.Entrez = e;
    S.File.Names = y;
    S.File.Used = used;
    S.File.Annot = A;
    po_keep('annotation', S);
    q = {'row names of the file','Entrez Gene ID'};
    po_output('log', sprintf('gene annotation: %s; species=%s; genes=%s; linked genes=%d; rows in the file=%d', ...
        S.Kind, found, q{1+(S.UseEntrez && m > 0)}, m, n));
end

function S = other_species(S, name)
    % The built-in pathways of another species.
    D = S.Db;
    s = D.Source;
    if strcmp(s,'original') && ~strcmp(name,'human')
        s = 'all';
        S.Remarks{end+1} = 'The original database is human only; the current one is used.';
    end
    S = set_pathways(S, D.Files, D.BuiltIn, S.Repair, s, D.MaxSub, name);
end

function S = set_pathways(S, files, keep, repair, source, max_sub, species)
    % Pathway annotation: built-in database (files empty) or files of your own.
    % source, species (default: those in use), max_sub:
    % see PO_LOADDB.
    if nargin < 2
        files = {};
    end
    if nargin < 3
        keep = true;
    end
    if nargin > 3
        S.Repair = repair;
    end
    if nargin < 5 || isempty(source)
        source = S.Db.Source;
    end
    if nargin < 6
        max_sub = 2;
    end
    if nargin < 7
        species = S.Db.Species;
    end
    P = po_loaddb(S.Repair, files, keep, source, max_sub, species);
    S.Db = P;
    S = clear_metrics(S, true);
    S = clear_genes(S,'gsea');
    po_output('forget','pathway_annotation');
    po_output('log', sprintf('pathway annotation: %s; pathways=%d; repaired rows=%d; genes matched by NCBI Entrez Gene ID', P.Label, ...
        numel(P.Names), P.Repaired));
    po_keep('database', S);
end

function S = load_udp(S, file, ids)
    % Saved up/down values.  If they fit the counts in memory, the counts stay.
    if nargin < 3
        ids = 'auto';
    end
    [U, rows, cols] = po_readmatrix(file);
    if min(U(:)) < 0 || max(U(:)) > 1+1e-9
        stop('UDP values must lie between 0 and 1. Is this the right file?');
    end
    if ~isempty(S.Y) && isequal(S.Rows(:), rows(:)) && isequal(S.Cols(:), cols(:))
        S.U = U;
        S.Fits = [];
        S = clear_metrics(S, true);
        po_output('forget', {'udp','udp_plot','fits'});
        renew_genes(S);
        po_output('log', ['UDP loaded, counts kept: ' file]);
        return
    end
    old = S;
    S = clear_all(S);
    S.U = U;
    S.File = struct('X',U, 'Rows',{rows(:)}, 'Symbols',{{}});
    S.Cols = cols(:)';
    S.Source = file;
    po_output('log', ['UDP loaded: ' file]);
    S = set_ids(S, ids);
    S = metadata_back(S, old);
end

function S = load_score(S, which, file)
    % One saved score file: which = 'activity' or 'consistency'.
    [X, r, c] = po_readmatrix(file);
    r = r(:);
    c = reshape(c,1,[]);
    if min(X(:)) < 0 || max(X(:)) > 1+1e-9
        stop('Pathway scores must lie between 0 and 1.');
    end
    if ~isempty(S.Cols) && ~all(ismember(c, S.Cols))
        stop('The samples of this file do not match the loaded expression data.');
    end
    if ~isempty(S.Names) && S.FromFile
        if ~isequal(r, S.Names(:)) || ~isequal(c, S.MCols)
            stop('This file has different pathways or samples than the other score file. Clear the scores first.');
        end
    else
        was = samples(S);
        S = clear_metrics(S, same_(was, c));
        S.Names = r;
        S.MCols = c;
        S.FromFile = true;
        S = reorder(S, was, c);
    end
    if strcmp(which,'activity')
        S.A = X;
    else
        S.C = X;
    end
    po_keep('scores', S);
    po_output('log', sprintf('pathway %s loaded: %s; pathways=%d; samples=%d', which, file, ...
        size(X)));
    if ~isempty(S.MetaWait)
        old = S;
        old.Cols = {};
        old.MCols = {};
        S = metadata_back(S, old);
    end
end

function S = reorder(S, was, now_)
    % Sample metadata for a new selection or order of the samples.
    if isequal(was, now_)
        return;
    end
    [tf, k] = ismember(now_, was);
    if ~all(tf)
        S.Smp = no_samples();
        S.Meta = no_meta();
        S.Role = struct();
        return;
    end
    for f = fieldnames(S.Smp)'
        if ~isempty(S.Smp.(f{1}))
            S.Smp.(f{1}) = reshape(S.Smp.(f{1})(k),[],1);
        end
    end
    for j = 1:numel(S.Meta.Names)
        S.Meta.Values{j} = S.Meta.Values{j}(k);
    end
end

function S = set_samples(S, T)
    % Sample metadata: a file with a header (one column with the sample names, any other
    % columns), or a struct with the fields Label, Class (the condition), Value,
    % Survival, Censor (one entry per sample) and/or Meta (Names, Values).  Columns named
    % Condition (or Class, Group, Treatment), Label, Value, Survival, Censor are
    % designated at once; others with po_session('designate', S, role, column).
    c = samples(S);
    know = {'Label',{'label'}; 'Class',{'condition','class','group','treatment'}; 'Value', ...
        {'value'}; 'Survival',{'survival','survival_time','os_time'}; 'Censor', ...
        {'censor','censored'}};
    if ischar(T) && isempty(c)
        % no data yet: matched when they are loaded
        C = regexprep(strtrim(po_readcells(T, [], true)), '^"|"$', '');
        if size(C,2) < 2 || size(C,1) < 2
            stop('The sample file needs a header line, the sample names and at least one more column.');
        end
        h = C(1,:);
        w = know{2,2};
        q = '';
        for i = 1:numel(w)
            j = find(strcmpi(strtrim(h), w{i}), 1);
            if ~isempty(j)
                q = h{j};
                break;
            end
        end
        S.MetaWait = struct('File',T, 'Cells',{C}, 'Columns',{h(~cellfun('isempty',h))}, 'Rows',size(C,1)-1, ...
            'Condition',q);
        return
    end
    if ischar(T) || isfield(T,'Cells')
        if ischar(T)
            C = regexprep(strtrim(po_readcells(T, [], true)), '^"|"$', '');
        else
            C = T.Cells;
        end
        if size(C,1) < 2
            stop('The sample file has no data rows.');
        end
        h = C(1,:);
        C = C(2:end,:);
        n = zeros(1,size(C,2));
        for j = 1:numel(n)
            n(j) = sum(ismember(c, C(:,j)));
        end
        [q, j] = max(n);  %#ok<ASGLU>
        [tf, k] = ismember(c, C(:,j));  %#ok<ASGLU>
        if ~all(tf)
            stop('No line for %d sample(s) in the sample file, e.g. %s. One column must hold the sample names of the count matrix.', ...
                sum(~tf), c{find(~tf,1)});
        end
        M = no_meta();
        for i = [1:j-1 j+1:size(C,2)]
            if isempty(h{i})
                h{i} = sprintf('column %d', i);
            end
            if any(~cellfun('isempty', C(k,i)))
                M.Names{end+1} = h{i};
                M.Values{end+1} = C(k,i);
            end
        end
        if isempty(M.Names)
            stop('The sample file needs a header line, the sample names and at least one more column.');
        end
        S.Meta = M;
        S.Smp = no_samples();
        S.Role = struct();
        if ~any(strcmp(M.Names, S.BatchCol))
            S.BatchCol = '';
        end
        % a column with gaps is left for the user to decide
        for i = 1:size(know,1)
            for w = know{i,2}
                j = find(strcmpi(strtrim(M.Names), w{1}), 1);
                if isempty(j)
                    continue;
                end
                try
                    S = designate(S, know{i,1}, M.Names{j});
                catch
                end
                break;
            end
        end
    else
        if isfield(T,'Meta')
            S.Meta = T.Meta;
            T = rmfield(T,'Meta');
        end
        for f = fieldnames(T)'
            S.Smp.(f{1}) = checked(f{1}, T.(f{1}), c);
            if isfield(S.Role, f{1})
                S.Role = rmfield(S.Role, f{1});
            end
        end
    end
    S.MetaWait = [];
    S = keep_samples(S);
    po_output('log', ['sample metadata: ' strjoin(S.Meta.Names, ', ')]);
end

function S = keep_samples(S)
    po_keep('samples', S);
end

function v = checked(role, v, c)
    % Values of one designation.
    w = role;
    if strcmp(role,'Class')
        w = 'Condition';
    end
    v = v(:);
    if ~iscell(v)
        v = arrayfun(@(x) sprintf('%.15g',x), v, 'UniformOutput', false);
    end
    v = strtrim(v);
    v(ismember(v, {'nan','NaN','NA'})) = {''};
    if all(cellfun('isempty', v))
        v = {};
    end
    if ~isempty(v) && numel(v) ~= numel(c)
        stop('%d values for %d samples in %s.', numel(v), numel(c), w);
    end
    if any(strcmp(role, {'Label','Class'}))
        e = cellfun('isempty', v);
        if strcmp(role,'Class') && any(e)
            stop('The condition is missing for %d sample(s), e.g. %s.', sum(e), c{find(e,1)});
        end
        return;
    end
    if isempty(v)
        v = [];
        return;
    end
    v = str2double(v);
    if all(isnan(v))
        stop('%s needs numbers.', w);
    end
    if strcmp(role,'Censor')
        k = ~isnan(v);
        v(k) = double(v(k) ~= 0);
    end
end

function S = designate(S, role, column)
    % Use a metadata column as Condition, Label, Value, Survival or Censor in all later
    % steps; without a column: no longer use one.
    if strcmpi(role,'Condition')
        role = 'Class';
    end
    if nargin < 3
        column = '';
    end
    if ~isempty(S.MetaWait) && isempty(samples(S))
        if ~strcmp(role,'Class')
            stop('Load the data first (Input, Data files).');
        end
        if ~isempty(column) && ~any(strcmp(S.MetaWait.Columns, column))
            stop('No metadata column %s. Columns: %s', column, strjoin(S.MetaWait.Columns, ', '));
        end
        S.MetaWait.Condition = column;
        return
    end
    if isempty(column)
        S.Smp.(role) = checked(role, {}, {});
        if isfield(S.Role, role)
            S.Role = rmfield(S.Role, role);
        end
    else
        j = find(strcmp(S.Meta.Names, column), 1);
        if isempty(j)
            stop('No metadata column %s. Columns: %s', column, strjoin(S.Meta.Names, ', '));
        end
        S.Smp.(role) = checked(role, S.Meta.Values{j}, samples(S));
        S.Role.(role) = column;
    end
    S = keep_samples(S);
    po_output('log', sprintf('designation: %s = %s', role, column));
end

% ---------------------------------------------------------- batch effect (optional)
function v = batch_values(S, column)
    % Batch of every sample, checked.
    j = find(strcmp(S.Meta.Names, column), 1);
    if isempty(j)
        stop('No metadata column %s. Columns: %s', column, strjoin(S.Meta.Names, ', '));
    end
    v = S.Meta.Values{j}(:);
    c = samples(S);
    e = cellfun('isempty', v);
    if any(e)
        stop('The batch is missing for %d sample(s), e.g. %s.', sum(e), c{find(e,1)});
    end
    if numel(unique(v)) < 2
        stop('All samples have the same value in %s.', column);
    end
end

function S = set_batch(S, column)
    % Metadata column with the known batch of every sample ('': none).  It can be used in
    % the model of the differential expression test; po_session('batch', ...) corrects the counts.
    if nargin < 2
        column = '';
    end
    if ~isempty(column)
        batch_values(S, column);
    end
    S.BatchCol = column;
    po_output('log', ['batch column: ' column]);
end

function S = correct_batch(S, column, keep, method, w, opt)
    % Correct the raw counts for a known batch (PO_BATCH).  Normalization, sample QC, up/
    % down states, pathway scores and heatmaps then start from the corrected counts; the raw
    % counts stay in memory.  keep: keep the differences between the conditions (default).
    % method: 'combat' (default; opt: options), 'factors' or 'combat_seq', see PO_BATCH.
    % S is [] if Cancel was pressed in the waitbar w.
    if nargin < 2
        column = '';
    end
    if nargin < 3
        keep = true;
    end
    if nargin < 4
        method = 'combat';
    end
    if nargin < 5
        w = [];
    end
    if nargin < 6
        opt = struct();
    end
    if isempty(S.Y)
        stop('Load a raw count matrix first (Input, Data files).');
    end
    if ~isequal(samples(S), S.Cols)
        stop('The pathway scores in memory cover only some samples. Calculate them for all samples first.');
    end
    if isempty(column)
        column = S.BatchCol;
    end
    if isempty(column)
        stop('Choose the metadata column with the batch.');
    end
    S = set_batch(S, column);
    b = batch_values(S, column);
    c = {};
    if keep
        c = S.Smp.Class(:);
    end
    po_setseed(S.Seed);
    if isempty(c) && ~isempty(S.Smp.Class)
        po_batchdesign(b, S.Smp.Class, false);
    end
    B = po_batch(S.Y, b, c, method, w, opt);
    if isempty(B)
        S = [];
        return;
    end
    B.Column = column;
    B.Batch = b;
    B.Condition = c;
    n = {'Batch'};
    v = {b};
    if ~isempty(S.Smp.Class)
        n{2} = 'Condition';
        v{2} = S.Smp.Class(:);
    end
    X = {S.Y, B.Counts};
    B.Names = n;
    B.Share = zeros(numel(n),3);
    for i = 1:2
        N = po_normcounts(X{i});
        q = po_qc(N.Expression, N, S.Cols, struct('Names',{n}, 'Values',{v}), struct());
        if i == 1
            B.Before = q;
        else
            B.After = q;
        end
        for j = 1:numel(n)
            [B.Share(j,i), B.Share(j,3)] = explained(N.Expression, v{j});
        end
    end
    B.Corrected = sum(B.Keep);
    B.Unchanged = sum(~B.Keep & any(S.Y > 0,2));
    S = new_counts(S);
    S.Batch = B;
    po_keep('batch', S);
    n = '';
    if strcmp(method,'combat')
        d = struct('Parametric',true, 'MeanOnly',false, 'Reference','none');
        for f = fieldnames(opt)'
            if ~isempty(opt.(f{1}))
                d.(f{1}) = opt.(f{1});
            end
        end
        q = {'non-parametric','parametric'; 'mean and spread','mean'};
        n = sprintf(' (priors=%s; adjusted=%s; reference batch=%s)', q{1,1+d.Parametric}, ...
            q{2,1+d.MeanOnly}, d.Reference);
    end
    po_output('log', sprintf('batch effect corrected, method %s%s: column=%s; batches=%d; condition in the model=%d; genes=%d; unchanged=%d; variance by batch %.1f%% before, %.1f%% after', ...
        method, n, column, numel(B.Levels), ~isempty(c), B.Corrected, B.Unchanged, ...
        100*B.Share(1,1:2)));
end

function [s, chance] = explained(X, g)
    % Share of the variance between the samples that a grouping explains in the 500 most
    % variable genes, and the share expected by chance.
    v = var(X,1,2);
    [q, o] = sort(-v);  %#ok<ASGLU>
    o = o(1:min(500,end));
    M = X(o,:);
    M = M-repmat(mean(M,2),1,size(M,2));
    [u, q, i] = unique(g(:));  %#ok<ASGLU>
    s = 0;
    for j = 1:numel(u)
        k = i == j;
        s = s+sum(sum(M(:,k),2).^2)/sum(k);
    end
    s = s/max(sum(M(:).^2),1e-300);
    chance = (numel(u)-1)/(size(X,2)-1);
end

function S = undo_batch(S)
    % Back to the raw counts.
    if isempty(S.Batch)
        return;
    end
    S = new_counts(S);
    po_output('log', 'batch correction removed');
end

function S = new_counts(S)
    % Forget everything that was calculated from the counts.
    S.Batch = [];
    S.Norm = [];
    S.X = [];
    S.Genes = [];   % genes of the gene analysis; Norm and X hold all genes
    S.U = [];
    S.Fits = [];
    S = clear_metrics(S);
    S = clear_genes(S,'deg');
    po_output('forget', {'batch_*','counts_norm','gene_filter','expression','expression_genes', ...
        'logcpm','libraries','norm_*','udp','udp_plot','fits','gene:*'});
    S = clear_qc(S);
end

function S = clear_qc(S)
    po_output('forget', {'qc_*','heatmap_samples'});
    S.Qc = [];
    S.QcView = [];
    if isfield(S.Heat,'heatmap_samples')
        S.Heat = rmfield(S.Heat,'heatmap_samples');
    end
end

% ------------------------------------------------------------ expression and UDP
function S = normalize_all(S)
    % Library size, TMM and voom transformation of all genes (PO_NORMCOUNTS).  The up/down
    % states and the pathway scores start from this matrix, without the gene filter.
    if isempty(S.Y)
        stop('Load a raw count matrix first.');
    end
    if ~isempty(S.Norm)
        return;
    end
    [Y, q] = counts_(S);
    N = po_normcounts(Y);
    S.Norm = N;
    S.X = N.Expression;
    po_keep('expression', S);
    po_output('log', sprintf('normalized: TMM + voom log2-CPM; genes=%d; %s counts; offset=%.6f; factors=%.3f-%.3f', ...
        numel(S.Rows), q, N.Offset, min(N.Factors), max(N.Factors)));
end

function [Y, q] = counts_(S)
    % The counts that are normalized: batch-corrected if that was asked for.
    Y = S.Y;
    q = 'raw';
    if ~isempty(S.Batch)
        Y = S.Batch.Counts;
        q = 'batch-corrected';
    end
end

function S = normalize_genes(S, low, n)
    % The matrix of the gene analysis: TMM normalization of the counts, gene filter on the
    % normalized counts, voom transformation of the genes that are left.  A gene is left out if
    % its normalized count is below low (default 10), or it has no read, in n samples or more
    % (default []: the number of samples in the smallest condition).  The results of the
    % pathway analysis stay, because they use all genes.
    if nargin < 2 || isempty(low)
        low = 10;
    end
    if nargin < 3
        n = [];
    end
    if ~(low >= 0)
        stop('The limit for low normalized counts cannot be negative.');
    end
    if ~isempty(n) && ~(n >= 1 && n <= numel(S.Cols))
        stop('The number of samples must lie between 1 and %d.', numel(S.Cols));
    end
    S = normalize_all(S);
    r = 'number';
    if isempty(n)
        n = po_genes('size', S);
        r = 'condition';
        if isempty(S.Smp.Class) || ~isequal(samples(S), reshape(S.Cols,1,[]))
            r = 'all';
        end
    end
    n = floor(n);
    N = S.Norm;
    k = find(po_genefilter(po_tmmcounts(counts_(S), N.Library.*N.Factors), n, low));
    if numel(k) < 10
        stop('Only %d genes would be left by the gene filter. Use a lower limit or a larger number of samples.', ...
            numel(k));
    end
    if isempty(S.Genes) || ~isequal(S.Genes.Rows, k)
        S = clear_genes(S,'deg');
        S = clear_qc(S);
        S = clear_gene_heat(S);
        po_output('forget', {'gene:*'});
    end
    S.Genes = struct('Rows',k, 'Norm',po_takegenes(N,k), 'Low',low, 'Size',n, 'Rule',r);
    S.Remarks = S.Remarks(~strncmp(S.Remarks,'This project was made before',28));
    po_keep('normalize', S);
    t = struct('condition','smallest condition', 'number','number given', 'all', ...
        'all samples (no condition chosen)');
    po_output('log', sprintf('gene filter (gene analysis only): normalized count below %g in %d or more samples; samples from=%s; kept=%d; left out=%d', ...
        low, n, t.(r), numel(k), numel(S.Rows)-numel(k)));
end

function S = clear_gene_heat(S)
    % Forget the heatmap of the genes (other genes in the gene analysis).
    if isfield(S,'Heat') && isfield(S.Heat,'heatmap_genes')
        S.Heat = rmfield(S.Heat, 'heatmap_genes');
    end
    po_output('forget', {'heatmap_genes'});
end

function need_genes(S)
    m = po_genes('missing', S);
    if ~isempty(m)
        stop('%s', m);
    end
end

function S = sample_qc(S, o)
    % Sample QC (PO_QC).  o: Top, How, Scale, By (name of PO_GROUPINGS, or '' for one
    % color), Names (true, false or []).
    if nargin < 2
        o = struct();
    end
    need_genes(S);
    [n, v] = po_groupings(S);
    q = struct();
    for f = {'Top','How','Scale'}
        if isfield(o,f{1})
            q.(f{1}) = o.(f{1});
        end
    end
    Q = po_qc(S.Genes.Norm.Expression, S.Norm, S.Cols, struct('Names',{n}, 'Values',{v}), q);
    S.Qc = Q;
    po_keep('qc', S);
    by = [];
    if isfield(o,'By')
        by = o.By;
    elseif ~isempty(n)
        by = n{1};
    end
    w = [];
    if isfield(o,'Names')
        w = o.Names;
    end
    S = qc_view(S, by, w);
    k = ~cellfun('isempty', Q.Flags);
    t = 'none';
    if any(k)
        t = strjoin(Q.Cols(k), ', ');
    end
    po_output('log', sprintf('sample QC: %s; genes=%d; PCA genes=%d; scaled=%d; PC1 %.1f%%; PC2 %.1f%%; to check: %s', ...
        Q.How, numel(S.Genes.Rows), Q.Top, Q.Scale, 100*Q.Share(1:2), t));
end

function S = qc_view(S, by, names)
    % Colors and sample names of the QC pictures.
    Q = S.Qc;
    n = numel(Q.Cols);
    if nargin < 3 || isempty(names)
        names = n <= 30;
    end
    [g, v] = po_groupings(S);
    V = struct('Groups',{{}}, 'By','', 'Names',{{}});
    j = find(strcmp(g, by), 1);
    if ~isempty(j)
        V.Groups = v{j};
        V.By = g{j};
    end
    l = Q.Cols;
    if numel(S.Smp.Label) == n
        l = reshape(S.Smp.Label,1,[]);
    end
    if names
        V.Names = l;
    end
    S.QcView = V;
    X = Q.Similarity;
    k = X(~eye(n));
    c = {};
    if ~isempty(V.Groups) && numel(unique(V.Groups)) <= 12
        c = reshape(V.Groups,1,[]);
    end
    t = struct('pearson','Pearson correlation', 'spearman','Spearman correlation', 'distance', ...
        'Euclidean distance');
    w = 'correlation';
    if strcmp(Q.How,'distance')
        w = 'distance';
    end
    S = keep_heat(S, 'heatmap_samples', struct('X',X, 'Rows',{l(:)}, 'Cols',{l}, 'Classes',{c}, ...
        'Cluster',true, 'Standardize',false, 'Title', ...
        sprintf('Samples: %s of the expression profiles', t.(Q.How)), 'Limits',[min(k) max(k)], ...
        'What',w));
    po_keep('qcview', S);
end

function S = updown(S, cfg, method, w)
    % Up/down probabilities.  method: 'gamma' or 'percentile' (min-max).  S is []
    % if Cancel was pressed in the waitbar w.
    if nargin < 2 || isempty(cfg)
        cfg = po_settings(S.Seed);
    end
    if nargin < 3
        method = 'gamma';
    end
    if nargin < 4
        w = [];
    end
    if ~strcmp(method,'percentile')
        [~, ~, few] = po_groupsize(cfg, numel(S.Cols));
        if ~isempty(few)
            error('po:input', '%s', few);
        end
    end
    S = normalize_all(S);
    po_setseed(S.Seed);
    T = [];
    if strcmp(method,'percentile')
        % "Percentile" button of UDP_gui
        X = S.X;
        lo = min(X,[],2);
        d = max(X,[],2)-lo;
        U = bsxfun(@rdivide, bsxfun(@minus,X,lo), d);
        U(d == 0,:) = .5;
        U(X == 0) = 0;
    else
        [U, T] = po_udp(S.X, cfg, w, S.Norm.Offset);
        if isempty(U)
            S = [];
            return;
        end
    end
    if any(U(S.Norm.Zero) ~= 0) || any(S.X(S.Norm.Zero) ~= 0)
        error('Internal check failed: a zero count did not stay 0.');
    end
    S.U = U;
    S.Fits = T;
    S.Cfg = cfg;
    S = clear_metrics(S, true);
    po_output('forget', {'udp','udp_plot','fits'});
    po_keep('updown', S);
    renew_genes(S);
    if isempty(T)
        po_output('log', 'UDP: percentile');
        return;
    end
    po_output('log', sprintf('UDP: two gamma distributions or one; max_overlap=%g; min_size=%g; size_unit=%s; single_cutoff=%g; seed=%d; two_gammas=%d of %d', ...
        cfg.MaxOverlap, cfg.MinSize, cfg.SizeUnit, cfg.SingleCutoff, cfg.Seed, sum(T.Status==0), ...
        numel(T.Status)));
end

function k = same_(a, b)
    % The heatmap of the genes stays if the samples are the same.
    k = isequal(a, b);
end

function renew_genes(S)
    % Kept gene profiles show the new up/down values.
    r = po_output('list');
    for i = find(strncmp({r.Key}, 'gene:', 5))
        po_keep('gene', S, r(i).Info.Row);
    end
end

function S = keep_gene(S, i)
    % Keep the profile of one gene (picture and table) for saving.
    if isempty(S.U) && isempty(S.X)
        stop('Normalize the counts first.');
    end
    po_keep('gene', S, i);
end

% --------------------------------------------------------------------- pathways
function S = pathways(S, sel, k, w)
    % Activity and consistency.  sel, k: positions of pathways and samples (default all).
    if isempty(S.U)
        stop('Calculate the up/down probabilities first.');
    end
    if isempty(S.Links)
        stop('No row could be linked to an Entrez Gene ID. Check the gene annotation.');
    end
    if nargin < 2 || isempty(sel)
        sel = 1:numel(S.Db.Names);
    end
    if nargin < 3 || isempty(k)
        k = 1:numel(S.Cols);
    end
    if nargin < 4
        w = [];
    end
    po_setseed(S.Seed);
    x = S.X;
    if ~isempty(x)
        x = x(:,k);
    end
    R = po_metrics(S.Db, po_model(S.U(:,k), S.Rows, S.Links, x), sel(:)', w);
    if isempty(R)
        S = [];
        return;
    end
    was = samples(S);
    c = reshape(S.Cols(k),1,[]);
    S = clear_metrics(S, same_(was, c));
    S = reorder(S, was, c);
    S.A = R.Activity;
    S.C = R.Consistency;
    S.R = R;
    S.Names = R.Names(:);
    S.MCols = c;
    po_keep('scores', S);
    po_output('log', sprintf('pathway scores; pathways=%d; samples=%d; interactions=%d; scored=%d; scored with genes skipped=%d', ...
        numel(R.Names), numel(c), size(R.Labels,1), sum(R.Coverage(:,2)), sum(R.Coverage(:,4))));
end

function [R, x, H] = calculation(action, S, k, j)
    % Activity and consistency step by step (PO_EXPLAIN): of pathway k in sample j, or of the
    % worked examples.
    if strcmp(action, 'examples')
        [R, x, H] = po_explain('examples');
        po_output('put', 'examples', 'Worked examples, by hand and by the program', ...
            'scoring_examples_checked.txt', @(p) po_explain('write', p, H, R), true);
        return;
    end
    if isempty(S.U)
        stop('Calculate the up/down probabilities first.');
    end
    x = S.X;
    if ~isempty(x)
        x = x(:,j);
    end
    names = S.Rows(:);
    if ~isempty(S.Symbols)
        q = ~cellfun('isempty', S.Symbols);
        names(q) = S.Symbols(q);
    end
    [R, x, H] = po_explain('pathway', S.Db, po_model(S.U(:,j), S.Rows, S.Links, x), k, 1, ...
        names);
    po_keep('calculation', S, S.Db.Names{k}, S.Cols{j}, H, R);
    po_output('log', sprintf('calculation shown: pathway=%s; sample=%s; difference=%.3g', ...
        S.Db.Names{k}, S.Cols{j}, x));
end

function S = network(S, N, name, friends, s)
    % Keep the text files of one pathway network (PO_NETWORK) and its picture for sample s.
    if nargin < 5
        s = min(1, numel(N.Samples));
    end
    p = strfind(name,'(');
    if ~isempty(p) && p(end) > 35
        name = [name(1:35) name(p(end):end)];
    end
    name = regexprep(name, '[^\w ]', '_');
    if friends
        name = [name '_plus'];
    end
    po_keep('network', S, N, name, s);
    po_output('log', ['network text files: ' name]);
end

% ------------------------------------------------------------ tests and heatmaps
function S = run_test(S, kind, o)
    % Rank the pathways.  kind: 'class', 'value' or 'survival'.
    % o: Group1, Group2, Test ('ttest', 'ranksum'), Include (classes), MinGroup, Random;
    % Cutoffs (two conditions): a sample is active or consistent at or above these
    % two scores, for the contingency test; []: every pathway has its own, see PO_STATES.
    if nargin < 3
        o = struct();
    end
    d = struct('Group1',{{}}, 'Group2',{{}}, 'Test','ttest', 'Include',{{}}, 'MinGroup',5, ...
        'Random',false, 'Cutoffs',[.5 .5]);
    for f = fieldnames(o)'
        d.(f{1}) = o.(f{1});
    end
    o = d;
    for f = {'Group1','Group2','Include'}
        if ischar(o.(f{1}))
            o.(f{1}) = {o.(f{1})};
        end
    end
    [names, X, pre, cols] = po_level(S, 'pathway');
    po_setseed(S.Seed);
    Q = S.Smp;
    c = Q.Class(:);
    n = numel(cols);
    keep = true(n,1);
    if ~isempty(c) && ~isempty(o.Include)
        keep = ismember(c, o.Include);
    end
    if isempty(X)
        stop('Calculate the pathway scores first.');
    end
    M = vertcat(X{:});
    lab = {};
    block = [];
    for k = 1:numel(X)
        lab = [lab; strcat(pre{k}, names(:))];  %#ok<AGROW>
        block = [block; k*ones(numel(names),1)];  %#ok<AGROW>
    end
    switch kind
        case 'class'
            u = unique(c);
            if numel(u) < 2
                stop('The condition needs at least two groups.');
            end
            a = o.Group1;
            if isempty(a)
                a = u(1);
            end
            b = o.Group2;
            if isempty(b)
                b = setdiff(u, a);
                b = b(1);
            end
            g1 = ismember(c,a);
            g2 = ismember(c,b);
            if any(g1 & g2) || min(sum(g1), sum(g2)) < 2
                stop('Choose different conditions for the two groups, with at least 2 samples each.');
            end
            q = {[],[]};
            if ~isempty(o.Cutoffs)
                q = num2cell(o.Cutoffs);
            end
            q = q(ismember({'act:','con:'}, pre));
            R = po_tests('binary', M, lab, block, struct('g1',g1, 'g2',g2), ...
                struct('Test',o.Test, 'Cutoffs',{q}));
            R.GroupNames = {strjoin(reshape(a,1,[]),'/'), strjoin(reshape(b,1,[]),'/')};
            R.Samples = [cols(g1) cols(g2)]';
            R.Info = {'Group', [repmat(R.GroupNames(1),sum(g1),1); repmat(R.GroupNames(2), ...
                sum(g2),1)]};
        case 'value'
            if isempty(Q.Value)
                stop('Enter Value in the sample metadata first.');
            end
            R = po_tests('correlation', M, lab, block, ...
                struct('Value',Q.Value(:), 'Keep',keep), []);
            R.Samples = cols(R.Keep)';
            R.Info = {'Value', R.Value};
        case 'survival'
            if isempty(Q.Survival) || isempty(Q.Censor)
                stop('Enter Survival and Censor in the sample metadata first.');
            end
            R = po_tests('survival', M, lab, block, ...
                struct('Survival',Q.Survival(:), 'Censor',Q.Censor(:), 'Keep',keep), ...
                struct('MinGroup',o.MinGroup, 'Random',o.Random, 'Seed',S.Seed));
            R.Samples = cols(R.Keep)';
            R.Info = {'Survival',R.Time; 'Censor',R.Censor};
        otherwise
            error('Unknown test: %s', kind);
    end
    R.Categories = po_category(cellfun(@(x) x(5:end), R.Names, 'UniformOutput', false), ...
        S.Db.Cats);
    % adjusted p values: Benjamini-Hochberg only
    k = cellfun('isempty', strfind(R.Cols, 'Bonferroni'));  %#ok<STRCL1>
    R.Cols = R.Cols(k);
    R.Values = R.Values(:,k);
    key = ['top_pathways_' R.Test];
    S.Results.(key) = R;
    po_keep('test', S, key);
    c = '';
    if isfield(R,'States')
        c = '; cutoff_active=own for every pathway; cutoff_consistent=own for every pathway';
        if ~isempty(o.Cutoffs)
            c = sprintf('; cutoff_active=%g; cutoff_consistent=%g', o.Cutoffs);
        end
    end
    po_output('log', sprintf('test: %s; best=%s; seed=%d%s', key, R.Names{1}, S.Seed, c));
end

function S = heat(S, level, o)
    % Clustered heatmap.  o: Use [first second metric], Mode ('variable', 'selected',
    % 'all'), Percent, Rows, Columns (positions), Standardize, Cluster.
    if nargin < 3
        o = struct();
    end
    d = struct('Use',[true true], 'Mode','variable', 'Percent',5, 'Rows',[], 'Columns',[], ...
        'Standardize',false, 'Cluster',true);
    for f = fieldnames(o)'
        d.(f{1}) = o.(f{1});
    end
    o = d;
    [names, X, pre, cols, both] = po_level(S, level);
    gene = strcmp(level,'gene');
    if gene
        % genes: the normalized expression
        k = strcmp(pre,'exp:');
        X = X(k);
        both = both(k);
        o.Use = [false true];
    end
    if isempty(X)
        if strcmp(level,'gene')
            need_genes(S);
        else
            stop('Calculate the pathway scores first.');
        end
    end
    k = o.Columns;
    if isempty(k)
        k = 1:numel(cols);
    end
    m = numel(names);
    Z = {[],[]};
    for j = 1:numel(X)
        Z{both(j)} = X{j}(:,k);
    end
    ix = po_heatrows(Z{1}, Z{2}, o.Use(1), o.Use(2), o.Mode, o.Percent, o.Rows);
    if isempty(ix)
        stop('No row without missing values is left with these settings.');
    end
    if numel(ix) > 5000
        stop('%d rows are too many for a heatmap (limit 5,000). Choose a smaller percentage.', ...
            numel(ix));
    end
    for j = 1:2
        if isempty(Z{j})
            Z{j} = NaN(m, numel(k));
        end
    end
    q = names(:);
    if gene
        y = S.Symbols(S.Genes.Rows);
        e = ~cellfun('isempty', y(:));
        q(e) = y(e);
    end
    L = q(mod(ix-1,m)+1);
    if ~gene
        p = {'act:','con:'};
        L = strcat(reshape(p(1+(ix > m)),[],1), L(:));
    end  %#ok<NASGU>
    Z = vertcat(Z{:});
    c = S.Smp.Label;
    if isempty(c)
        c = cols;
    end
    g = {};
    if ~isempty(S.Smp.Class)
        g = reshape(S.Smp.Class(k),1,[]);
    end
    t = {'Pathway heatmap','Gene heatmap'};
    H = struct('X',Z(ix,:), 'Rows',{L(:)}, 'Cols',{reshape(c(k),1,[])}, 'Classes',{g}, ...
        'Cluster',o.Cluster, 'Standardize',o.Standardize, 'Title',t{1+gene});
    if gene
        H.What = 'expression';
        if o.Standardize
            H.What = 'expression z-score';
        end
    end
    S = keep_heat(S, sprintf('heatmap_%ss', level), H);
end

function S = keep_heat(S, key, H)
    S.Heat.(key) = H;
    po_keep('heatmap', S, key);
    po_output('log', sprintf('%s; rows=%d; samples=%d', key, size(H.X)));
end

% ------------------------------------------ differential expression test and GSEA
function S = differential(S, o)
    % Differential expression, Group1 against Group2 (the reference), with the
    % limma-voom algorithm (PO_LIMMA), for the genes that passed the gene filter of the
    % normalization, with its library sizes and TMM factors.
    % o: Group1, Group2, KeepZero, Span, Lfc, Fdr,
    % Batch: 'model' = raw counts, the batch is part of the linear model (as limma
    % recommends; default if a batch column is set); 'corrected' = batch-corrected counts;
    % 'no' = raw counts, batch ignored.
    if nargin < 2
        o = struct();
    end
    d = struct('Group1',{{}}, 'Group2',{{}}, 'KeepZero',false, 'Span',[], 'Lfc', ...
        1, 'Fdr',.05, 'Batch','');
    for f = fieldnames(o)'
        d.(f{1}) = o.(f{1});
    end
    o = d;
    for f = {'Group1','Group2'}
        if ischar(o.(f{1}))
            o.(f{1}) = {o.(f{1})};
        end
    end
    if isempty(S.Y)
        stop('The differential expression test needs the raw counts (Input, Data files).');
    end
    c = S.Smp.Class(:);
    u = unique(c);
    ids = samples(S)';
    if numel(u) < 2
        stop('Enter a condition with at least two groups first (Input, Sample metadata).');
    end
    b = o.Group2;
    if isempty(b)
        b = setdiff(u, o.Group1);
        b = b(1);
    end
    a = o.Group1;
    if isempty(a)
        a = setdiff(u, b);
        a = a(1);
    end
    miss = setdiff([a(:); b(:)], u);
    if ~isempty(miss)
        stop('No sample has the condition %s. Conditions: %s', strjoin(miss',', '), ...
            strjoin(u',', '));
    end
    if ~isempty(intersect(a,b))
        stop('Choose different conditions for the two groups.');
    end
    if isempty(S.Genes)
        S = normalize_genes(S);
    end
    need_genes(S);
    [tf, at] = ismember(ids, S.Cols(:));
    k = find(tf & (ismember(c,a) | ismember(c,b)));
    po_setseed(S.Seed);
    if isempty(o.Batch)
        o.Batch = 'no';
        if ~isempty(S.BatchCol)
            o.Batch = 'model';
        end
    end
    v = {};
    switch o.Batch
        case 'model'
            if isempty(S.BatchCol)
                stop('Choose the batch column first (Input, Batch correction).');
            end
            v = batch_values(S, S.BatchCol);
            v = v(k);
        case 'corrected'
            if isempty(S.Batch)
                stop('Correct the batch effect first (Input, Batch correction).');
            end
    end
    N = S.Norm;
    Y = S.Y;
    if ~isempty(S.Batch)
        if strcmp(o.Batch,'corrected')
            Y = S.Batch.Counts;
        else
            N = po_normcounts(Y);
        end
    end
    g = S.Genes.Rows;
    e = N.Library.*N.Factors;
    D = po_limma(Y(g,at(k)), e(at(k)), 2-ismember(c(k),a), struct('KeepZero', ...
        logical(o.KeepZero), 'Span',o.Span, 'Batch',{v}, 'Offset',N.Offset));
    D.Rows = g(D.Rows);
    D.Filtered = numel(S.Rows)-numel(D.Rows);
    if strcmp(o.Batch,'corrected')
        D.Batch = 'corrected counts';
        v = S.Batch.Batch(k);
        q = ismember(c(k),a);
        if isempty(intersect(v(q), v(~q)))
            D.Batch = [D.Batch ' (the groups share no batch: the p values are much too small)'];
        end
    end
    D.Names2 = {strjoin(reshape(a,1,[]),'/'), strjoin(reshape(b,1,[]),'/')};
    D.Samples = ids(k);
    D.Genes = S.Rows(D.Rows);
    D.Symbols = S.Symbols(D.Rows);
    D.Entrez = S.Entrez(D.Rows);
    D.InFile = S.InFile(D.Rows);
    D.Heads = S.Heads;
    D.Third = S.Third(D.Rows);
    D.Annot = S.Annot(D.Rows,:);
    D.Reads = sum(S.Y(D.Rows,:),2);
    D.Labels = D.Symbols;
    e = cellfun('isempty', D.Labels);
    D.Labels(e) = D.Genes(e);
    D.SampleLabels = D.Samples;
    if ~isempty(S.Smp.Label)
        D.SampleLabels = reshape(S.Smp.Label(k),[],1);
    end
    D.Fdr = o.Fdr;
    D.Lfc = o.Lfc;
    S = clear_genes(S,'deg');
    S.Deg = D;
    S.DegShown = 1;
    po_keep('deg', S);
    v = po_degdirection(D);
    z = {'as limma','kept at 0'};
    po_output('log', sprintf('differential expression test, limma-voom algorithm: %s against %s; samples=%d; tested=%d; left out=%d; span=%.4f; df_prior=%.6g; s2_prior=%.6g; zeros %s; batch %s; fdr=%g; lfc=%g; up=%d; down=%d', ...
        D.Names2{:}, numel(k), size(D.Values,1), D.Filtered, D.Trend.Span, D.DfPrior, ...
        D.S2Prior, z{1+D.KeepZero}, D.Batch, D.Fdr, D.Lfc, sum(v > 0), sum(v < 0)));
end

function [S, i] = show_gene(S, gene)
    % Choose the gene of the scatter plot: its rank in the table (1 is the best gene), its
    % symbol, or the name of its row.  i: the rank.
    D = S.Deg;
    if isempty(D)
        stop('Run the differential expression test first.');
    end
    i = gene;
    if ischar(gene)
        t = strtrim(gene);
        i = [];
        for L = {D.Symbols, D.Genes, D.Entrez}
            if isempty(i)
                i = find(strcmpi(L{1}, t), 1);
            end
        end
        if isempty(i)
            stop('%s is not among the genes tested. It may have been left out by the gene filter.', t);
        end
    end
    if ~(i >= 1 && i <= numel(D.Genes))
        stop('The rank of the gene must lie between 1 and %d.', numel(D.Genes));
    end
    S.DegShown = i;
    po_keep('scatter', S);
end

function S = deg_heat(S, top, cluster)
    % The best selected genes; if none passes the cut-offs, those with the smallest p.
    if nargin < 2
        top = 50;
    end
    if nargin < 3
        cluster = true;
    end
    D = S.Deg;
    if isempty(D)
        stop('Run the differential expression test first.');
    end
    i = find(po_degdirection(D) ~= 0);
    some = numel(i) > 1;
    if ~some
        i = (1:size(D.Values,1))';
    end
    i = i(1:min(top,end));
    [q, o] = sort(D.Group);
    t = {'genes by p value (none passes the cut-offs)','differential genes'};
    S = keep_heat(S, 'heatmap_deg', struct('X',D.E(i,o), 'Rows',{D.Labels(i)}, 'Cols', ...
        {D.SampleLabels(o)'}, 'Classes',{D.Names2(q)}, 'Cluster',cluster, 'Standardize',true, ...
        'Title',sprintf('Top %d %s, %s against %s', numel(i), t{1+some}, D.Names2{:})));
end

function S = enrichment(S, o, w)
    % GSEA of all tested genes.  o: File ('' = pathway annotation in use, or a .gmt
    % file), Rank ('t', 'logFC', 'signed_p'), MinSize, MaxSize.
    if nargin < 2
        o = struct();
    end
    if nargin < 3
        w = [];
    end
    d = struct('File','', 'Rank','t', 'MinSize',10, 'MaxSize',500);
    for f = fieldnames(o)'
        d.(f{1}) = o.(f{1});
    end
    o = d;
    D = S.Deg;
    if isempty(D)
        stop('Run the differential expression test first.');
    end
    if ~(o.MinSize >= 2 && o.MaxSize >= o.MinSize)
        stop('The smallest set size must be at least 2 and not larger than the largest.');
    end
    [nm, gs, ids, kind] = po_setsfor(D, o.File, S.Db);
    v = D.Values;
    switch o.Rank
        case 't'
            s = v(:,3);
        case 'logFC'
            s = v(:,1);
        otherwise
            s = -sign(v(:,1)).*log10(max(v(:,4),1e-300));
    end
    % several rows of one gene: the row with most reads
    k = find(~cellfun('isempty', ids));
    [q, i] = sort(-D.Reads(k));  %#ok<ASGLU>
    [q, j] = unique(ids(k(i)), 'first');  %#ok<ASGLU>
    k = sort(k(i(j)));
    po_setseed(S.Seed);
    G = po_gsea(s(k), ids(k), nm, gs, struct('MinSize',o.MinSize, 'MaxSize',o.MaxSize, 'Seed', ...
        S.Seed), w);
    if isempty(G)
        S = [];
        return;
    end
    [q, i] = ismember(G.Genes, ids(k));  %#ok<ASGLU>
    G.Symbols = D.Labels(k(i));
    G.Compared = D.Names2{1};
    S = clear_genes(S,'gsea');
    S.Gsea = G;
    f = o.File;
    if isempty(f)
        f = S.Db.Label;
    end
    po_keep('gsea', S);
    po_output('log', sprintf('GSEA, multilevel, exponent 1, eps 1e-10: %s; gene IDs: %s; ranked by %s; genes=%d; sets=%d; size %d-%d; seed=%d', ...
        f, kind, o.Rank, numel(k), numel(G.Names), o.MinSize, o.MaxSize, S.Seed));
end

function S = dotplots(S, which, top, by)
    % Dot plots of the top activated and suppressed gene sets, whatever their p value.
    if nargin < 2 || isempty(which)
        which = {'activated','suppressed'};
    end
    if nargin < 3
        top = 20;
    end
    if nargin < 4
        by = 'NES';
    end
    if isempty(S.Gsea)
        stop('Run the GSEA first.');
    end
    if ischar(which)
        which = {which};
    end
    for w = reshape(which,1,[])
        g = 2*strcmp(w{1},'activated')-1;
        S.Dots.(w{1}) = struct('Sign',g, 'Top',top, 'By',by);
        po_keep('dotplot', S, w{1});
        po_output('log', sprintf('GSEA dot plot: %s; top=%d; by %s', w{1}, top, by));
    end
end
