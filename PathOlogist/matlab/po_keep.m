function po_keep(part, S, varargin)
%PO_KEEP  Tell PO_OUTPUT which results of a session can be saved, and how.
%   Called by PO_SESSION after every step and by PO_PROJECT after loading a project.
%   part: 'annotation' (genes), 'database', 'samples', 'batch', 'normalize', 'qc', 'qcview',
%   'updown', 'scores', 'deg', 'scatter', 'gsea', 'dotplot' (which), 'heatmap' (key), 'test' (key),
%   'gene' (row), 'network' (N, name, sample), 'calculation' (pathway, sample, H, R).
    switch part
        case 'annotation'
            F = S.File;
            po_output('put', 'gene_annotation', ...
                'Gene annotation in use (chromosome, Ensembl ID, Entrez ID, symbol, description)', ...
                'gene_annotation_used.txt', ...
                @(p) write_annotation(p, F.Rows, F.Annot, F.Used));
        case 'database'
            P = S.Db;
            if ~isempty(P.Files) || S.Repair
                po_output('put', 'pathway_annotation', ...
                    'Pathway annotation in use (12-column table)', 'pathway_annotation.txt', ...
                    @(p) po_writedb(p, P));
            end
            % can be saved, but nothing is lost without it
            po_output('put', 'pathway_check', 'Completeness of the pathways in use', ...
                'pathway_check.txt', @(p) po_checkpathways(P, p), true);
        case 'samples'
            samples(S);
        case 'batch'
            batch(S);
        case 'expression'
            N = S.Norm;
            r = S.Rows;
            c = S.Cols;
            h = S.Heads{1};
            po_output('put', 'expression', ...
                'Normalized and transformed expression of all genes (zero counts are 0)', ...
                'expression_pathway_analysis.txt', ...
                @(p) po_writematrix(p, N.Expression, r, c, h));
        case 'normalize'
            normalized(S);
        case 'qc'
            Q = S.Qc;
            po_output('put', 'qc_table', 'Sample QC: measures, components, checks', ...
                'qc_samples.txt', @(p) po_writeqc(p, Q));
            po_output('put', 'qc_plot', 'Sample QC: measures per sample', 'qc_measures.png', ...
                @(p) po_viewqc(Q, p));
            po_output('put', 'qc_share', 'Sample QC: variance per component', ...
                'qc_components.png', @(p) po_viewshare(Q, p));
        case 'qcview'
            Q = S.Qc;
            V = S.QcView;
            po_output('put', 'qc_pca', 'Sample QC: PCA plots (PC1-PC2, PC2-PC3)', 'qc_pca.png', ...
                @(p) po_viewpca(Q, pairs_(Q), V, p));
        case 'updown'
            updown(S);
        case 'scores'
            scores(S);
        case 'deg'
            D = S.Deg;
            po_output('put', 'deg', 'Full table (differential expression test)', 'deg_results.txt', ...
                @(p) po_writedeg(p, D));
            po_output('put', 'volcano_deg', 'Volcano plot (differential expression test)', ...
                'deg_volcano.png', @(p) po_volcano(D, p));
            po_keep('scatter', S);
            po_output('put', 'trend_deg', 'Voom trend (differential expression test)', ...
                'deg_voom_trend.png', @(p) po_viewtrend(D, p));
        case 'scatter'
            D = S.Deg;
            i = S.DegShown;
            n = regexprep(D.Labels{i}, '[^\w.-]+', '_');
            po_output('put', 'scatter_deg', ['Scatter plot of one gene: ' D.Labels{i}], ...
                ['deg_scatter_' n '.png'], @(p) po_viewdeg(D, i, p), true);
        case 'gsea'
            G = S.Gsea;
            po_output('put', 'gsea', 'GSEA, full table', 'gsea_results.txt', ...
                @(p) po_writegsea(p, G));
        case 'dotplot'
            w = varargin{1};
            G = S.Gsea;
            d = S.Dots.(w);
            po_output('put', ['dotplot_' w], ['GSEA dot plot: ' w ' gene sets'], ...
                ['gsea_dotplot_' w '.png'], @(p) po_dotplot(G, d.Sign, d.Top, d.By, p));
        case 'heatmap'
            k = varargin{1};
            H = S.Heat.(k);
            t = struct('heatmap_pathways','Pathway', 'heatmap_genes','Gene', 'heatmap_deg', ...
                'Differential gene', 'heatmap_samples','Sample QC: sample');
            po_output('put', k, [t.(k) ' heatmap (picture and values)'], [k '.png'], ...
                @(p) po_heatmap(H, p));
        case 'test'
            test(S, varargin{1});
        case 'gene'
            gene(S, varargin{1});
        case 'network'
            [N, n, s] = varargin{:};
            po_output('put', ['network:' n], ['Network, picture and text files: ' n], ...
                ['single_pathways/' n], @(p) write_network(p, N, s), false, ...
                struct('Net',N, 'Name',n, 'Sample',s));
        case 'calculation'
            [k, j, H, R] = varargin{:};
            a = repmat({k j}, size(R,1), 1);
            po_output('put', 'calculation', 'Calculation of one pathway, step by step', ...
                'pathway_calculation.txt', ...
                @(p) po_explain('write', p, [{'Pathway','Sample'} H], [a R]), false, ...
                struct('Pathway',k, 'Sample',j));
    end
end

function write_network(p, N, s)
    % p: folder with the name of the files.
    k = find(p == '/' | p == '\', 1, 'last');
    po_writenetwork(p(1:k-1), p(k+1:end), N, s);
end

function p = pairs_(Q)
    p = [1 2; 2 3];
    if size(Q.Scores,2) < 3
        p = [1 2];
    end
end

function write_annotation(p, r, A, used)
    t = {'no';'yes'};
    po_writetable(p, [{'Name_in_file'} po_genehead() {'Used'}], [r(:) A t(1+used(:))]);
end

function samples(S)
    c = S.MCols;
    if isempty(c)
        c = S.Cols;
    end
    c = reshape(c,1,[]);
    Q = S.Smp;
    M = S.Meta;
    u = struct2cell(S.Role);
    k = ~ismember(M.Names, u(:)');
    M.Names = M.Names(k);
    M.Values = M.Values(k);
    po_output('put', 'samples', 'Sample metadata with conditions', 'sample_metadata.txt', ...
        @(p) po_writesamples(p, c, Q, M));
end

function batch(S)
    B = S.Batch;
    r = S.Rows;
    h = S.Heads;
    A = S.Annot;
    o = S.Cols;
    Z = B.Counts;
    g = S.Smp.Class(:);
    po_output('put', 'batch_counts', 'Batch-corrected counts', 'counts_batch_corrected.txt', ...
        @(p) po_writematrix(p, Z, r, o, h{1}, '%.0f'));
    po_output('put', 'batch_genes', 'Batch effect of every gene', 'batch_effect_genes.txt', ...
        @(p) po_writebatch(p, 'genes', B, A));
    po_output('put', 'batch_summary', 'Samples per batch and condition, variance explained', ...
        'batch_effect_samples.txt', @(p) po_writebatch(p, 'summary', B));
    po_output('put', 'batch_explained', 'Variance explained by batch and condition', ...
        'batch_variance_explained.png', @(p) po_viewbatch(B, 'explained', {}, p));
    po_output('put', 'batch_pca', 'PCA before and after the batch correction', 'batch_pca.png', ...
        @(p) po_viewbatch(B, 'pca', g, p));
end

function normalized(S)
    A = S.Norm;
    N = S.Genes.Norm;
    Y = S.Y;
    k = ~isempty(S.Batch);
    if k
        Y = S.Batch.Counts;
    end
    all_ = S.Rows;
    r = S.Rows(S.Genes.Rows);
    c = S.Cols;
    h = S.Heads{1};
    Z = Y;
    Y = Y(S.Genes.Rows,:);
    po_output('put', 'counts_norm', 'Normalized counts (TMM), all genes, before the gene filter', ...
        'counts_normalized.txt', @(p) po_writematrix(p, ...
        po_tmmcounts(Z, A.Library.*A.Factors), all_, c, h));
    po_output('put', 'gene_filter', 'Gene filter: genes kept and left out', 'gene_filter.txt', ...
        @(p) po_writefilter(p, S));
    po_output('put', 'expression_genes', ...
        'Normalized and transformed expression of the genes kept (zero counts are 0)', ...
        'expression_gene_analysis.txt', @(p) po_writematrix(p, N.Expression, r, c, h));
    po_output('put', 'logcpm', 'The same without offset (voom log2-CPM, as in limma)', ...
        'voom_log2cpm.txt', @(p) po_writematrix(p, N.LogCPM, r, c, h));
    po_output('put', 'libraries', 'Library sizes and TMM factors', 'library_sizes.txt', ...
        @(p) write_libraries(p, A, c));
    po_output('put', 'norm_plot', 'Values before and after the normalization', ...
        'normalization_overview.png', @(p) po_viewnorm(Y, N, c, p, k));
    po_output('put', 'norm_check', 'Check of the normal distribution', ...
        'normalization_check.png', @(p) po_viewnormal(N, p));
    po_output('put', 'norm_factors', 'TMM factors and library sizes', ...
        'normalization_factors.png', @(p) po_viewfactors(N, c, p));
end

function write_libraries(p, N, c)
    fid = fopen(p, 'w', 'n', 'UTF-8');
    fprintf(fid, 'Sample\tLibrary_size\tTMM_factor\tEffective_library_size\tZero_genes\n');
    z = sum(N.Zero,1);
    for i = 1:numel(c)
        fprintf(fid, '%s\t%.10g\t%.10g\t%.10g\t%d\n', c{i}, N.Library(i), N.Factors(i), ...
            N.Library(i)*N.Factors(i), z(i));
    end
    fclose(fid);
end

function updown(S)
    U = S.U;
    T = S.Fits;
    r = S.Rows;
    c = S.Cols;
    h = S.Heads{1};
    po_output('put', 'udp', 'Up/down probabilities per gene', 'UDP.txt', ...
        @(p) po_writematrix(p, U, r, c, h));
    po_output('put', 'udp_plot', 'Up/down values and calls', 'UDP_overview.png', ...
        @(p) po_viewudp(U, T, p));
    if isempty(T)
        return;
    end
    Q = struct('Fits',T, 'Up',max(U,[],2) > 0, 'X',S.X, 'Norm',struct('Offset',S.Norm.Offset), ...
        'Rows',{r}, 'Annot',{S.Annot});
    po_output('put', 'fits', 'Gamma model of every gene', 'UDP_model_fits.txt', ...
        @(p) po_writefits(p, Q));
end

function scores(S)
    n = S.Names;
    c = S.MCols;
    w = {'activity','consistency'};
    X = {S.A, S.C};
    for i = 1:2
        if ~isempty(X{i})
            x = X{i};
            po_output('put', w{i}, ['Pathway ' w{i}], ['pathway_' w{i} '.txt'], ...
                @(p) po_writematrix(p, x, n, c, 'Pathway'));
        end
    end
    R = S.R;
    if isempty(R)
        return;
    end
    po_output('put', 'coverage', 'Interactions scored per pathway', 'pathway_coverage.txt', ...
        @(p) write_coverage(p, R));
    po_output('put', 'scores_plot', 'Pathway scores: distributions', ...
        'pathway_scores_overview.png', @(p) po_viewmetrics(R, p));
    po_output('put', 'interaction_activity', 'Interaction activity', 'interaction_activity.txt', ...
        @(p) po_writeinteractions(p, R.Labels, R.IntActivity, c));
    po_output('put', 'interaction_consistency', 'Interaction consistency', ...
        'interaction_consistency.txt', @(p) po_writeinteractions(p, R.Labels, R.IntConsistency, ...
        c));
end

function write_coverage(p, R)
    fid = fopen(p, 'w', 'n', 'UTF-8');
    fprintf(fid,'Pathway\tInteractions\tScored_activity\tScored_consistency\tScored_with_genes_skipped\n');
    for i = 1:numel(R.Names)
        fprintf(fid,'%s\t%d\t%d\t%d\t%d\n', R.Names{i}, R.Coverage(i,:));
    end
    fclose(fid);
end

function test(S, key)
    R = S.Results.(key);
    t = struct('binary','two classes', 'correlation','correlation with Value', 'survival', ...
        'survival');
    po_output('put', key, ['Top pathways: ' t.(R.Test)], [key '.txt'], ...
        @(p) po_writeresult(p, R, R.Samples, R.Info));
    if ~isfield(R,'States')
        return;
    end
    t = {'act:','activity_result','pathway_activity_results.txt','Activity'; 'con:', ...
        'consistency_result','pathway_consistency_results.txt','Consistency'};
    po_output('forget', [t(:,2)' {'state_counts'}]);
    for k = 1:2
        if any(strncmp(R.Names, t{k,1}, 4))
            po_output('put', t{k,2}, ...
                [t{k,4} ' in two conditions: category, score, p, adjusted p, pathway state'], ...
                t{k,3}, @(p) write_metric(p, R, t{k,1}));
        end
    end
    po_output('put', 'state_counts', ...
        'Cut-off and samples per condition behind the pathway states', ...
        'pathway_state_counts.txt', @(p) po_statecounts(p, R));
end

function write_metric(p, R, metric)
    [H, T] = po_resulttable(R, metric);
    po_writetable(p, H, T);
end

function gene(S, i)
    n = S.Symbols{i};
    if isempty(n)
        n = S.Rows{i};
    end
    k = regexprep(n, '\W+', '_');
    S.Db = [];
    po_output('put', ['gene:' k], sprintf('Gene profile: %s (picture and values)', k), ...
        ['gene_profile_' k '.png'], @(p) save_gene(p, S, i), false, struct('Row',i));
end

function save_gene(p, S, i)
    po_viewgene(S, i, p);
    [d, b] = fileparts(p);
    fid = fopen(fullfile(d, [b '.txt']), 'w', 'n', 'UTF-8');
    n = {'Count','Expression','UDP'};
    X = {S.Y, S.X, S.U};
    k = ~cellfun('isempty', X);
    fprintf(fid, 'Sample');
    fprintf(fid, '\t%s', n{k});
    fprintf(fid, '\n');
    for j = 1:numel(S.Cols)
        fprintf(fid, '%s', S.Cols{j});
        fprintf(fid, '\t%.6g', cellfun(@(x) x(i,j), X(k)));
        fprintf(fid, '\n');
    end
    fclose(fid);
end
