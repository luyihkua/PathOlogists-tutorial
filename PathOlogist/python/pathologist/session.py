"""One analysis, held in memory: raw counts -> normalize -> up/down states ->
pathway scores -> tests and heatmaps, for pathways and for genes; differential
genes (limma-voom algorithm) -> gene set enrichment (GSEA) and dot plots.

Nothing is written to disk until save() is called, and save() writes only the
results that are named.  Example:

    from pathologist.session import Session
    s = Session(n_jobs=8)
    s.load_counts('counts.txt'); s.normalize(); s.updown(); s.pathways()
    s.set_samples('samples.txt')
    s.differential('B', 'A'); s.test('class', group1='B', group2='A')
    s.differential('B', 'A'); s.enrichment(); s.dotplots()
    print(s.available())
    s.save(['deg', 'udp'], 'results', names={'deg': 'B_against_A'})
    s.save_project('my_study.mat')     # everything in one file
    s = Session(); s.load_project('my_study.mat')
"""

import datetime
import platform
import random
import re
from pathlib import Path

import numpy as np
import scipy

from . import (
    __version__,
    analysis,
    annotation,
    batch,
    data,
    explain,
    figures,
    gamma2,
    gsea,
    heatmap,
    limma,
    metrics,
    normalize,
    parallel,
    plots,
    project,
    qc,
    udp,
)

# random seed when none is chosen
DEFAULT_SEED = 1234
COLUMNS = ['Label', 'Class', 'Value', 'Survival', 'Censor']
# names shown and saved
HEADERS = {
    'Label': 'Label',
    'Class': 'Condition',
    'Value': 'Value',
    'Survival': 'Survival',
    'Censor': 'Censor',
}
# metadata columns that are recognized (small letters); others are designated by the user
KNOWN = {
    'Label': ('label',),
    'Class': ('condition', 'class', 'group', 'treatment'),
    'Value': ('value',),
    'Survival': ('survival', 'survival_time', 'os_time'),
    'Censor': ('censor', 'censored'),
}
ITEMS = {  # key: (file name, description)
    'batch_counts': ('counts_batch_corrected.txt', 'Batch-corrected counts'),
    'batch_genes': ('batch_effect_genes.txt', 'Batch effect of every gene'),
    'batch_summary': (
        'batch_effect_samples.txt',
        'Samples per batch and condition, variance explained',
    ),
    'batch_pca': ('batch_pca.png', 'PCA before and after the batch correction'),
    'batch_explained': (
        'batch_variance_explained.png',
        'Variance explained by batch and condition',
    ),
    'counts_norm': (
        'counts_normalized.txt',
        'Normalized counts (TMM), all genes, before the gene filter',
    ),
    'gene_filter': ('gene_filter.txt', 'Gene filter: genes kept and left out'),
    'expression_genes': (
        'expression_gene_analysis.txt',
        'Normalized and transformed expression of the genes kept (zero counts are 0)',
    ),
    'logcpm': ('voom_log2cpm.txt', 'The same without offset (voom log2-CPM, as in limma)'),
    'libraries': ('library_sizes.txt', 'Library sizes and TMM factors'),
    'norm_plot': ('normalization_overview.png', 'Values before and after the normalization'),
    'norm_check': ('normalization_check.png', 'Check of the normal distribution'),
    'norm_factors': ('normalization_factors.png', 'TMM factors and library sizes'),
    'expression': (
        'expression_pathway_analysis.txt',
        'Normalized and transformed expression of all genes (zero counts are 0)',
    ),
    'udp': ('UDP.txt', 'Up/down probabilities per gene'),
    'fits': ('UDP_model_fits.txt', 'Gamma model of every gene'),
    'udp_plot': ('UDP_overview.png', 'Up/down values and calls'),
    'samples': ('sample_metadata.txt', 'Sample metadata with conditions'),
    'qc_table': ('qc_samples.txt', 'Sample QC: measures, components, checks'),
    'qc_pca': ('qc_pca.png', 'Sample QC: PCA plots (PC1-PC2, PC2-PC3)'),
    'qc_plot': ('qc_measures.png', 'Sample QC: measures per sample'),
    'qc_share': ('qc_components.png', 'Sample QC: variance per component'),
    'gene_annotation': (
        'gene_annotation_used.txt',
        'Gene annotation in use (chromosome, Ensembl ID, Entrez ID, symbol, description)',
    ),
    'pathway_annotation': ('pathway_annotation.txt', 'Pathway annotation in use (12-column table)'),
    'pathway_check': ('pathway_check.txt', 'Completeness of the pathways in use'),
    'activity': ('pathway_activity.txt', 'Pathway activity'),
    'consistency': ('pathway_consistency.txt', 'Pathway consistency'),
    'coverage': ('pathway_coverage.txt', 'Interactions scored per pathway'),
    'calculation': ('pathway_calculation.txt', 'Calculation of one pathway, step by step'),
    'examples': ('scoring_examples_checked.txt', 'Worked examples, by hand and by the program'),
    'scores_plot': ('pathway_scores_overview.png', 'Pathway scores: distributions'),
    'activity_result': (
        'pathway_activity_results.txt',
        'Activity in two conditions: category, score, p, adjusted p, pathway state',
    ),
    'consistency_result': (
        'pathway_consistency_results.txt',
        'Consistency in two conditions: category, score, p, adjusted p, pathway state',
    ),
    'state_counts': (
        'pathway_state_counts.txt',
        'Cut-off and samples per condition behind the pathway states',
    ),
    'interaction_activity': ('interaction_activity.txt', 'Interaction activity'),
    'interaction_consistency': ('interaction_consistency.txt', 'Interaction consistency'),
    'deg': ('deg_results.txt', 'Full table (differential expression test)'),
    'volcano_deg': ('deg_volcano.png', 'Volcano plot (differential expression test)'),
    'scatter_deg': ('deg_scatter.png', 'Scatter plot of one gene'),
    'trend_deg': ('deg_voom_trend.png', 'Voom trend (differential expression test)'),
    'gsea': ('gsea_results.txt', 'GSEA, full table'),
    'dotplot_activated': ('gsea_dotplot_activated.png', 'GSEA dot plot: activated gene sets'),
    'dotplot_suppressed': ('gsea_dotplot_suppressed.png', 'GSEA dot plot: suppressed gene sets'),
}
# what each section of the window can save (prefixes of the result names)
SECTIONS = {
    'files': ('gene_annotation',),
    'databases': ('pathway_annotation', 'pathway_check'),
    'samples': ('samples',),
    'batch': ('batch_',),
    'normalize': (
        'counts_norm',
        'gene_filter',
        'expression_genes',
        'logcpm',
        'libraries',
        'norm_',
    ),
    'qc': ('qc_', 'heatmap_samples'),
    'updown': ('expression', 'udp', 'udp_plot', 'fits'),
    'gene': ('gene:',),
    'gene_heatmap': ('heatmap_genes',),
    'deg': ('deg', 'volcano_deg', 'scatter_deg', 'trend_deg', 'heatmap_deg'),
    'gsea': ('gsea', 'dotplot_'),
    'scores': (
        'activity',
        'consistency',
        'coverage',
        'calculation',
        'examples',
        'interaction_',
        'scores_plot',
    ),
    'network': ('network:',),
    'pathway_heatmap': ('heatmap_pathways',),
    'pathway_tests': ('activity_result', 'consistency_result', 'state_counts', 'top_pathways_'),
}
GENE_ITEMS = [
    'deg',
    'volcano_deg',
    'scatter_deg',
    'trend_deg',
    'heatmap_deg',
    'gsea',
    'dotplot_activated',
    'dotplot_suppressed',
]
NORM_ITEMS = {
    'counts_norm',
    'gene_filter',
    'expression_genes',
    'logcpm',
    'libraries',
    'norm_plot',
    'norm_check',
    'norm_factors',
}
TEST_NAMES = {
    'binary': 'two classes',
    'correlation': 'correlation with Value',
    'survival': 'survival',
}


def set_seed(seed):
    """Called when a session starts and again before every calculation."""
    random.seed(seed)
    np.random.seed(seed % 2**32)
    return int(seed)


def _missing(path):
    """Missing numbers are written as NA in every table."""
    if path.suffix == '.txt':
        t = path.read_text(encoding='utf-8')
        u = re.sub(r'(?<=\t)-?(nan|NaN)(?=[\t\n])', 'NA', t)
        if u != t:
            path.write_text(u, encoding='utf-8')


class Session:
    # width of saved pictures in inches; None: the usual size of each
    figure_width = None
    deg_shown = 0  # gene of the scatter plot: its rank in the differential expression test

    def __init__(
        self,
        seed=DEFAULT_SEED,
        n_jobs=None,
        repair=False,
        database='all',
        species=None,
        use_entrez=True,
    ):
        """species: 'human', 'mouse', 'rat' or None (found from the gene IDs); use_entrez:
        the genes of all steps are NCBI Entrez Gene IDs, see set_ids()."""
        self.seed = set_seed(DEFAULT_SEED if seed is None else seed)
        self.n_jobs = parallel.workers(n_jobs)
        self.repair = repair
        self.species, self.use_entrez = species, use_entrez
        self.db = data.PathwayDB(repair=repair, source=database, species=species or 'human')
        self.quiet = {'pathway_check'}
        # can be saved, but nothing is lost without it
        self.notes = []
        self.clear()
        self.note(
            'session started',
            seed=self.seed,
            workers=self.n_jobs,
            program=f'PathOlogist {__version__}',
            python=platform.python_version(),
            numpy=np.__version__,
            scipy=scipy.__version__,
        )

    # ------------------------------------------------------------ bookkeeping
    def clear(self):
        self.Y = self.norm = self.X = self.U = self.fits = None
        # the genes of the gene analysis (normalize.Genes); norm and X hold all genes
        self.genes = None
        self.source = ''
        self.remarks = []
        self.cfg = gamma2.Settings(seed=self.seed)
        self.rows, self.cols, self.entrez, self.symbols, self.links = [], [], [], [], []
        # the file as it was read: values, row names, symbols; and its gene annotation
        self.given = None
        self.file_ids = [], [], []
        self.names_in_file = []
        # gene columns of the tables (data.GENE_HEAD): rows of the file, rows in use
        self.file_annot, self.annot = [], []
        self.kind = None
        self.unsaved = set()
        self.S = {k: [] for k in COLUMNS}
        self.meta = {}
        self.role = {}
        self.meta_wait = None
        self.cases = None
        self.batch = self.batch_col = None
        self.qc = None
        self.pca_view = {}
        self.heat = {}
        self.genes_kept = {}
        self.udp_file = False
        self.results = {}
        self.clear_genes()
        self.clear_metrics()

    def clear_metrics(self, keep=False):
        """Forget the pathway scores, tests and heatmaps that depend on data that has
        changed. keep: the heatmap of the genes stays."""
        self.A = self.C = self.R = self.steps = None
        self.names, self.mcols = [], []
        self.texts, self.nets, self.from_file = {}, {}, False
        stay = {'heatmap_deg', 'heatmap_samples'}
        if keep:
            stay.add('heatmap_genes')
        self.results = {}
        self.heat = {k: h for k, h in self.heat.items() if k in stay}
        self.unsaved -= {
            k
            for k in self.unsaved - stay
            if k not in GENE_ITEMS
            and k[:5] != 'gene:'
            and (
                k not in ITEMS
                or 'action' in k
                or k
                in (
                    'activity',
                    'consistency',
                    'coverage',
                    'scores_plot',
                    'calculation',
                    'activity_result',
                    'consistency_result',
                    'state_counts',
                )
            )
        }

    def clear_genes(self, start='deg'):
        """Forget the differential expression test, or only the GSEA (start='gsea'), and what
        follows from it."""
        if start == 'deg':
            self.deg, self.deg_shown = None, 0
            self.heat.pop('heatmap_deg', None)
        self.gsea = None
        self.dots = {}
        self.unsaved -= set(GENE_ITEMS[GENE_ITEMS.index(start) :])

    def drop_qc(self):
        """Forget the sample QC (new normalization)."""
        self.qc = None
        self.pca_view = {}
        self.heat.pop('heatmap_samples', None)
        self.unsaved -= {'qc_table', 'qc_pca', 'qc_plot', 'qc_share', 'heatmap_samples'}

    def drop_genes(self):
        """Forget the kept gene profiles: they show values that have changed."""
        self.genes_kept = {}
        self.unsaved = {k for k in self.unsaved if k[:5] != 'gene:'}

    def drop_gene_heatmap(self):
        """Forget the heatmap of the genes (other genes in the gene analysis)."""
        self.heat.pop('heatmap_genes', None)
        self.unsaved -= {'heatmap_genes'}

    def gene_rows(self):
        """Positions of the genes of the gene analysis in the count matrix. If only up/down
        values were loaded, all genes; if the normalization is missing, none."""
        if not self.genes_missing():
            return [int(i) for i in self.genes.rows]
        return list(range(len(self.rows))) if self.Y is None and self.U is not None else []

    def note(self, what, **info):
        self.notes.append(
            f'{datetime.datetime.now():%Y-%m-%d %H:%M:%S}\t{what}\t'
            + '; '.join(f'{k}={v}' for k, v in info.items())
        )

    @property
    def samples(self):
        """Samples of the pathway scores if there are any, otherwise all."""
        return self.mcols or self.cols

    # ------------------------------------------- input, normalization, UDP
    def load_counts(self, path, ids=None):
        """Raw counts, genes x samples. ids: see data.map_rows (default: detect)."""
        Y, rows, cols, symbols, dropped = data.read_counts(path)
        remarks = normalize.check_counts(Y, cols)
        kept = self._metadata()
        self.clear()
        self.Y, self.cols, self.source, self.remarks = Y, cols, str(path), remarks
        self.given = Y, rows, symbols
        if dropped:
            self.remarks.append('Columns that are not samples were left out: ' + ', '.join(dropped))
        self.note(
            'raw counts loaded',
            file=path,
            genes=len(rows),
            samples=len(cols),
            zeros=f'{100 * (Y == 0).mean():.1f}%',
            genes_all_zero=int((Y == 0).all(1).sum()),
        )
        self.set_ids(ids)
        return self._metadata_back(kept)

    def set_ids(self, ids=None, species=None, use_entrez=None):
        """Give every row its NCBI Entrez Gene ID (ids: see data.map_rows; default: detect).
        species: 'human', 'mouse', 'rat', or 'auto' to find it from the IDs.

        use_entrez=True (default): all steps, for genes and for pathways, work with one row
        per Entrez Gene ID. If several rows of the file are the same gene, the row with the
        most reads is used; rows without an Entrez Gene ID are left out. False: the rows of
        the file are kept for the gene analysis; the pathways use the Entrez Gene IDs."""
        if species:
            self.species = None if species == 'auto' else species
        self.use_entrez = self.use_entrez if use_entrez is None else use_entrez
        X, rows, given = self.given
        e, y, self.kind, found = data.map_rows(ids, rows, self.db.folder, given, self.species)
        if found != self.db.species:
            self._species(found)
        w = np.nan_to_num(X).sum(1)
        links = data.links_for(e, rows, w)
        first = {r: i for i, r in enumerate(rows)}
        used = sorted(first[r] for r, _ in links)
        self.file_ids = e, y, set(used)
        self.remarks = [x for x in self.remarks if 'Entrez Gene ID' not in x]
        short = self.use_entrez and used
        k = used if short else range(len(rows))
        self.entrez, self.symbols = [e[i] for i in k], [y[i] for i in k]
        self.file_annot = data.describe(rows, e, y, self.kind, found, self.db.folder)
        self.annot = [self.file_annot[i] for i in k]
        self.names_in_file = [rows[i] for i in k]
        self.rows = self.entrez if short else list(rows)
        self.links = [(g, g) for g in self.entrez] if short else links
        if short and len(used) < len(rows):
            n = sum(1 for x in e if not x)
            self.remarks.append(
                f'{len(used):,} of {len(rows):,} rows are used, one per Entrez Gene ID'
                f' ({n:,} rows have none, {len(rows) - n - len(used):,} are further rows of a'
                ' gene).'
            )
        elif not used:
            self.remarks.append('No row name could be linked to an Entrez Gene ID.')
        X = X[used] if short else X
        if self.U is not None and self.Y is None:
            self.U = X
        else:
            self.Y = X
            self.batch = None
            self._new_counts()
            self.unsaved -= {k for k in ITEMS if k[:6] == 'batch_'}
        self.clear_genes()
        self.clear_metrics()
        self.drop_genes()
        self.unsaved.add('gene_annotation')
        self.note(
            'gene annotation',
            type=self.kind,
            species=found,
            genes='Entrez Gene ID' if short else 'row names of the file',
            linked=len(used),
            rows_in_file=len(rows),
        )
        return self

    def _species(self, name):
        """The built-in pathways of another species."""
        d = self.db
        source = d.source
        if source == 'original' and name != 'human':
            source = 'all'
            self.remarks.append('The original database is human only; the current one is used.')
        self.set_pathways(d.files, d.built_in, database=source, max_sub=d.max_sub, species=name)

    @property
    def id_head(self):
        """Name of the first column of the gene matrices."""
        return 'Entrez_ID' if self.rows is self.entrez else 'Gene'

    @property
    def id_third(self):
        return self.names_in_file if self.rows is self.entrez else self.entrez

    def mapping(self):
        """How the count matrix and the pathways are joined."""
        if getattr(self, '_genes', (None,))[0] is not self.db:
            self._genes = self.db, {
                i for r in self.db.rows for i in data.entrez_ids(r.link)
            }
        g = self._genes[1]
        t = (
            f'Genes are matched by {data.MAPPING}, in the count matrix and in all databases:'
            f' {len(g):,} genes in the pathways'
        )
        if self.links:
            t += f', {len(g & {x[1] for x in self.links}):,} of them in your data'
        return t + '.'

    def set_pathways(
        self,
        files=None,
        keep=True,
        repair=None,
        database=None,
        max_sub=annotation.MAX_SUB,
        species=None,
    ):
        """Pathway annotation: the built-in database (files=None) or files of your
        own (KEGG KGML, BioPAX Level 3, 12-column table), with or without it.
        database: see data.DATABASES (default: the one in use); max_sub: Reactome
        files, largest number of pathways inside a pathway (None: all pathways)."""
        self.repair = self.repair if repair is None else repair
        db = data.PathwayDB(
            self.db.folder,
            self.repair,
            files,
            keep,
            database or self.db.source,
            max_sub,
            species or self.db.species,
        )
        self.db = db
        self.clear_metrics(True)
        self.clear_genes('gsea')
        self.unsaved.discard('pathway_annotation')
        if db.files or self.repair:
            self.unsaved.add('pathway_annotation')
        self.quiet = {'pathway_check'}
        self.note(
            'pathway annotation',
            species=db.species,
            built_in=db.source if db.built_in else 'no',
            repaired=db.repaired,
            own='; '.join(f'{n} ({k}: {p} pathways, {i} interactions)' for n, k, p, i in db.formats)
            or 'none',
            pathways=len(db.names),
            genes_matched_by=data.MAPPING,
        )
        return self

    # ------------------------------------------------ batch effect (optional)
    @property
    def counts(self):
        """The counts that are normalized: batch-corrected if that was asked for."""
        return self.Y if self.batch is None else self.batch.counts

    def set_batch(self, column=None):
        """Metadata column with the known batch of every sample. It can be used in the
        model of the differential expression test; correct_batch() corrects the counts."""
        if column is not None:
            if column not in self.meta:
                raise ValueError(f'No metadata column {column}. Columns: ' + ', '.join(self.meta))
            v = self.meta[column]
            if '' in v:
                raise ValueError(
                    f'The batch is missing for {v.count("")} sample(s), e.g.'
                    f' {self.samples[v.index("")]}.'
                )
            if len(set(v)) < 2:
                raise ValueError(f'All samples have the same value in {column}.')
        self.batch_col = column
        self.note('batch column', column=column or 'none')
        return self

    def correct_batch(
        self,
        column=None,
        keep_condition=True,
        method='combat',
        progress=None,
        parametric=True,
        mean_only=False,
        reference=None,
    ):
        """Correct the raw counts for a known batch (batch.py). Normalization, sample
        QC, up/down states, pathway scores and heatmaps then start from the
        corrected counts; the raw counts stay in memory. Zero counts stay 0.
        method: 'combat', 'factors' or 'combat_seq' (see batch.py). For ComBat:
        parametric or non-parametric priors, mean_only (the spread is not adjusted),
        reference (a batch that stays as it is)."""
        if method not in batch.METHODS:
            raise ValueError('Methods: ' + ', '.join(batch.METHODS))
        if self.Y is None:
            raise ValueError('Load a raw count matrix first (Input, Data files).')
        if self.samples != self.cols:
            raise ValueError(
                'The pathway scores in memory cover only some samples. Calculate them for all'
                ' samples first.'
            )
        column = column or self.batch_col
        if not column:
            raise ValueError('Choose the metadata column with the batch.')
        self.set_batch(column)
        b = list(self.meta[column])
        c = list(self.S['Class']) if keep_condition else []
        batch.check(b, c)
        if not c and self.S['Class']:
            batch.separable(b, list(self.S['Class']), False)
        set_seed(self.seed)
        r = (
            batch.combat(self.Y, b, c, progress, parametric, mean_only, reference)
            if method == 'combat'
            else (batch.combat_seq if method == 'combat_seq' else batch.factors)(
                self.Y, b, c, progress
            )
        )
        if r is None:
            return None
        Z, G, P, k = r[:4]
        g = {'Batch': b} | ({'Condition': list(self.S['Class'])} if self.S['Class'] else {})
        q = []
        opt = (
            {}
            if method != 'combat'
            else {
                'priors': 'parametric' if parametric else 'non-parametric',
                'adjusted': 'mean' if mean_only else 'mean and spread',
                'reference_batch': reference or 'none',
            }
        )
        info = {
            'options': opt,
            'genes_corrected': int(k.sum()),
            'genes_unchanged': int((~k & (self.Y > 0).any(1)).sum()),
        }
        for X in (self.Y, Z):
            n = normalize.normalize_counts(X)
            q.append(qc.run(n.expression, n, self.cols, g))
            info.setdefault('explained', []).append(
                {w: batch.explained(n.expression, v) for w, v in g.items()}
            )
        self.batch = batch.Corrected(Z, column, b, c, sorted(set(b)), G, P, method, info, *q)
        self._new_counts()
        self.unsaved |= {
            'batch_counts',
            'batch_genes',
            'batch_summary',
            'batch_pca',
            'batch_explained',
        }
        e = info['explained']
        self.note(
            'batch effect corrected',
            method=batch.METHODS[method],
            **opt,
            column=column,
            batches=len(self.batch.levels),
            condition='kept' if c else 'not in the model',
            genes=info['genes_corrected'],
            unchanged=info['genes_unchanged'],
            variance_by_batch=(
                f"{100 * e[0]['Batch'][0]:.1f}% before, {100 * e[1]['Batch'][0]:.1f}% after"
            ),
        )
        return self.batch

    def undo_batch(self):
        """Back to the raw counts."""
        if self.batch is not None:
            self.batch = None
            self._new_counts()
            self.unsaved -= {k for k in ITEMS if k[:6] == 'batch_'}
            self.note('batch correction removed')
        return self

    def _new_counts(self):
        self.norm = self.X = self.U = self.fits = self.genes = None
        self.clear_metrics()
        self.clear_genes()
        self.drop_genes()
        self.drop_qc()
        self.unsaved -= NORM_ITEMS | {'expression', 'udp', 'udp_plot', 'fits'}

    def batch_changed(self):
        """True if the batch or the condition was edited after the correction."""
        b = self.batch
        return (
            b is not None
            and self.samples == self.cols
            and (
                self.meta.get(b.column) != b.batch
                or bool(b.condition)
                and self.S['Class'] != b.condition
            )
        )

    def normalize_all(self):
        """Library size, TMM and voom transformation of all genes. The up/down states and the
        pathway scores start from this matrix; the gene filter is not applied here."""
        if self.Y is None:
            raise ValueError('Load a raw count matrix first.')
        if self.norm is None:
            self.norm = n = normalize.normalize_counts(self.counts)
            self.X = n.expression
            self.unsaved.add('expression')
            self.note(
                'normalized',
                method='TMM + voom log2-CPM',
                genes=len(self.rows),
                counts='raw' if self.batch is None else 'batch-corrected',
                offset=f'{n.offset:.6f}',
                factors=f'{n.factors.min():.3f}-{n.factors.max():.3f}',
            )
        return self

    def normalize(self, low=10.0, size=None):
        """The matrix of the gene analysis: TMM normalization of the counts, gene filter on the
        normalized counts, voom transformation of the genes that are left.

        A gene is left out if its normalized count is below `low` (or it has no read) in
        `size` samples or more. size=None: the number of samples in the smallest condition.
        The results of the pathway analysis stay, because they use all genes."""
        if low < 0:
            raise ValueError('The limit for low normalized counts cannot be negative.')
        n = len(self.cols)
        if size is not None and not 1 <= size <= n:
            raise ValueError(f'The number of samples must lie between 1 and {n}.')
        self.normalize_all()
        rule = 'number' if size is not None else 'condition' if self._condition() else 'all'
        size = int(size) if size is not None else self._filter_size()
        N = normalize.normalized_counts(self.counts, self.norm.effective)
        keep, _ = normalize.gene_filter(N, size, low)
        if keep.sum() < 10:
            raise ValueError(
                f'Only {int(keep.sum())} genes would be left by the gene filter. Use a lower limit'
                ' or a larger number of samples.'
            )
        rows = np.where(keep)[0]
        old = self.genes
        if old is None or not np.array_equal(old.rows, rows):
            self.clear_genes()
            self.drop_genes()
            self.drop_qc()
            self.drop_gene_heatmap()
        self.genes = normalize.Genes(rows, self.norm.take(rows), float(low), size, rule)
        self.unsaved |= NORM_ITEMS
        self.remarks = [r for r in self.remarks if not r.startswith(project.OLDER)]
        self.note(
            'gene filter (gene analysis only)',
            low_normalized_count=f'below {low:g}',
            samples=size,
            samples_from=normalize.SIZE_RULES[rule],
            genes_kept=len(rows),
            genes_left_out=len(self.rows) - len(rows),
        )
        return self

    def _condition(self):
        """The condition of every sample; [] if there is none for all of them."""
        return self.S['Class'] if self.samples == self.cols else []

    def _filter_size(self):
        c = self._condition()
        return normalize.smallest_condition(c) if c else len(self.cols)

    def genes_missing(self):
        """'' if the matrix of the gene analysis is there and fits the conditions; otherwise
        what has to be done."""
        g = self.genes
        if g is None:
            return 'Normalize the counts first.'
        if g.rule != 'number' and self.samples == self.cols:
            try:
                k = self._filter_size()
            except ValueError:
                k = None
            if k != g.size:
                return (
                    f'The conditions were changed after the gene filter ({g.size} samples). Normalize'
                    ' again (Gene analysis, Normalize and transform).'
                )
        return ''

    def need_genes(self):
        m = self.genes_missing()
        if m:
            raise ValueError(m)

    def sample_qc(self, top=500, how='pearson', scale=False, color=None):
        """Sample QC on the normalized expression: heatmap of all samples against
        each other (how: 'pearson', 'spearman' or 'distance'), PCA from the `top`
        most variable genes, measures per sample. color: a name of groupings()."""
        self.need_genes()
        g = self.groupings()
        full = g if len(self.samples) == len(self.cols) else {}
        self.qc = q = qc.run(self.genes.norm.expression, self.norm, self.cols, full, top, how, scale)
        self.unsaved |= {'qc_table', 'qc_plot', 'qc_share'}
        self.qc_view(color)
        self.note(
            'sample QC',
            genes=len(self.genes.rows),
            similarity=how,
            pca_genes=q.top,
            scaled=scale,
            pc1=f'{100 * q.share[0]:.1f}%',
            pc2=f'{100 * q.share[1]:.1f}%',
            to_check=', '.join(c for c, f in zip(q.cols, q.flags) if f) or 'none',
        )
        return q

    def qc_view(self, color=None, labels=None):
        """Colors (a name of groupings()) and sample names of the QC pictures."""
        q = self.qc
        g = self.groupings()
        color = color if color in g else next(iter(g), None)
        v = g.get(color) if len(self.samples) == len(self.cols) else None
        few = len(q.cols) <= 30
        self.pca_view = dict(
            groups=v,
            by=color if v else None,
            names=(self.S['Label'] or q.cols) if (few if labels is None else labels) else None,
        )
        off = q.similarity[~np.eye(len(q.cols), dtype=bool)]
        n = [*(self.S['Label'] if len(self.S['Label']) == len(q.cols) else q.cols)]
        cat = v if v and len(set(v)) <= 12 else None
        self.heat['heatmap_samples'] = dict(
            X=q.similarity,
            rows=n,
            cols=n,
            classes=cat,
            cluster=True,
            title=f'Samples: {qc.SIMILARITY[q.how]} of the expression profiles',
            limits=(float(off.min()), float(off.max())),
            what='distance' if q.how == 'distance' else 'correlation',
        )
        self.unsaved |= {'heatmap_samples', 'qc_pca'}

    def updown(self, cfg=None, method='gamma', progress=None):
        """Up/down probabilities. method: 'gamma' or 'percentile' (min-max)."""
        cfg = cfg or gamma2.Settings(seed=self.seed)
        few = '' if method == 'percentile' else cfg.warning(len(self.cols))
        if few:
            raise ValueError(few)
        self.normalize_all()
        set_seed(self.seed)
        if method == 'percentile':
            U, fits = udp.percentile(self.X), None
        else:
            r = udp.udp_calc(self.X, cfg, self.norm.offset, self.n_jobs, progress)
            if r is None:
                return None
            U, fits = r
        if (U[self.norm.zero] != 0).any() or (self.X[self.norm.zero] != 0).any():
            raise RuntimeError('Internal check failed: a zero count did not stay 0.')
        self.U, self.fits, self.cfg, self.udp_file = U, fits, cfg, False
        self.clear_metrics(True)
        self.unsaved |= {'udp', 'udp_plot'}
        st = None if fits is None else fits['status']
        if fits is not None:
            self.unsaved.add('fits')
        self.note(
            'up/down probabilities',
            method=method,
            input=f'normalized expression (TMM + voom log2-CPM) of all {len(self.rows)} genes',
            **(vars(cfg) if fits is not None else {}),
            **(
                {
                    gamma2.STATUS[k].replace(' ', '_'): int((st == k).sum())
                    for k in gamma2.STATUS
                    if (st == k).any()
                }
                if fits is not None
                else {}
            ),
        )
        return self

    def load_udp(self, path, ids=None):
        """Use saved up/down values. If they fit the counts in memory (same genes and
        samples), the counts stay; otherwise a new analysis starts from this file."""
        U, rows, cols = data.read_matrix(path)
        if np.nanmin(U) < 0 or np.nanmax(U) > 1 + 1e-9:
            raise ValueError('UDP values must lie between 0 and 1. Is this the right file?')
        if self.rows and self.rows == rows and self.cols == cols and self.Y is not None:
            self.U, self.fits, self.udp_file = U, None, True
            self.clear_metrics(True)
            self.unsaved -= {'udp', 'udp_plot', 'fits'}
            self.note('UDP loaded', file=path, counts='kept')
            return self
        kept = self._metadata()
        self.clear()
        self.U, self.cols, self.source, self.udp_file = U, cols, str(path), True
        self.given = U, rows, None
        self.note('UDP loaded', file=path)
        self.set_ids(ids)
        return self._metadata_back(kept)

    def _metadata(self):
        return list(self.samples), self.S, self.meta, self.role, self.meta_wait, self.batch_col

    def _metadata_back(self, kept):
        """After new data: metadata of the same samples stay; a metadata file that was
        loaded before the data is matched now."""
        names, S, meta, role, wait, column = kept
        if names and names == self.samples and (meta or any(S.values())):
            self.S, self.meta, self.role, self.batch_col = S, meta, role, column
            self.unsaved.add('samples')
        elif wait:
            try:
                self.set_samples(wait)
                if wait['condition']:
                    self.designate('Class', wait['condition'])
            except ValueError as e:  # a file of other samples is dropped
                self.meta_wait = None
                self.remarks.append(
                    f'The metadata file does not fit these samples. {e}'
                    if not self.meta
                    else f'Condition not set. {e}'
                )
        return self

    # ------------------------------------------------------------ sample data
    def set_samples(self, table):
        """Sample metadata: a file with a header line (one column with the sample
        names, any other columns), or a dict of columns in sample order.
        Columns named Condition (or Class, Group, Treatment), Label, Value,
        Survival and Censor are designated at once; others with designate()."""
        # no data yet: matched when they are loaded
        wait = isinstance(table, dict) and isinstance(table.get('table'), tuple)
        file = table['file'] if wait else table
        if not isinstance(table, dict) and not self.samples:
            head, body = data._table(table)
            if len(head) < 2:
                raise ValueError(
                    'The sample file needs a header line, the sample names and at least one more'
                    ' column.'
                )
            low = {h.lower().strip(): h for h in reversed(head)}
            self.meta_wait = dict(
                file=str(table),
                table=(head, body),
                columns=[h for h in head if h],
                rows=len(body),
                condition=next((low[n] for n in KNOWN['Class'] if n in low), None),
            )
            return self
        if wait or not isinstance(table, dict):
            head, body = table['table'] if wait else data._table(table)
            want = self.samples
            c = max(range(len(head)), key=lambda j: len({b[j] for b in body} & set(want)))
            pos = {b[c]: b for b in body}
            miss = [x for x in want if x not in pos]
            if miss:
                raise ValueError(
                    f'No line for {len(miss)} sample(s) in the sample file, e.g. {miss[0]}. One'
                    ' column must hold the sample names of the count matrix.'
                )
            names = [h or f'column {j + 1}' for j, h in enumerate(head)]
            T = {names[j]: [pos[x][j] for x in want] for j in range(len(head)) if j != c}
            if not T:
                raise ValueError(
                    'The sample file needs a header line, the sample names and at least one more'
                    ' column.'
                )
            self.meta_wait = None
            self.meta = {k: v for k, v in T.items() if any(v)}
            self.S = {k: [] for k in COLUMNS}
            self.role = {}
            self.batch_col = self.batch_col if self.batch_col in self.meta else None
            low = {h.lower().strip(): h for h in reversed(list(self.meta))}
            for r, names in KNOWN.items():
                h = next((low[n] for n in names if n in low), None)
                if h:
                    try:
                        self.designate(r, h)
                    except ValueError:  # e.g. empty cells: left for the user to decide
                        self.S[r] = []
                        self.role.pop(r, None)
            self.unsaved.add('samples')
            self.note('sample metadata', file=file, columns=', '.join(self.meta))
            return self
        back = {v.lower(): k for k, v in HEADERS.items()} | {k.lower(): k for k in COLUMNS}
        for c, v in table.items():
            v = list(v)
            if v and len(v) != len(self.samples):
                raise ValueError(f'{len(v)} values for {len(self.samples)} samples in {c}.')
            if c.lower() in back:
                r = back[c.lower()]
                self.role.pop(r, None)
                self._role(r, v)
            elif v:
                self.meta[c] = ['' if x is None else str(x) for x in v]
            else:
                self.meta.pop(c, None)
        self.unsaved.add('samples')
        self.note('sample metadata', columns=', '.join(HEADERS[c] for c in COLUMNS if self.S[c]))
        return self

    def _role(self, r, v):
        """Store the values of one designation, checked."""
        v = [('%g' % x if isinstance(x, float) else str(x)).strip() for x in v]
        v = ['' if x in ('nan', 'NA') else x for x in v]
        if not any(v):
            self.S[r] = []
            return
        if r in ('Label', 'Class'):
            if r == 'Class' and '' in v:
                self.S[r] = []
                raise ValueError(
                    f'The condition is missing for {v.count("")} sample(s), e.g.'
                    f' {self.samples[v.index("")]}.'
                )
            self.S[r] = v
            return
        x = [data._num(q) for q in v]
        if all(q != q for q in x):
            raise ValueError(f'{HEADERS[r]} needs numbers.')
        self.S[r] = [float(q != 0) if r == 'Censor' and q == q else q for q in x]

    def designate(self, role, column=None):
        """Use a metadata column as Condition ('Class'), Label, Value, Survival or
        Censor in all later steps; column=None: no longer use one."""
        role = {'condition': 'Class'}.get(role.lower(), role)
        if self.meta_wait and not self.samples:
            if role != 'Class':
                raise ValueError('Load the data first (Input, Data files).')
            if column and column not in self.meta_wait['columns']:
                raise ValueError(
                    f'No metadata column {column}. Columns: ' + ', '.join(self.meta_wait['columns'])
                )
            self.meta_wait['condition'] = column
            return self
        if column and column not in self.meta:
            raise ValueError(f'No metadata column {column}. Columns: ' + ', '.join(self.meta))
        self._role(role, self.meta[column] if column else [])
        self.role[role] = column
        if not column:
            self.role.pop(role)
        self.unsaved.add('samples')
        self.note('designation', role=HEADERS[role], column=column or 'none')
        return self

    def name_condition(self, name, chosen):
        """Give the samples at these positions a condition name."""
        c = list(self.S['Class'] or [''] * len(self.samples))
        name = str(name).strip()
        if not name:
            raise ValueError('Enter a condition name.')
        for i in chosen:
            c[i] = name
        self.role.pop('Class', None)
        self.S['Class'] = c if '' not in c else []
        self.unsaved.add('samples')
        self.note('condition named', name=name, samples=len(list(chosen)))
        return c

    def groupings(self):
        """Columns by which samples can be colored: the condition first, then the metadata."""
        return ({'Condition': self.S['Class']} if self.S['Class'] else {}) | {
            k: v for k, v in self.meta.items() if v != self.S['Class']
        }

    # --------------------------------------------------------- pathway scores
    def model(self, k=None):
        pick = lambda X: X if k is None or X is None else X[:, k]
        return metrics.MoleculeModel(self.db, pick(self.U), self.rows, self.links, pick(self.X))

    def pathways(self, chosen=None, samples=None, progress=None):
        """Activity and consistency. chosen, samples: positions (default all)."""
        if self.U is None:
            raise ValueError('Calculate the up/down probabilities first.')
        k = list(range(len(self.cols))) if samples is None else list(samples)
        m = self.model(k)
        if not m.matched_rows:
            raise ValueError(
                'No row could be linked to an Entrez Gene ID. Check the gene annotation.'
            )
        set_seed(self.seed)
        r = metrics.calculate(self.db, m, chosen, progress)
        if r is None:
            return None
        cols = [self.cols[i] for i in k]
        old, was = self.S, self.samples
        if was != cols:
            at = {c: i for i, c in enumerate(was)}
            self.S = {
                c: [v[at[x]] for x in cols] if v and set(cols) <= set(at) else []
                for c, v in old.items()
            }
            self.meta = (
                {c: [v[at[x]] for x in cols] for c, v in self.meta.items()}
                if set(cols) <= set(at)
                else {}
            )
        self.clear_metrics(was == cols)
        self.A, self.C, self.names, self.mcols, self.R = (
            r['activity'],
            r['consistency'],
            r['names'],
            cols,
            r,
        )
        self.unsaved |= {
            'activity',
            'consistency',
            'coverage',
            'interaction_activity',
            'interaction_consistency',
            'scores_plot',
        }
        self.note(
            'pathway scores',
            pathways=len(self.names),
            samples=len(cols),
            interactions=len(r['interactions']),
            scored=int(r['coverage'][:, 1].sum()),
            scored_with_genes_skipped=int(r['coverage'][:, 3].sum()),
        )
        return self

    def explain(self, pathway, sample=0):
        """Activity and consistency of one pathway (position or name) in one sample, step by
        step: rows for explain.HEAD, and the largest difference from the program."""
        if self.U is None:
            raise ValueError('Calculate the up/down probabilities first.')
        i = self.db.index(pathway)
        j = self.cols.index(sample) if isinstance(sample, str) else sample
        names = [y or r for r, y in zip(self.rows, self.symbols or self.rows)]
        r, d = explain.explain(self.db, self.model([j]), i, 0, names)
        self.steps = self.db.names[i], self.cols[j], r
        self.unsaved.add('calculation')
        self.note('calculation shown', pathway=self.db.names[i], sample=self.cols[j], difference=d)
        return r, d

    def examples(self):
        """The worked examples: rows for explain.EXAMPLE_HEAD, and how many are not equal."""
        r, bad = explain.examples(self.db.folder)
        self.cases = r
        self.quiet.add('examples')
        return r, bad

    def load_metrics(self, paths):
        got = {('C' if 'con' in Path(f).stem.lower() else 'A'): data.read_matrix(f) for f in paths}
        a = next(iter(got.values()))
        for X, r, c in got.values():
            if r != a[1] or c != a[2]:
                raise ValueError('The two files have different pathways or samples.')
            if np.nanmin(X) < 0 or np.nanmax(X) > 1 + 1e-9:
                raise ValueError('Pathway scores must lie between 0 and 1.')
        self.clear_metrics()
        self.S = {k: [] for k in COLUMNS}
        self.meta = {}
        self.names, self.mcols = a[1], a[2]
        self.A, self.C = (got[k][0] if k in got else None for k in 'AC')
        self.note('pathway scores loaded', files=', '.join(map(str, paths)))
        return self

    def load_score(self, which, path):
        """One saved score file: which = 'activity' or 'consistency'."""
        X, r, c = data.read_matrix(path)
        if np.nanmin(X) < 0 or np.nanmax(X) > 1 + 1e-9:
            raise ValueError('Pathway scores must lie between 0 and 1.')
        if self.cols and not set(c) <= set(self.cols):
            raise ValueError('The samples of this file do not match the loaded expression data.')
        if self.names and self.from_file:
            if r != self.names or c != self.mcols:
                raise ValueError(
                    'This file has different pathways or samples than the other score file. Clear'
                    ' the scores first.'
                )
        else:
            old, was = self.S, self.samples
            self.clear_metrics(was == c)
            self.names, self.mcols, self.from_file = r, c, True
            if was != c:
                at = {x: i for i, x in enumerate(was)}
                self.S = {
                    k: [v[at[x]] for x in c] if v and set(c) <= set(at) else []
                    for k, v in old.items()
                }
                self.meta = (
                    {k: [v[at[x]] for x in c] for k, v in self.meta.items()}
                    if set(c) <= set(at)
                    else {}
                )
        setattr(self, 'A' if which == 'activity' else 'C', X)
        self.unsaved -= {'activity', 'consistency'}
        self.note('pathway scores loaded', which=which, file=path, pathways=len(r), samples=len(c))
        return (
            self._metadata_back(([], {}, {}, {}, self.meta_wait, None)) if self.meta_wait else self
        )

    def keep_network(self, name, net, sample=0):
        """Keep the text files of a network and its picture for one sample for saving."""

        def write(folder, stem=None):
            stem = stem or name
            done = net.write_text(folder, stem, structure=len(net.nodes) < 3000)[1]
            if len(net.nodes) < 3000:
                f = Path(folder) / stem / f'{stem}_network.png'
                figures.save(
                    f,
                    lambda fig: net.draw(
                        fig.add_axes([0.01, 0.01, 0.98, 0.9]), sample if net.samples else None
                    ),
                    (12, 8),
                    self.figure_width,
                )
                done.append(f)
            return done

        self.texts['network:' + name] = write
        self.nets[name] = net.rows, net.title, sample or 0, net.model is not None
        self.unsaved.add('network:' + name)

    def keep_gene(self, i):
        """Keep the profile of one gene (picture and table) for saving."""
        n = self.symbols[i] or self.rows[i]
        self.genes_kept[k := 'gene:' + re.sub(r'\W+', '_', n)] = i
        self.unsaved.add(k)
        return k

    # --------------------------------------------- tests and heatmaps
    def level(self, level):
        """Score matrices for 'pathway' or 'gene': (names, [(prefix, matrix)], samples)."""
        if level == 'pathway':
            return (
                self.names,
                [(k, X) for k, X in (('act:', self.A), ('con:', self.C)) if X is not None],
                self.mcols,
            )
        # genes: the normalized and transformed expression of the genes that passed the filter
        if self.genes_missing():
            return [], [], []
        c = self.samples
        at = {x: i for i, x in enumerate(self.cols)}
        k = [at[x] for x in c if x in at]
        X = self.genes.norm.expression
        if k != list(range(X.shape[1])):
            X = X[:, k]
        return [self.rows[i] for i in self.genes.rows], [('exp:', X)], c

    def gene_label(self, i):
        return (
            f'{self.symbols[i]} ({self.rows[i]})'
            if self.symbols[i] and self.symbols[i] != self.rows[i]
            else self.rows[i]
        )

    def test(
        self,
        kind,
        group1=None,
        group2=None,
        method='ttest',
        include=None,
        min_group=5,
        random_start=False,
        progress=None,
        cutoffs=(0.5, 0.5),
    ):
        """Rank the pathways. kind: 'class', 'value' or 'survival'.
        cutoffs (two conditions): a sample is active or consistent at or above
        these scores, for the contingency test; None: every pathway has its own cut-off,
        see analysis.states()."""
        names, mats, cols = self.level('pathway')
        set_seed(self.seed)
        S = self.S
        cl = S['Class']
        keep = (
            np.array([c in include for c in cl])
            if cl and include is not None and kind != 'class'
            else np.ones(len(cols), bool)
        )
        if not mats:
            raise ValueError('Calculate the pathway scores first.')
        M = np.vstack([X for _, X in mats])
        lab = [p + n for p, _ in mats for n in names]
        block = np.repeat(range(len(mats)), len(names))
        if kind == 'class':
            if len(set(cl)) < 2:
                raise ValueError('The condition needs at least two groups.')
            u = sorted(set(cl))
            a = [group1] if isinstance(group1, str) else list(group1 or [u[0]])
            b = (
                [group2]
                if isinstance(group2, str)
                else list(group2 or [x for x in u if x not in a][:1])
            )
            q = np.array(cl)
            x, y = np.isin(q, a), np.isin(q, b)
            if set(a) & set(b) or min(x.sum(), y.sum()) < 2:
                raise ValueError(
                    'Choose different conditions for the two groups, with at least 2 samples'
                    ' each.'
                )
            c = dict(zip(('act:', 'con:'), cutoffs or (None, None)))
            cut = {i: c[p] for i, (p, _) in enumerate(mats)}
            r = analysis.binary(
                M, lab, block, x, y, cols, ('/'.join(a), '/'.join(b)), method, cut
            )
        elif kind == 'value':
            if not S['Value']:
                raise ValueError('Enter Value in the sample metadata first.')
            r = analysis.correlation(M, lab, block, S['Value'], keep, cols)
        elif kind == 'survival':
            if not S['Survival'] or not S['Censor']:
                raise ValueError('Enter Survival and Censor in the sample metadata first.')
            r = analysis.survival(
                M,
                lab,
                block,
                S['Survival'],
                S['Censor'],
                keep,
                cols,
                min_group,
                self.seed if random_start else None,
                self.n_jobs,
                progress,
            )
            if r is None:
                return None
        else:
            raise ValueError(f'Unknown test: {kind}')
        # adjusted p values: Benjamini-Hochberg only
        r.columns = {c: v for c, v in r.columns.items() if 'Bonferroni' not in c}
        key = f'top_pathways_{r.test}'
        self.results[key] = r
        self.unsaved.add(key)
        if 'states' in r.extra:
            self.unsaved |= {
                k
                for k, m in (('activity_result', 'act:'), ('consistency_result', 'con:'))
                if self._has_states(m)
            } | {'state_counts'}
        self.note(
            'pathway test',
            test=r.test,
            rows=len(r.labels),
            samples=sum(len(h) - 1 for h in (r.header if r.test == 'binary' else r.header[:1])),
            best=r.names[0],
            **(
                {
                    'cutoff_active': cutoffs[0] if cutoffs else 'own for every pathway',
                    'cutoff_consistent': cutoffs[1] if cutoffs else 'own for every pathway',
                }
                if 'states' in r.extra
                else {}
            ),
        )
        return r

    def heatmap(
        self,
        level='pathway',
        use=(True, True),
        mode='variable',
        percent=5,
        chosen=None,
        columns=None,
        standardize=False,
        cluster=True,
    ):
        """Prepare a clustered heatmap; saved as 'heatmap_pathways' or 'heatmap_genes'."""
        names, mats, cols = self.level(level)
        gene = level == 'gene'
        if gene:  # genes: the normalized expression
            use = (False, True)
        pre = ('act:', 'con:') if level == 'pathway' else ('', 'exp:')
        k = list(range(len(cols))) if columns is None else list(columns)
        if not mats:
            raise ValueError(
                'Calculate the pathway scores first.'
                if level == 'pathway'
                else self.genes_missing()
            )
        if not k:
            raise ValueError('Choose at least one sample.')
        A, B = (dict(mats).get(p) for p in pre)
        A, B = (None if X is None else X[:, k] for X in (A, B))
        ix = heatmap.select_rows(A, B, use[0], use[1], mode, percent, chosen)
        m = len(names)
        if not len(ix):
            raise ValueError('No row without missing values is left with these settings.')
        if len(ix) > 5000:
            raise ValueError(
                f'{len(ix):,} rows are too many for a heatmap (limit 5,000). Choose a smaller'
                ' percentage.'
            )
        X = np.array([(A if j < m else B)[j % m] for j in ix])
        lab = [
            names[j % m]
            if level == 'pathway'
            else self.symbols[self.genes.rows[j % m]] or names[j % m]
            for j in ix
        ]
        q = self.S['Label'] or cols
        cl = self.S['Class']
        h = dict(
            X=X,
            rows=[
                (n if gene else pre[int(j >= m)] + n) for j, n in zip(ix, lab)
            ],
            cols=[q[j] for j in k],
            classes=[cl[j] for j in k] if cl else None,
            cluster=cluster,
            standardize=standardize,
            title='Pathway heatmap' if level == 'pathway' else 'Gene heatmap',
        )
        if gene:
            h['what'] = 'expression z-score' if standardize else 'expression'
        key = f'heatmap_{level}s'
        self.heat[key] = h
        self.unsaved.add(key)
        self.note('heatmap', level=level, rows=len(ix), samples=len(k))
        return h

    # ------------------------------------- differential expression test and GSEA
    def differential(
        self,
        group1=None,
        group2=None,
        span=None,
        keep_zero=False,
        lfc=1.0,
        fdr=0.05,
        use_batch=None,
    ):
        """Differential expression, group1 against group2 (the reference), with
        the limma-voom algorithm (limma.py), for the genes that passed the gene filter of
        normalize(). Library sizes and TMM factors are those of the normalization.

        use_batch: 'model' = raw counts, the batch is part of the linear model (the
        way limma recommends; default if a batch column is set); 'corrected' =
        batch-corrected counts; 'no' = raw counts, batch ignored."""
        use_batch = use_batch or ('model' if self.batch_col else 'no')
        if self.Y is None:
            raise ValueError('The differential expression test needs the raw counts (Input, Data files).')
        cl = self.S['Class']
        c = self.samples
        if len(set(cl)) < 2:
            raise ValueError(
                'Enter a condition with at least two groups first (Input, Sample metadata).'
            )
        u = sorted(set(cl))
        b = (
            [group2]
            if isinstance(group2, str)
            else list(
                group2
                or [
                    x for x in u if x not in ([group1] if isinstance(group1, str) else group1 or [])
                ][:1]
            )
        )
        a = (
            [group1]
            if isinstance(group1, str)
            else list(group1 or [x for x in u if x not in b][:1])
        )
        miss = (set(a) | set(b)) - set(u)
        if miss:
            raise ValueError(
                'No sample has the condition '
                + ', '.join(sorted(miss))
                + '. Conditions: '
                + ', '.join(u)
            )
        if set(a) & set(b):
            raise ValueError('Choose different conditions for the two groups.')
        at = {x: i for i, x in enumerate(self.cols)}
        k = [(at[x], 1 if q in a else 2, x) for x, q in zip(c, cl) if q in a or q in b]
        if self.genes is None:
            self.normalize()
        self.need_genes()
        set_seed(self.seed)
        if use_batch == 'model' and not self.batch_col:
            raise ValueError('Choose the batch column first (Input, Batch correction).')
        if use_batch == 'corrected' and self.batch is None:
            raise ValueError('Correct the batch effect first (Input, Batch correction).')
        if use_batch == 'model':
            self.set_batch(self.batch_col)
        v = dict(zip(c, self.meta[self.batch_col])) if use_batch == 'model' else None
        raw = use_batch != 'corrected' and self.batch is not None
        n = normalize.normalize_counts(self.Y) if raw else self.norm
        g, q = self.genes.rows, [x[0] for x in k]
        d = limma.deg(
            (self.Y if raw else self.counts)[np.ix_(g, q)],
            n.effective[q],
            [x[1] for x in k],
            g,
            self.rows,
            self.symbols,
            self.entrez,
            [x[2] for x in k],
            ('/'.join(a), '/'.join(b)),
            span,
            keep_zero,
            lfc,
            fdr,
            [v[x[2]] for x in k] if v else None,
            n.offset,
        )
        d.third, d.annot = [self.id_third[i] for i in d.rows], [self.annot[i] for i in d.rows]
        if use_batch == 'corrected':
            d.info['batch'] = 'corrected counts'
            v = dict(zip(self.cols, self.batch.batch))
            if not {v[x[2]] for x in k if x[1] == 1} & {v[x[2]] for x in k if x[1] == 2}:
                d.info['batch'] += ' (the groups share no batch: the p values are much too small)'
        self.clear_genes()
        self.deg, self.deg_shown = d, 0
        self.unsaved |= {'deg', 'volcano_deg', 'trend_deg'}
        self.quiet.add('scatter_deg')
        u = d.direction()
        self.note(
            'differential expression test',
            method='limma-voom algorithm',
            compared=d.group_names[0],
            reference=d.group_names[1],
            samples=len(k),
            **{q: f'{v:.6g}' if isinstance(v, float) else v for q, v in d.info.items()},
            lfc=lfc,
            fdr=fdr,
            up=int((u == 'up').sum()),
            down=int((u == 'down').sum()),
        )
        return d

    def show_gene(self, gene):
        """Choose the gene of the scatter plot: its rank in the table (0 is the best gene),
        its symbol, or the name of its row. Returns the rank."""
        d = self.deg
        if d is None:
            raise ValueError('Run the differential expression test first.')
        if isinstance(gene, str):
            t = gene.strip().lower()
            k = next(
                (
                    i
                    for names in (d.symbols, d.names, d.entrez)
                    for i, n in enumerate(names)
                    if n.lower() == t
                ),
                None,
            )
            if k is None:
                raise ValueError(
                    f'{gene.strip()} is not among the genes tested. It may have been left out by'
                    ' the gene filter.'
                )
            gene = k
        if int(gene) != self.deg_shown:
            self.deg_shown = int(gene)
            self.quiet.add('scatter_deg')
        return self.deg_shown

    def deg_heatmap(self, top=50, cluster=True):
        """Heatmap of the `top` genes with the smallest p values: those that pass
        the cut-offs, or, if none does, the best ones regardless of the cut-offs."""
        d = self.deg
        if d is None:
            raise ValueError('Run the differential expression test first.')
        i = np.where(d.direction() != '')[0]
        some = len(i) > 1
        i = (i if some else np.arange(len(d.names)))[: int(top)]
        o = np.argsort(d.group, kind='stable')
        at = dict(zip(self.samples, self.S['Label'] or self.samples))
        a, b = d.group_names
        h = dict(
            X=d.E[i][:, o],
            rows=[d.label(j) for j in i],
            cols=[at.get(d.samples[j], d.samples[j]) for j in o],
            classes=[d.group_names[d.group[j] - 1] for j in o],
            cluster=cluster,
            standardize=True,
            title=(
                f'Top {len(i)}'
                f' {"differential genes" if some else "genes by p value (none passes the cut-offs)"},'
                f' {a} against {b}'
            ),
        )
        self.heat['heatmap_deg'] = h
        self.unsaved.add('heatmap_deg')
        self.note('heatmap', level='differential expression test', rows=len(i), samples=len(o), selected=some)
        return h

    def gene_sets_for(self, path=None):
        """Gene sets and the gene IDs of the tested genes that match them:
        (names, sets, one ID per tested gene). path: a .gmt file with Entrez IDs,
        symbols or the row names of the count matrix; None: PathOlogist database."""
        d = self.deg
        if path:
            names, sets = gsea.read_gmt(path)
            have = set().union(*sets)
            up = {x.upper() for x in have}
            best = max(
                (
                    (sum(1 for x in v if x and x in have), n, v)
                    for n, v in (
                        ('Entrez', d.entrez),
                        ('row names', d.names),
                        ('names in the file', d.third or d.names),
                    )
                ),
                key=lambda q: q[0],
            )
            m = sum(1 for x in d.symbols if x and x.upper() in up)
            if m > best[0]:
                best = (m, 'symbols', [x.upper() for x in d.symbols])
                sets = [{x.upper() for x in g} for g in sets]
            return names, sets, best[2], best[1]
        names, sets = self.db.gene_sets()
        return names, [{str(x) for x in g} for g in sets], d.entrez, 'Entrez'

    def enrichment(self, path=None, rank='t', min_size=10, max_size=500, progress=None):
        """GSEA of all tested genes, ranked by the DEG statistic (gsea.RANKINGS)."""
        d = self.deg
        if d is None:
            raise ValueError('Run the differential expression test first.')
        names, sets, ids, kind = self.gene_sets_for(path)
        c = d.columns
        v = (
            np.sign(c['logFC']) * -np.log10(np.maximum(c['P.Value'], 1e-300))
            if rank == 'signed_p'
            else c[rank]
        )
        w = self.Y[d.rows].sum(1)
        best = {}
        # several rows of one gene: the row with most reads
        for i, g in enumerate(ids):
            if g and (g not in best or w[i] > w[best[g]]):
                best[g] = i
        k = sorted(best.values())
        set_seed(self.seed)
        r = gsea.run(
            v[k],
            [ids[i] for i in k],
            [d.symbols[i] or d.names[i] for i in k],
            names,
            sets,
            min_size,
            max_size,
            seed=self.seed,
            n_jobs=self.n_jobs,
            progress=progress,
        )
        if r is None:
            return None
        r.info.update(
            rank=rank,
            gene_ids=kind,
            gene_sets=str(path) if path else self.db.label,
            compared=d.group_names[0],
            reference=d.group_names[1],
        )
        self.clear_genes('gsea')
        self.gsea = r
        self.unsaved.add('gsea')
        s = r.columns['NES']
        self.note(
            'GSEA',
            method='multilevel, exponent 1, eps 1e-10',
            **r.info,
            activated=int((s > 0).sum()),
            suppressed=int((s < 0).sum()),
            adjusted_p_below_0_05=int((r.columns['p.adjust'] < 0.05).sum()),
        )
        return r

    def dotplots(self, which=('activated', 'suppressed'), top=20, by='NES'):
        """Prepare the dot plots of the `top` activated and suppressed gene sets
        (by |NES| or p value), whatever their p value."""
        if self.gsea is None:
            raise ValueError('Run the GSEA first.')
        for w in [which] if isinstance(which, str) else which:
            a = dict(sign=1 if w == 'activated' else -1, n=int(top), by=by)
            self.dots[w] = a
            self.unsaved.add(f'dotplot_{w}')
            self.note(
                'GSEA dot plot',
                sets=w,
                top=top,
                order=by,
                shown=len(self.gsea.top(a['sign'], top, by)),
            )
        return self.dots

    # ---------------------------------------------------------------- saving
    def available(self):
        """{key: description} of everything that is in memory and can be saved."""
        b = self.batch is not None
        have = dict(
            batch_counts=b,
            batch_genes=b,
            batch_summary=b,
            batch_pca=b,
            batch_explained=b,
            **{x: self.genes is not None for x in NORM_ITEMS},
            udp_plot=self.U is not None,
            qc_plot=self.qc is not None,
            qc_share=self.qc is not None,
            scores_plot=self.R is not None,
            trend_deg=self.deg is not None,
            qc_table=self.qc is not None,
            qc_pca=self.qc is not None,
            expression=self.norm is not None,
            gene_annotation=bool(self.rows),
            pathway_annotation=bool(self.db.files) or self.db.repaired > 0,
            pathway_check=True,
            udp=self.U is not None,
            fits=self.fits is not None,
            samples=any(self.S.values()) or bool(self.meta),
            activity=self.A is not None,
            consistency=self.C is not None,
            coverage=self.R is not None,
            activity_result=self._has_states('act:'),
            consistency_result=self._has_states('con:'),
            state_counts=self._has_states(''),
            calculation=self.steps is not None,
            examples=self.cases is not None,
            interaction_activity=self.R is not None,
            interaction_consistency=self.R is not None,
            deg=self.deg is not None,
            volcano_deg=self.deg is not None,
            scatter_deg=self.deg is not None,
            gsea=self.gsea is not None,
            dotplot_activated='activated' in self.dots,
            dotplot_suppressed='suppressed' in self.dots,
        )
        out = {k: ITEMS[k][1] for k in ITEMS if have[k]}
        if self.deg:
            out['scatter_deg'] += f': {self.deg.label(self.deg_shown)}'
        out.update({k: f'Top pathways: {TEST_NAMES[r.test]}' for k, r in self.results.items()})
        out.update({
            k: (
                {
                    'heatmap_pathways': 'Pathway',
                    'heatmap_genes': 'Gene',
                    'heatmap_deg': 'Differential gene',
                    'heatmap_samples': 'Sample QC: sample',
                }[k]
                + ' heatmap (picture and values)'
            )
            for k in self.heat
        })
        out.update({k: f'Network, picture and text files: {k[8:]}' for k in self.texts})
        out.update({k: f'Gene profile: {k[5:]} (picture and values)' for k in self.genes_kept})
        return out

    def _has_states(self, metric):
        r = self.results.get('top_pathways_binary')
        return r is not None and 'states' in r.extra and any(n.startswith(metric) for n in r.labels)

    def section(self, name):
        """The part of available() that belongs to one section (see SECTIONS)."""
        p = SECTIONS[name]
        return {
            k: t
            for k, t in self.available().items()
            if any(k == x or (x[-1] in ':_' and k.startswith(x)) for x in p)
        }

    def has_picture(self, key):
        """Does saving this result write a picture?"""
        return self.file_name(key).endswith('.png') or key in self.results or key in self.texts

    def file_name(self, key):
        """Usual name of the file."""
        if key == 'scatter_deg' and self.deg:
            d, i = self.deg, self.deg_shown
            n = re.sub(r'[^\w.-]+', '_', d.symbols[i] or d.names[i])
            return f'deg_scatter_{n}.png'
        return (
            ITEMS[key][0]
            if key in ITEMS
            else (
                f'{key}.png'
                if key in self.heat
                else (
                    f'single_pathways/{key[8:]}'
                    if key in self.texts
                    else f'gene_profile_{key[5:]}.png' if key in self.genes_kept else f'{key}.txt'
                )
            )
        )

    def target(self, key, name=None):
        """File name of a result: the usual one, or `name`. Tables always end in .txt and
        pictures in .png; what is typed as the ending is replaced."""
        usual = self.file_name(key)
        n = (name or '').strip()
        if not n:
            return usual
        if key in self.texts:
            n = n.split('/')[-1]
        if re.search(r'[<>:"/\\|?*\x00-\x1f]', n) or not n.strip('. '):
            raise ValueError(f'"{n}" cannot be used as a file name.')
        n = re.sub(r'\.(txt|tsv|csv|xls|xlsx|png|jpe?g|tiff?|pdf|svg)$', '', n, flags=re.I).rstrip('. ')
        if not n:
            raise ValueError('Enter a file name.')
        return f'single_pathways/{n}' if key in self.texts else n + Path(usual).suffix

    def targets(self, keys, names=None):
        """{key: file name} for save(); no name may be used twice."""
        names = names or {}
        out = {k: self.target(k, names.get(k)) for k in keys}
        seen = {}
        for k, n in out.items():
            if n.lower() in seen:
                raise ValueError(f'The file name {n} is used twice. Enter different names.')
            seen[n.lower()] = k
        return out

    def save(self, keys, folder, names=None):
        """Write the named results, and nothing else, to `folder` (plus run_info.txt,
        the record of settings and seed). names: {result: file name} for files that shall not
        have the usual name. Returns the files written."""
        keys = [keys] if isinstance(keys, str) else list(keys)
        have = self.available()
        if keys == ['all']:
            keys = list(have)
        bad = [k for k in keys if k not in have]
        if bad:
            raise ValueError('Not in memory: ' + ', '.join(bad) + '. Available: ' + ', '.join(have))
        to = self.targets(keys, names)
        d = Path(folder)
        d.mkdir(parents=True, exist_ok=True)
        done = []
        for k in keys:
            f = d / to[k]
            if k in self.results:
                done += analysis.write_result(f, self.results[k], self.db.category)
                p = f.with_name(f.stem + '_first.png')
                if self.results[k].names:
                    self._picture(
                        p,
                        plots.plot_result,
                        self.results[k],
                        0,
                        size=(10, 5),
                    )
                    done.append(p)
            elif k in self.heat:
                done += self._save_heat(f, k)
            elif k in self.texts:
                done += self.texts[k](f.parent, f.name)
            elif k in self.genes_kept:
                done += self._save_gene(f, self.genes_kept[k])
            elif k == 'qc_table':
                done += qc.write_table(f, self.qc)
            elif k == 'deg':
                done += limma.write_deg(f, self.deg)
            else:
                done += getattr(self, '_save_' + k)(f) or [f]
        for f in done:
            _missing(f)
        self.unsaved -= set(keys)
        self.quiet -= set(keys)
        self.note('saved', files=len(done), items=', '.join(f'{k} ({to[k]})' for k in keys))
        (d / 'run_info.txt').write_text(
            'Time\tStep\tDetails\n' + '\n'.join(self.notes) + '\n', encoding='utf-8'
        )
        return done + [d / 'run_info.txt']

    # ----------------------------------------------------------- project file
    def save_project(self, path):
        """All inputs, results and settings in one file (project.py)."""
        f = project.save(self, path)
        self.unsaved = set()
        return f

    def load_project(self, path):
        """Continue with a saved project; what was in memory is replaced."""
        project.load(self, path)
        set_seed(self.seed)
        return self

    def _save_gene_annotation(self, f):
        used = self.file_ids[2]
        analysis.write_table(
            f,
            ['Name_in_file', *data.GENE_HEAD, 'Used'],
            [
                [r, *g, 'yes' if i in used else 'no']
                for i, (r, g) in enumerate(zip(self.given[1], self.file_annot))
            ],
        )

    def _save_pathway_annotation(self, f):
        data.write_database(f, self.db)

    def _save_pathway_check(self, f):
        return data.write_check(f, self.db)

    def _save_gene(self, f, i):
        self._picture(f, plots.gene_profile, self, i, size=(11, 8))
        t = f.with_suffix('.txt')
        col = [('Count', self.Y), ('Expression', self.X), ('UDP', self.U)]
        col = [(n, X) for n, X in col if X is not None]
        t.write_text(
            '\t'.join(['Sample', *(n for n, _ in col)])
            + '\n'
            + ''.join(
                '\t'.join([c, *('%.6g' % X[i, j] for _, X in col)]) + '\n'
                for j, c in enumerate(self.cols)
            ),
            encoding='utf-8',
        )
        return [f, t]

    def _save_expression(self, f):
        data.write_matrix(f, self.X, self.rows, self.cols, self.id_head)

    def _save_expression_genes(self, f):
        g = self.genes
        rows = [self.rows[i] for i in g.rows]
        data.write_matrix(f, g.norm.expression, rows, self.cols, self.id_head)

    def _save_logcpm(self, f):
        g = self.genes
        rows = [self.rows[i] for i in g.rows]
        data.write_matrix(f, g.norm.logcpm, rows, self.cols, self.id_head)

    def _save_counts_norm(self, f):
        N = normalize.normalized_counts(self.counts, self.norm.effective)
        data.write_matrix(f, N, self.rows, self.cols, self.id_head)

    def _save_gene_filter(self, f):
        g = self.genes
        N = normalize.normalized_counts(self.counts, self.norm.effective)
        keep, off = normalize.gene_filter(N, g.size, g.low)
        normalize.write_filter(
            f,
            N,
            off,
            keep,
            self.S['Class'] if self.samples == self.cols else [],
            [[x or 'NA' for x in g] for g in self.annot],
            data.GENE_HEAD,
        )

    def _save_udp(self, f):
        data.write_matrix(f, self.U, self.rows, self.cols, self.id_head)

    def _save_activity(self, f):
        data.write_matrix(f, self.A, self.names, self.mcols, 'Pathway')

    def _save_consistency(self, f):
        data.write_matrix(f, self.C, self.names, self.mcols, 'Pathway')

    def _save_interaction_activity(self, f):
        metrics.write_interactions(f, self.R['interactions'], 'activity', self.mcols)

    def _save_interaction_consistency(self, f):
        metrics.write_interactions(f, self.R['interactions'], 'consistency', self.mcols)

    def _save_libraries(self, f):
        n = self.norm
        f.write_text(
            'Sample\tLibrary_size\tTMM_factor\tEffective_library_size\tZero_genes\n'
            + ''.join(
                f'{c}\t{l:.10g}\t{t:.10g}\t{l * t:.10g}\t{z}\n'
                for c, l, t, z in zip(self.cols, n.library, n.factors, n.zero.sum(0))
            ),
            encoding='utf-8',
        )

    def _save_samples(self, f):
        s = self.samples
        g = lambda v: '%g' % v if isinstance(v, float) else str(v)
        X = {HEADERS[c]: [g(x) for x in self.S[c]] if self.S[c] else [''] * len(s) for c in COLUMNS}
        X.update({
            (k if k not in X else k + ' (metadata)'): v
            for k, v in self.meta.items()
            if k not in self.role.values()
        })
        f.write_text(
            '\t'.join(['Sample', *X])
            + '\n'
            + ''.join('\t'.join([s[i], *(v[i] for v in X.values())]) + '\n' for i in range(len(s))),
            encoding='utf-8',
        )

    def _save_batch_counts(self, f):
        data.write_matrix(f, self.batch.counts, self.rows, self.cols, self.id_head, '%.0f')

    def _save_batch_genes(self, f):
        b = self.batch
        with open(f, 'w', encoding='utf-8') as q:
            q.write(
                '\t'.join([
                    *data.GENE_HEAD,
                    *(f'Effect_log2_{x}' for x in b.levels),
                    *(
                        {'combat': 'Spread_ratio_', 'combat_seq': 'Dispersion_'}.get(
                            b.method, 'Unshrunken_log2_'
                        )
                        + x
                        for x in b.levels
                    ),
                    'Corrected',
                ])
                + '\n'
            )
            for i, g in enumerate(self.annot):
                k = b.factor[i, 0] == b.factor[i, 0]
                q.write(
                    '\t'.join([
                        *(x or 'NA' for x in g),
                        *('%.6g' % x if k else 'NA' for x in (*b.factor[i], *b.second[i])),
                        'yes' if k else 'no',
                    ])
                    + '\n'
                )

    def _save_batch_summary(self, f):
        b = self.batch
        r, c, T = batch.cross_table(b.batch, b.condition)
        e = b.info['explained']
        f.write_text(
            '\t'.join(['Batch', *c])
            + '\n'
            + ''.join('\t'.join([x, *map(str, t)]) + '\n' for x, t in zip(r, T)),
            encoding='utf-8',
        )
        t = f.with_name(
            'batch_effect_variance.txt'
            if f.name == ITEMS['batch_summary'][0]
            else f.stem + '_variance.txt'
        )
        t.write_text(
            'Explained_by\tPercent_before\tPercent_after\tPercent_by_chance\n'
            + ''.join(
                f'{w}\t{100 * e[0][w][0]:.4g}\t{100 * e[1][w][0]:.4g}\t{100 * e[0][w][1]:.4g}\n'
                for w in e[0]
            ),
            encoding='utf-8',
        )
        return [f, t]

    def _save_batch_pca(self, f):
        self._picture(
            f, plots.batch_pca, self.batch, dict(self.groupings()).get('Condition'), size=(12, 10)
        )

    def _save_batch_explained(self, f):
        self._picture(f, plots.batch_explained, self.batch, size=(9, 4.2))

    def _save_norm_plot(self, f):
        self._picture(
            f,
            plots.normalized_overview,
            self.counts[self.genes.rows],
            self.genes.norm,
            self.cols,
            'Raw counts' if self.batch is None else 'Batch-corrected counts',
        )

    def _save_norm_check(self, f):
        self._picture(f, plots.normal_check, self.genes.norm, size=(12, 5))

    def _save_norm_factors(self, f):
        self._picture(f, plots.factor_overview, self.norm, self.cols, size=(11, 5))

    def _save_udp_plot(self, f):
        self._picture(
            f,
            plots.udp_overview,
            self.U,
            None if self.fits is None else self.fits['status'],
            gamma2.STATUS,
            size=(11, 5),
        )

    def _save_scores_plot(self, f):
        self._picture(f, plots.metrics_overview, self.R, size=(11, 5))

    def _save_trend_deg(self, f):
        self._picture(f, plots.voom_trend, self.deg, size=(8, 5.6))

    def _save_qc_plot(self, f):
        self._picture(f, plots.qc_bars, self.qc, size=(11, 6.5))

    def _save_qc_share(self, f):
        self._picture(f, plots.pca_share, self.qc, size=(10.5, 5.6))

    def _save_qc_pca(self, f):
        self._picture(f, plots.pca_both, self.qc, size=(13, 6), **self.pca_view)

    def _save_coverage(self, f):
        f.write_text(
            'Pathway\tInteractions\tScored_activity\tScored_consistency\tScored_with_genes_skipped\n'
            + ''.join(
                '\t'.join(map(str, [n, *c])) + '\n'
                for n, c in zip(self.R['names'], self.R['coverage'])
            ),
            encoding='utf-8',
        )

    def _save_activity_result(self, f):
        self._pathway_table(f, 'act:')

    def _save_consistency_result(self, f):
        self._pathway_table(f, 'con:')

    def _save_state_counts(self, f):
        analysis.write_table(f, *analysis.count_table(self.results['top_pathways_binary']))

    def _pathway_table(self, f, metric):
        r = self.results['top_pathways_binary']
        analysis.write_table(f, *analysis.result_table(r, metric, self.db.category))

    def _save_calculation(self, f):
        p, c, r = self.steps
        explain.write(f, ['Pathway', 'Sample', *explain.HEAD], [[p, c, *x] for x in r])

    def _save_examples(self, f):
        explain.write(f, explain.EXAMPLE_HEAD, self.cases)

    def _save_fits(self, f):
        t = self.fits
        off = self.norm.offset if self.norm else 0.0
        k = (~self.norm.zero).sum(1)
        mean = np.where(
            k > 0, np.where(self.norm.zero, 0, self.norm.logcpm).sum(1) / np.maximum(k, 1), np.nan
        )
        with open(f, 'w', encoding='utf-8') as q:
            q.write(
                '\t'.join(data.GENE_HEAD)
                + '\tGammas\tCall\tState_one_gamma\tZero_samples\tMean_log2CPM_nonzero\tBIC_one\tBIC_two\tAIC_one\tAIC_two\tOverlap\tShape_one\tScale_one\tShape_down\tScale_down\tWeight_down\tShape_up\tScale_up\tWeight_up\tMean_down_log2CPM\tMean_up_log2CPM\n'
            )
            for i, g in enumerate(self.annot):
                a, b, w = t['shape'][i], t['scale'][i], t['weight'][i]
                st = int(t['status'][i])
                one = st in gamma2.ONE or st == 3
                q.write(
                    '\t'.join([
                        *(x or 'NA' for x in g),
                        '2' if st == 0 else '1' if st in gamma2.ONE else '0',
                        gamma2.STATUS[st],
                        ('up' if self.U[i].max() > 0 else 'down') if one else 'NA',
                        str(t['zeros'][i]),
                        *(
                            '%.6g' % x
                            for x in (
                                mean[i],
                                t['bic1'][i],
                                t['bic2'][i],
                                t['aic1'][i],
                                t['aic2'][i],
                                t['overlap'][i],
                                t['shape1'][i],
                                t['scale1'][i],
                                a[0],
                                b[0],
                                w[0],
                                a[1],
                                b[1],
                                w[1],
                                a[0] * b[0] - off,
                                a[1] * b[1] - off,
                            )
                        ),
                    ])
                    + '\n'
                )

    def _save_heat(self, f, key):
        """Picture and values, in the order of the picture. The first columns name the
        rows: the score and the pathway, the gene, or the sample."""
        h = self.heat[key]
        _, M, ro, co = figures.save(
            f, lambda fig: heatmap.draw(fig, **h), (12, 9), self.figure_width
        )
        t = f.with_name(f.stem + '_values.txt')
        n = [h['rows'][i] for i in ro]
        what = {
            'heatmap_samples': 'Sample',
            'heatmap_deg': 'Gene',
            'heatmap_genes': 'Gene',
        }.get(key, 'Metric\tPathway')
        data.write_matrix(
            t,
            h['X'][ro][:, co],
            (
                [
                    f'{analysis.METRICS.get(x[:4], "score")}\t{x[4:] if x[:4] in analysis.METRICS else x}'
                    for x in n
                ]
                if '\t' in what
                else n
            ),
            [h['cols'][i] for i in co],
            what,
        )
        return [f, t]

    def _picture(self, f, fn, *a, size=(10, 7.5), **q):
        def draw(fig):
            fig.set_layout_engine('none' if fn is plots.gsea_dotplot else 'constrained')
            fn(fig, *a, **q)

        figures.save(f, draw, size, self.figure_width)

    def _save_volcano_deg(self, f):
        self._picture(f, plots.volcano, self.deg)

    def _save_scatter_deg(self, f):
        self._picture(f, plots.deg_scatter, self.deg, self.deg_shown, size=(10, 6))

    def _save_gsea(self, f):
        gsea.write_gsea(f, self.gsea)

    def _save_dotplot_activated(self, f):
        self._picture(f, plots.gsea_dotplot, self.gsea, **self.dots['activated'])

    def _save_dotplot_suppressed(self, f):
        self._picture(f, plots.gsea_dotplot, self.gsea, **self.dots['suppressed'])
