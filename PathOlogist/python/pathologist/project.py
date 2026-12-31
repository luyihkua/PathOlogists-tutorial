"""Project file: everything of one analysis in a single file.

The file holds the inputs (count matrix as it was read, sample metadata, gene annotation,
pathway annotation), every result that is in memory, the settings, the seed and
the record of the steps. After loading, the analysis continues where it was saved; nothing
is calculated again.

It is a MATLAB data file (.mat, version 7), so the Python and the MATLAB version of the
program read each other's projects. Matrices are ordinary numeric variables. A list of
texts is stored as UTF-8 bytes (uint8) in which every entry ends with a line feed; tables of
text have tabs between the columns. 'settings' is such a table: name, value. Positions
(rows, genes) are counted from 1. A variable that is missing means: not in memory.
"""

import datetime
import os
from pathlib import Path

import numpy as np

from . import __version__, analysis, batch, data, gamma2, gsea, limma, network, normalize, qc

FORMAT = 'PathOlogist project'
VERSION = 1
SUFFIX = '.mat'
LIMIT = 2**31 - 1024  # bytes in one variable of this file type
KINDS = dict(zip(('auto', 'ensembl', 'symbol', 'entrez'), data.ID_TYPES))
FITS = [
    'status',
    'overlap',
    'bic1',
    'bic2',
    'aic1',
    'aic2',
    'shape',
    'scale',
    'weight',
    'shape1',
    'scale1',
    'shift',
    'zeros',
]
SCORE = {
    'binary': ('group',),
    'correlation': ('values',),
    'survival': ('time', 'censor', 'groups'),
}
STATES = ('ok', 'p', 'on1', 'on2', 'cutoff')


# ---------------------------------------------------------------- variables
def _clean(x):
    return ' '.join(('' if x is None else str(x)).replace('\r', '\n').split('\n'))


def _pack(items):
    return np.frombuffer(''.join(_clean(x) + '\n' for x in items).encode('utf-8'), np.uint8)


def _unpack(b):
    t = np.asarray(b, np.uint8).ravel(order='F').tobytes().decode('utf-8')
    return t.split('\n')[:-1]


class Writer:
    def __init__(self):
        self.v, self.k = {}, []

    def set(self, name, value):
        if value is None:
            return
        if isinstance(value, (bool, np.bool_)):
            value = int(value)
        elif isinstance(value, (float, np.floating)):
            value = '%.17g' % value
        self.k.append(f'{name}\t{_clean(value)}')

    def text(self, name, items):
        self.v[name] = _pack(items)

    def table(self, name, rows):
        self.text(name, ('\t'.join(map(_clean, r)) for r in rows))

    def num(self, name, x, dtype=float):
        x = np.asarray(x, dtype)
        if x.nbytes > LIMIT:
            raise ValueError(
                f'{name} is too large for one project file ({x.nbytes / 1e9:.1f} GB; the limit is'
                ' 2.1 GB per table). Save the results of the sections instead.'
            )
        self.v[name] = x.reshape(-1, 1) if x.ndim == 1 else x


class Reader:
    def __init__(self, v):
        self.v = v
        self.k = dict((x.split('\t', 1) + [''])[:2] for x in self.text('settings'))

    def __contains__(self, name):
        return name in self.v

    def get(self, name, default=''):
        return self.k.get(name, default)

    def flag(self, name):
        return self.k.get(name, '0') not in ('0', '')

    def number(self, name, default=np.nan):
        x = self.k.get(name, '')
        return float(x) if x != '' else default

    def text(self, name):
        return _unpack(self.v[name]) if name in self.v else []

    def table(self, name, n):
        return [(x.split('\t') + [''] * n)[:n] for x in self.text(name)]

    def matrix(self, name, m=None):
        """Numbers; m: rows this table must have."""
        x = np.ascontiguousarray(self.v[name], float)
        if m is not None and x.shape[0] != m:
            raise ValueError(f'The project file is damaged: {name} has {x.shape[0]} rows, not {m}.')
        return x

    def vector(self, name, dtype=float):
        return np.asarray(self.v[name]).ravel(order='F').astype(dtype)


def _row(r):
    return (
        r.pw_name,
        r.pw,
        r.type,
        r.name,
        r.mol,
        r.link,
        r.state,
        r.ptm,
        r.loc,
        r.role,
        r.intxn,
        r.itype,
    )


# ------------------------------------------------------------------- saving
def _put_qc(w, q, p):
    w.num(p + 'similarity', q.similarity)
    w.num(p + 'scores', q.scores)
    w.num(p + 'share', q.share)
    w.num(p + 'genes', np.asarray(q.genes) + 1)
    w.num(p + 'measures', np.column_stack([np.asarray(v, float) for v in q.table.values()]))
    w.text(p + 'measure_names', q.table)
    w.text(p + 'flags', q.flags)
    w.table(p + 'links', ((c, i, t, '%.17g' % r, '%.17g' % v) for c, i, t, r, v in q.links))
    w.set(p + 'how', q.how)
    w.set(p + 'top', q.top)
    w.set(p + 'scale', q.scale)


def _put_input(w, s):
    if s.given:
        X, rows, symbols = s.given
        e, y, used = s.file_ids
        w.num('input_values', X)
        w.text('input_rows', rows)
        if symbols:
            w.text('input_symbols_given', symbols)
        w.text('input_entrez', e)
        w.text('input_symbols', y)
        w.num('input_used', [i in used for i in range(len(rows))], np.uint8)
        w.set('input_type', 'counts' if s.Y is not None else 'udp')
        w.set('one_row_per_gene', s.rows is s.entrez)
        w.text('genes', s.rows)
        w.text('entrez', s.entrez)
        w.text('symbols', s.symbols)
        w.text('names_in_file', s.names_in_file)
        w.table('input_annotation', s.file_annot)
        w.table('links', s.links)
        w.text('samples', s.cols)
        back = {v: k for k, v in KINDS.items()}
        w.set('gene_ids', back.get(s.kind, s.kind))
    w.set('source', s.source)
    w.set('species', s.species)
    w.set('use_entrez', s.use_entrez)
    w.text('remarks', s.remarks)


def _put_metadata(w, s):
    if s.meta:
        w.text('metadata_columns', s.meta)
        w.text('metadata_values', (x for v in s.meta.values() for x in v))
    for r, c in s.role.items():
        w.set('role.' + r, c)
    for r in ('Label', 'Class'):
        if s.S[r]:
            w.text('sample_' + ('label' if r == 'Label' else 'condition'), s.S[r])
    for r in ('Value', 'Survival', 'Censor'):
        if s.S[r]:
            w.num('sample_' + r.lower(), s.S[r])
    if s.meta_wait:
        w.table('metadata_file', [s.meta_wait['table'][0], *s.meta_wait['table'][1]])
        w.set('metadata_file', s.meta_wait['file'])
        w.set('metadata_condition', s.meta_wait['condition'])
    w.set('batch_column', s.batch_col)


def _put_pathways(w, d):
    w.table('pathway_table', map(_row, d.rows))
    w.table('pathway_list', zip(d.names, d.nums))
    w.table('pathway_own', ((n, k) for k, n in d.own.items()))
    w.table('pathway_own_categories', d.own_categories.items())
    w.text('pathway_files', d.files)
    w.table('pathway_formats', d.formats)
    w.table('pathway_skipped', ((n, *v) for n, v in d.skipped.items()))
    for k in ('source', 'species', 'label', 'no_id', 'repaired', 'built_in'):
        w.set('pathways.' + k, getattr(d, k))
    w.set('pathways.max_sub', '' if d.max_sub is None else d.max_sub)


def _put_batch(w, b):
    if b is None:
        return
    w.num('batch_counts', b.counts)
    w.num('batch_factor', b.factor)
    w.num('batch_second', b.second)
    w.text('batch_levels', b.levels)
    w.text('batch_of_sample', b.batch)
    w.text('batch_condition', b.condition)
    a, z = b.info['explained']
    w.text('batch_names', a)
    w.num('batch_share', [[a[n][0], z[n][0], a[n][1]] for n in a])
    w.set('batch.method', b.method)
    w.set('batch.column', b.column)
    w.set('batch.corrected', b.info['genes_corrected'])
    w.set('batch.unchanged', b.info['genes_unchanged'])
    for k, v in b.info['options'].items():
        w.set('batch.option.' + k, v)
    _put_qc(w, b.before, 'before_')
    _put_qc(w, b.after, 'after_')


def _put_expression(w, s):
    if s.norm is not None:
        w.num('expression', s.norm.expression)
        w.num('voom_log2cpm', s.norm.logcpm)
        w.num('library_size', s.norm.library)
        w.num('tmm_factor', s.norm.factors)
        w.set('offset', float(s.norm.offset))
    if s.genes is not None:
        w.num('gene_analysis_rows', np.asarray(s.genes.rows) + 1)
        w.set('gene_filter.low', float(s.genes.low))
        w.set('gene_filter.samples', int(s.genes.size))
        w.set('gene_filter.rule', s.genes.rule)
    if s.U is not None:
        w.num('udp', s.U)
        w.set('udp_from_file', s.udp_file)
        for k, v in vars(s.cfg).items():
            w.set('udp.' + k, v)
    if s.fits is not None:
        for k in FITS:
            w.num('fit_' + k, s.fits[k])
    if s.qc is not None:
        _put_qc(w, s.qc, 'qc_')
        v = s.pca_view
        if v.get('groups'):
            w.text('qc_groups', v['groups'])
            w.set('qc_by', v['by'])
        if v.get('names'):
            w.text('qc_names', v['names'])


def _put_scores(w, s):
    if not s.names:
        return
    w.text('pathway_names', s.names)
    w.text('score_samples', s.mcols)
    w.set('scores_from_file', s.from_file)
    if s.A is not None:
        w.num('activity', s.A)
    if s.C is not None:
        w.num('consistency', s.C)
    if s.R is not None:
        w.num('coverage', s.R['coverage'])
        i = s.R['interactions']
        n = len(s.mcols)
        w.table('interactions', (x[0] for x in i))
        w.num('interaction_activity', np.array([x[1] for x in i]).reshape(-1, n))
        w.num('interaction_consistency', np.array([x[2] for x in i]).reshape(-1, n))


def _put_deg(w, s):
    d = s.deg
    if d is None:
        return
    w.num('deg_rows', np.asarray(d.rows) + 1)
    w.text('deg_columns', d.columns)
    w.num('deg_table', np.column_stack(list(d.columns.values())))
    w.num('deg_values', d.E)
    w.num('deg_group', d.group)
    w.text('deg_group_names', d.group_names)
    w.text('deg_samples', d.samples)
    for k in ('x', 'y', 'line_x', 'line_y'):
        w.num('deg_trend_' + k, d.trend[k])
    for k, v in d.info.items():
        w.set('deg.' + k, v)
    w.set('deg.lfc', float(d.lfc))
    w.set('deg.fdr', float(d.fdr))


def _put_gsea(w, s):
    g = s.gsea
    if g is None:
        return
    w.text('gsea_names', g.names)
    w.text('gsea_columns', g.columns)
    w.num('gsea_table', np.column_stack([np.asarray(v, float) for v in g.columns.values()]))
    w.text('gsea_leading', g.leading)
    for k in ('core', 'members'):
        v = getattr(g, k)
        w.num(f'gsea_{k}', np.concatenate(v) + 1)
        w.num(f'gsea_{k}_size', [len(x) for x in v])
    w.num('gsea_statistic', g.stats)
    w.text('gsea_genes', g.genes)
    w.text('gsea_symbols', g.symbols)
    for k, v in g.info.items():
        w.set('gsea.' + k, v)
    for k, v in s.dots.items():
        w.set('dotplot.' + k, f"{v['n']} {v['by']}")


def _put_tests(w, s):
    for key, r in s.results.items():
        p = f'test_pathway_{r.test}_'
        w.text(p + 'labels', r.labels)
        w.num(p + 'order', np.asarray(r.order) + 1)
        w.text(p + 'columns', r.columns)
        w.num(p + 'table', np.column_stack([np.asarray(v, float) for v in r.columns.values()]))
        x = r.extra
        for k in SCORE[r.test]:
            w.num(p + k, x[k])
        w.text(p + 'samples', [q for h in _heads(r) for q in h[1:]])
        if r.test == 'binary':
            w.text(p + 'group_names', x['group_names'])
        if 'states' in x:
            for k in STATES:
                w.num(p + 'state_' + k, x['states'][k])


def _heads(r):
    return r.header if r.test == 'binary' else r.header[:1]


def _put_kept(w, s):
    for k, h in s.heat.items():
        w.num(k + '_x', h['X'])
        w.text(k + '_rows', h['rows'])
        w.text(k + '_columns', h['cols'])
        if h.get('classes'):
            w.text(k + '_groups', h['classes'])
        if h.get('limits'):
            w.num(k + '_limits', h['limits'])
        w.set(k + '.title', h['title'])
        w.set(k + '.cluster', h['cluster'])
        w.set(k + '.standardize', h.get('standardize', False))
        w.set(k + '.what', h.get('what'))
    if s.genes_kept:
        w.table('kept_genes', ((k[5:], i + 1) for k, i in s.genes_kept.items()))
    for i, (n, (rows, title, sample, model)) in enumerate(s.nets.items(), 1):
        w.table(f'network_{i}', map(_row, rows))
        for k, v in dict(
            name=n, title=title, sample=sample + 1, scores=model
        ).items():
            w.set(f'network_{i}.{k}', v)
    if s.steps is not None:
        w.set('calculation.pathway', s.steps[0])
        w.set('calculation.sample', s.steps[1])


def save(s, path):
    """Write the session `s` to one file. An existing file is replaced only when the new
    one is complete."""
    from scipy.io import savemat

    path = Path(path)
    if path.suffix.lower() != SUFFIX:
        path = path.with_name(path.name + SUFFIX)
    w = Writer()
    w.set('format', FORMAT)
    w.set('format_version', VERSION)
    w.set('program', f'PathOlogist {__version__} (Python)')
    w.set('saved', f'{datetime.datetime.now():%Y-%m-%d %H:%M:%S}')
    w.set('seed', s.seed)
    _put_input(w, s)
    _put_metadata(w, s)
    _put_pathways(w, s.db)
    _put_batch(w, s.batch)
    _put_expression(w, s)
    _put_scores(w, s)
    _put_deg(w, s)
    _put_gsea(w, s)
    _put_tests(w, s)
    _put_kept(w, s)
    s.note('project saved', file=path)
    w.text('log', s.notes)
    w.text('settings', w.k)
    t = path.with_name(path.name + '.part')
    try:
        with open(t, 'wb') as f:
            savemat(f, w.v, do_compression=True)
        os.replace(t, path)
    finally:
        t.unlink(missing_ok=True)
    return path


# ------------------------------------------------------------------ loading
def read(path):
    """The variables of a project file, checked."""
    from scipy.io import loadmat

    path = Path(path)
    with open(path, 'rb') as f:
        first = f.read(8)
    if first[:4] == b'\x89HDF':
        raise ValueError(f'{path.name} is not a project file of this program.')
    try:
        r = Reader(loadmat(path))
    except Exception as e:
        raise ValueError(
            f'{path.name} is not a project file, or it is not complete ({type(e).__name__}).'
        ) from None
    if r.get('format') != FORMAT:
        raise ValueError(f'{path.name} is not a project file of this program.')
    if r.number('format_version') > VERSION:
        raise ValueError(
            f'{path.name} was saved by a newer version ({r.get("program")}). Update the program.'
        )
    return r


def _get_qc(r, p, cols):
    t = r.matrix(p + 'measures', len(cols))
    how = r.get(p + 'how')
    return qc.QC(
        similarity=r.matrix(p + 'similarity', len(cols)),
        how=how,
        scores=r.matrix(p + 'scores', len(cols)),
        share=r.vector(p + 'share'),
        genes=r.vector(p + 'genes', int) - 1,
        table={n: t[:, j] for j, n in enumerate(r.text(p + 'measure_names'))},
        flags=r.text(p + 'flags'),
        links=[
            (c, int(i), t, float(a), float(b)) for c, i, t, a, b in r.table(p + 'links', 5)
        ],
        cols=list(cols),
        top=int(r.number(p + 'top')),
        scale=r.flag(p + 'scale'),
    )


def _get_pathways(r, d, folder):
    """data.PathwayDB without its files."""
    d.folder = folder
    d.rows, d.by_pw, d.by_intxn, d.by_mol = [], {}, {}, {}
    for x in r.table('pathway_table', 12):
        q = data.Row(x)
        d.rows.append(q)
        d.by_pw.setdefault(q.pw, []).append(q)
        d.by_intxn.setdefault(q.intxn, []).append(q)
        d.by_mol.setdefault(q.mol, []).append(q)
    L = r.table('pathway_list', 2)
    d.names, d.nums = [n for n, _ in L], [int(k) for _, k in L]
    d.own = {int(k): n for n, k in r.table('pathway_own', 2)}
    d.own_categories = dict(r.table('pathway_own_categories', 2))
    d.files = r.text('pathway_files')
    d.formats = [(n, k, int(a), int(b)) for n, k, a, b in r.table('pathway_formats', 4)]
    d.skipped = {n: tuple(map(int, v)) for n, *v in r.table('pathway_skipped', 4)}
    d.source, d.species, d.label = (
        r.get('pathways.' + k) for k in ('source', 'species', 'label')
    )
    d.no_id, d.repaired = (int(r.number('pathways.' + k, 0)) for k in ('no_id', 'repaired'))
    d.built_in = r.flag('pathways.built_in')
    x = r.get('pathways.max_sub')
    d.max_sub = int(x) if x else None
    return d


def _get_input(r, s):
    s.source = r.get('source')
    s.species = r.get('species') or None
    s.use_entrez = r.flag('use_entrez')
    s.remarks = [x.removeprefix('Entrez: ') for x in r.text('remarks')]
    if 'input_values' not in r:
        return
    rows = r.text('input_rows')
    X = r.matrix('input_values', len(rows))
    s.cols = r.text('samples')
    if X.shape[1] != len(s.cols):
        raise ValueError('The project file is damaged: samples and values do not fit.')
    s.given = X, rows, r.text('input_symbols_given') or None
    used = np.where(r.vector('input_used', int))[0]
    s.file_ids = r.text('input_entrez'), r.text('input_symbols'), set(used.tolist())
    s.entrez, s.symbols, s.names_in_file = (
        r.text(k) for k in ('entrez', 'symbols', 'names_in_file')
    )
    short = r.flag('one_row_per_gene')
    s.rows = s.entrez if short else r.text('genes')
    s.links = [tuple(x) for x in r.table('links', 2)]
    k = r.get('gene_ids')
    s.kind = KINDS.get(k, k)
    # chromosome and description: not in projects of former versions
    s.file_annot = (
        [tuple(x) for x in r.table('input_annotation', 5)]
        if 'input_annotation' in r
        else data.describe(rows, *s.file_ids[:2], None, s.species or s.db.species, s.db.folder)
    )
    s.annot = [s.file_annot[i] for i in used] if short else s.file_annot
    if r.get('input_type') == 'counts':
        s.Y = X[used] if short else X


def _get_metadata(r, s):
    n = len(s.samples)
    names, v = r.text('metadata_columns'), r.text('metadata_values')
    if len(v) != n * len(names):
        raise ValueError('The project file is damaged: samples and metadata do not fit.')
    s.meta = {c: v[i * n : (i + 1) * n] for i, c in enumerate(names)}
    for q in s.S:
        k = 'sample_' + {'Class': 'condition'}.get(q, q.lower())
        if k in r:
            s.S[q] = r.text(k) if q in ('Label', 'Class') else r.vector(k).tolist()
        if r.get('role.' + q):
            s.role[q] = r.get('role.' + q)
    s.batch_col = r.get('batch_column') or None
    if 'metadata_file' in r:
        T = [x.split('\t') for x in r.text('metadata_file')]
        s.meta_wait = dict(
            file=r.get('metadata_file'),
            table=(T[0], T[1:]),
            columns=[h for h in T[0] if h],
            rows=len(T) - 1,
            condition=r.get('metadata_condition') or None,
        )


def _get_batch(r, s):
    if 'batch_counts' not in r:
        return
    m = len(s.rows)
    names, e = r.text('batch_names'), r.matrix('batch_share')
    p = 'batch.option.'
    s.batch = batch.Corrected(
        r.matrix('batch_counts', m),
        r.get('batch.column'),
        r.text('batch_of_sample'),
        r.text('batch_condition'),
        r.text('batch_levels'),
        r.matrix('batch_factor', m),
        r.matrix('batch_second', m),
        r.get('batch.method'),
        {
            'options': {k[len(p) :]: v for k, v in r.k.items() if k.startswith(p)},
            'genes_corrected': int(r.number('batch.corrected')),
            'genes_unchanged': int(r.number('batch.unchanged')),
            'explained': [
                {n: (float(e[i, j]), float(e[i, 2])) for i, n in enumerate(names)} for j in (0, 1)
            ],
        },
        _get_qc(r, 'before_', s.cols),
        _get_qc(r, 'after_', s.cols),
    )


def _get_expression(r, s):
    m = len(s.rows)
    if 'expression' in r:
        s.norm = normalize.Normalized(
            r.matrix('expression', m),
            r.matrix('voom_log2cpm', m),
            s.counts == 0,
            r.vector('library_size'),
            r.vector('tmm_factor'),
            r.number('offset'),
        )
        s.X = s.norm.expression
    if 'gene_analysis_rows' in r:
        k = r.vector('gene_analysis_rows', int) - 1
        s.genes = normalize.Genes(
            k,
            s.norm.take(k),
            r.number('gene_filter.low'),
            int(r.number('gene_filter.samples')),
            r.get('gene_filter.rule'),
        )
    if 'udp' in r:
        s.U = r.matrix('udp', m)
        s.udp_file = r.flag('udp_from_file')
        d = gamma2.Settings()
        s.cfg = gamma2.Settings(
            **{
                k: r.get('udp.' + k, v) if isinstance(v, str) else type(v)(r.number('udp.' + k, v))
                for k, v in vars(d).items()
            }
        )
        # before the size was a setting: at least 3 samples and at least this share
        old = r.number('udp.min_fraction')
        if old == old:
            few = old * s.U.shape[1] <= 3
            s.cfg.min_size, s.cfg.size_unit = (3.0, 'samples') if few else (100 * old, 'percent')
    if 'fit_status' in r:
        s.fits = {
            k: (
                r.matrix('fit_' + k, m)
                if k in ('shape', 'scale', 'weight')
                else r.vector('fit_' + k, int if k in ('status', 'zeros') else float)
            )
            for k in FITS
        }
    if 'qc_scores' in r and s.genes is not None:
        s.qc = _get_qc(r, 'qc_', s.cols)
        g = r.text('qc_groups') or None
        s.pca_view = dict(
            groups=g, by=r.get('qc_by') if g else None, names=r.text('qc_names') or None
        )


def _get_scores(r, s):
    s.names, s.mcols = r.text('pathway_names'), r.text('score_samples')
    s.from_file = r.flag('scores_from_file')
    n = len(s.names)
    s.A, s.C = (r.matrix(k, n) if k in r else None for k in ('activity', 'consistency'))
    if 'coverage' in r:
        L = r.table('interactions', 6)
        a, c = (r.matrix('interaction_' + k, len(L)) for k in ('activity', 'consistency'))
        s.R = dict(
            names=s.names,
            activity=s.A,
            consistency=s.C,
            interactions=list(zip(L, a, c)),
            coverage=r.matrix('coverage', n).astype(int),
        )


def _get_deg(r, s):
    if 'deg_table' not in r or s.genes is None:
        return
    k = r.vector('deg_rows', int) - 1
    T = r.matrix('deg_table', len(k))
    word = ('genes_tested', 'genes_filtered')
    s.deg = limma.DEG(
        [s.rows[i] for i in k],
        [s.symbols[i] for i in k],
        [s.entrez[i] for i in k],
        {n: T[:, j] for j, n in enumerate(r.text('deg_columns'))},
        k,
        r.matrix('deg_values', len(k)),
        r.vector('deg_group', int),
        tuple(r.text('deg_group_names')),
        r.text('deg_samples'),
        dict({q: r.vector('deg_trend_' + q) for q in ('x', 'y', 'line_x', 'line_y')}, span=r.number('deg.span')),
        dict(
            {q: int(r.number('deg.' + q)) if r.get('deg.' + q) else 0 for q in word},
            **{q: r.number('deg.' + q) for q in ('df_prior', 's2_prior', 'span')},
            zeros=r.get('deg.zeros'),
            batch=r.get('deg.batch'),
        ),
        r.number('deg.lfc'),
        r.number('deg.fdr'),
        [s.id_third[i] for i in k],
        [s.annot[i] for i in k],
    )


def _get_gsea(r, s):
    if 'gsea_table' not in r or s.genes is None:
        return
    names = r.text('gsea_names')
    T = r.matrix('gsea_table', len(names))
    whole = ('setSize', 'rank', 'Count')

    def parts(k):
        v = r.vector(f'gsea_{k}', int) - 1
        return np.split(v, np.cumsum(r.vector(f'gsea_{k}_size', int))[:-1])

    info = {}
    for k, v in r.k.items():
        if k.startswith('gsea.'):
            info[k[5:]] = int(v) if v.isdigit() else v
    s.gsea = gsea.GSEA(
        names,
        {
            n: T[:, j].astype(int) if n in whole else T[:, j]
            for j, n in enumerate(r.text('gsea_columns'))
        },
        r.text('gsea_leading'),
        parts('core'),
        parts('members'),
        r.vector('gsea_statistic'),
        r.text('gsea_genes'),
        r.text('gsea_symbols'),
        info,
    )
    for w, sign in (('activated', 1), ('suppressed', -1)):
        if r.get('dotplot.' + w):
            n, by = r.get('dotplot.' + w).split()
            s.dots[w] = dict(sign=sign, n=int(n), by=by)


def _get_tests(r, s):
    for t in SCORE:
        p = f'test_pathway_{t}_'
        if p + 'table' not in r:
            continue
        names = r.text(p + 'columns')
        labels = r.text(p + 'labels')
        T = r.matrix(p + 'table', len(labels))
        c = r.text(p + 'samples')
        x = {}
        for k in SCORE[t]:
            x[k] = (
                r.matrix(p + k)
                if k == 'groups'
                else r.vector(p + k, float if k in ('values', 'time') else int)
            )
        # the scores of these samples
        _, mats, cols = s.level('pathway')
        at = {q: i for i, q in enumerate(cols)}
        used = {q[:4] for q in labels}
        x['data'] = np.vstack([X for q, X in mats if q in used])[:, [at[q] for q in c]]
        if t == 'binary':
            g = x['group_names'] = tuple(r.text(p + 'group_names'))
            n = int((x['group'] == 1).sum())
            head = [['Class:' + g[0], *c[:n]], ['Class:' + g[1], *c[n:]]]
        elif t == 'correlation':
            head = [['SampleNames', *c], ['Value', *x['values']]]
        else:
            x['groups'] = x['groups'].astype(np.int8)
            head = [['SampleNames', *c], ['Survival', *x['time']], ['Censor', *x['censor']]]
        if p + 'state_p' in r:
            x['states'] = dict(
                {
                    k: r.vector(
                        p + 'state_' + k,
                        float
                        if k in ('p', 'cutoff')
                        else int
                        if k in ('on1', 'on2')
                        else bool,
                    )
                    for k in STATES
                },
                n1=n,
                n2=len(c) - n,
            )
        q = analysis.Result(
            t,
            labels,
            r.vector(p + 'order', int) - 1,
            {n: T[:, j].astype(float) for j, n in enumerate(names) if 'Bonferroni' not in n},
            head,
            x,
        )
        s.results[f'top_pathways_{t}'] = q


def _get_kept(r, s):
    for k in ('heatmap_samples', 'heatmap_genes', 'heatmap_deg', 'heatmap_pathways'):
        if k + '_x' not in r or (k != 'heatmap_pathways' and s.genes is None):
            continue
        s.heat[k] = dict(
            X=r.matrix(k + '_x'),
            rows=r.text(k + '_rows'),
            cols=r.text(k + '_columns'),
            classes=r.text(k + '_groups') or None,
            cluster=r.flag(k + '.cluster'),
            standardize=r.flag(k + '.standardize'),
            title=r.get(k + '.title'),
            limits=tuple(r.vector(k + '_limits').tolist()) if k + '_limits' in r else None,
            what=r.get(k + '.what') or None,
        )
    if s.genes is not None or s.Y is None:
        s.genes_kept = {'gene:' + n: int(i) - 1 for n, i in r.table('kept_genes', 2)}
    i = 1
    while f'network_{i}' in r:
        p = f'network_{i}.'
        rows = [data.Row(x) for x in r.table(p[:-1], 12)]
        m = r.flag(p + 'scores')
        net = network.Network(
            rows,
            r.get(p + 'title'),
            s.model() if m else None,
            s.cols if m else [],
        )
        s.keep_network(r.get(p + 'name'), net, int(r.number(p + 'sample')) - 1)
        i += 1
    if r.get('calculation.pathway'):
        s.explain(r.get('calculation.pathway'), r.get('calculation.sample'))


def load(s, path):
    """Continue the analysis that was saved in `path`. The session `s` changes only if the
    whole file could be read."""
    r = read(path)
    n = object.__new__(type(s))
    n.__dict__.update(
        n_jobs=s.n_jobs,
        figure_width=s.figure_width,
        seed=int(r.number('seed')),
        repair=False,
        quiet={'pathway_check'},
        notes=r.text('log'),
        use_entrez=True,
        species=None,
    )
    try:
        n.db = _get_pathways(r, object.__new__(data.PathwayDB), s.db.folder)
        n.clear()
        n.repair = n.db.repaired > 0
        for f in (
            _get_input,
            _get_batch,
            _get_expression,
            _get_scores,
            _get_metadata,
            _get_deg,
            _get_gsea,
            _get_tests,
            _get_kept,
        ):
            f(r, n)
    except (KeyError, IndexError, TypeError) as e:
        raise ValueError(
            f'The project file is damaged ({type(e).__name__}: {e}). Nothing was loaded.'
        ) from None
    n.notes = r.text('log')
    if n.norm is not None and n.genes is None and any(
        k in r for k in ('qc_scores', 'deg_table', 'test_gene_binary_table', 'heatmap_genes_x')
    ):
        n.remarks.append(
            OLDER + ', without the gene filter on normalized'
            ' counts. Its gene results were not loaded: press "Normalize, filter, transform" in'
            ' the Gene analysis and run them again. The pathway results are complete.'
        )
    n.unsaved = set()
    n.note('project loaded', file=path, saved=r.get('saved'), saved_by=r.get('program'))
    s.__dict__.clear()
    s.__dict__.update(n.__dict__)
    return s


# ----------------------------------------------------------------- contents
HEAD = ['State', 'Contents']
# remark after loading a project without the gene filter
OLDER = 'This project was made before version 2026.15'


def contents(s):
    """(section, data, state, details) for every kind of data: is it in memory, can it be
    calculated now, or what is missing first."""
    f = lambda X: f'{X.shape[0]:,} genes x {X.shape[1]} samples'
    p = lambda X: f'{X.shape[0]:,} pathways x {X.shape[1]} samples'
    two = len(set(s.S['Class'])) > 1
    d = s.db
    names = {'binary': 'two conditions', 'correlation': 'correlation', 'survival': 'survival'}
    kinds = ', '.join(names[r.test] for r in s.results.values())
    a, g, w = 'Input', 'Gene analysis', 'Pathway analysis'
    c = s.Y is not None
    T = [
        (a, 'Raw gene expression', c, c and f(s.Y), 'load a file'),
        (
            a,
            'Sample metadata',
            bool(s.meta) or any(s.S.values()) or bool(s.meta_wait),
            f'{len(s.samples)} samples, {len(s.meta)} columns'
            if not s.meta_wait
            else f'{s.meta_wait["rows"]} lines, not matched yet',
            'load a file',
        ),
        (
            a,
            'Conditions',
            bool(s.S['Class']),
            ', '.join(sorted(set(s.S['Class']))[:6]),
            'choose the condition column',
        ),
        (
            a,
            'Gene annotation',
            bool(s.rows),
            f'{len(s.links):,} genes with an Entrez Gene ID, {d.species}',
            'needs raw counts',
        ),
        (a, 'Pathway annotation', True, f'{d.label}: {len(d.names):,} pathways', ''),
        (
            a,
            'Batch-corrected counts (optional)',
            s.batch is not None,
            s.batch is not None and f'column {s.batch.column}, {len(s.batch.levels)} batches',
            'can be calculated now' if c and s.meta else 'needs raw counts and metadata',
        ),
        (
            g,
            'Normalized expression of the genes kept by the filter',
            s.genes is not None,
            s.genes is not None and f(s.genes.norm.expression),
            'can be calculated now' if c else 'needs raw counts',
        ),
        (
            g,
            'Sample QC',
            s.qc is not None,
            s.qc is not None and f'{len(s.qc.cols)} samples',
            'can be calculated now' if s.genes is not None else 'needs normalized expression',
        ),
        (
            g,
            'Differential expression test',
            s.deg is not None,
            s.deg is not None
            and f'{len(s.deg.names):,} genes, {s.deg.group_names[0]} against {s.deg.group_names[1]}',
            'can be calculated now' if c and two else 'needs raw counts and two conditions',
        ),
        (
            g,
            'Enrichment (GSEA)',
            s.gsea is not None,
            s.gsea is not None and f'{len(s.gsea.names):,} gene sets',
            'can be calculated now' if s.deg is not None else 'needs the differential expression test',
        ),
        (
            w,
            'Normalized expression of all genes',
            s.norm is not None,
            s.norm is not None and f(s.X),
            'can be calculated now' if c else 'needs raw counts',
        ),
        (
            w,
            'Gene up/down states',
            s.U is not None,
            s.U is not None and f(s.U) + (', from a file' if s.udp_file else ''),
            'can be calculated now' if c else 'needs raw counts',
        ),
        *(
            (
                w,
                q,
                X is not None,
                X is not None and p(X) + (', from a file' if s.from_file else ''),
                'can be calculated now' if s.U is not None else 'needs gene up/down states',
            )
            for q, X in (('Pathway activity', s.A), ('Pathway consistency', s.C))
        ),
        (
            w,
            'Pathway tests',
            bool(s.results),
            kinds,
            'can be calculated now' if s.names and two else 'needs pathway scores and two conditions',
        ),
        (
            w,
            'Pictures kept (heatmaps, networks, gene profiles)',
            bool(s.heat or s.nets or s.genes_kept),
            f'heatmaps: {len(s.heat)}, networks: {len(s.nets)}, genes: {len(s.genes_kept)}',
            '-',
        ),
    ]
    return [
        (sec, what, 'in memory' if on else 'not in memory', text if on else other)
        for sec, what, on, text, other in T
    ]
