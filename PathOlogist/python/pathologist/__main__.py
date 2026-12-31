"""python -m pathologist                               opens the window
python -m pathologist run --counts FILE [options]    batch run without a window

A batch run keeps all results in memory and writes only what --save names:
  --save list                 show what could be saved, write nothing
  --save udp activity --out DIR
  --save deg=B_against_A --out DIR    the same with a file name of your own
  --save all --out DIR

python -m pathologist pathways FILE... --out TABLE    pathway files -> one 12-column table
python -m pathologist update [--check] [--file FILE]  newest Reactome release for all three species
python -m pathologist examples [--out TABLE]          activity and consistency of simple cases,
                                                      by hand and by the program
"""

import argparse
import sys
import time
from pathlib import Path


def group_size(text):
    """--state-size: '5%' is a share of the samples, '3' a number of samples."""
    from . import gamma2

    t = text.strip()
    unit = 'percent' if t.endswith('%') else 'samples'
    return float(t.rstrip('% ')), unit


def run(a):
    from . import gamma2, parallel
    from .session import Session

    want = a.save or ['list']
    names = dict(x.split('=', 1) for x in want if '=' in x)
    want = [x.split('=', 1)[0] for x in want]
    if want != ['list'] and not a.out:
        sys.exit('--save needs --out FOLDER.')
    if (a.deg or a.gsea) and (not a.samples or not a.counts):
        sys.exit('--deg and --gsea need --counts FILE and --samples FILE.')
    if a.tests and not a.samples:
        sys.exit('--tests needs --samples FILE.')
    show = sys.stderr.isatty()
    t0 = time.time()

    def bar(v, *_):
        if show:
            print(f'\r{100 * v:5.1f}%', end='\n' if v >= 1 else '', file=sys.stderr, flush=True)

    def say(x):
        print(f'[{time.time() - t0:6.1f} s] {x}', flush=True)

    try:
        s = Session(a.seed, a.jobs, a.repair, a.database, a.species, not a.keep_rows)
        say(f'seed {s.seed}, {s.n_jobs} worker(s)')
        if a.pathway_files:
            s.set_pathways(
                a.pathway_files,
                not a.only_own,
                max_sub=a.reactome_inside if a.reactome_inside >= 0 else None,
            )
            [say(f'{n} ({k}): {p:,} pathways, {i:,} interactions') for n, k, p, i in s.db.formats]
        if a.udp:
            s.load_udp(a.udp, a.ids)
        else:
            s.load_counts(a.counts, a.ids)
        if a.samples:
            s.set_samples(a.samples)
        if a.samples and a.condition:
            s.designate('Class', a.condition)
        say(
            f'{len(s.rows):,} genes x {len(s.cols)} samples; {s.kind}, {s.db.species};'
            f' {len(s.links):,} Entrez Gene IDs'
        )
        [print('           note: ' + x) for x in s.remarks]
        if a.batch:
            if a.udp or not a.samples:
                raise ValueError('--batch needs --counts and --samples.')
            b = s.correct_batch(
                a.batch,
                bool(s.S['Class']),
                a.batch_method,
                bar,
                a.combat_priors == 'parametric',
                a.mean_only,
                a.ref_batch,
            )
            e = b.info['explained']
            say(
                f"batch effect corrected: {len(b.levels)} batches, {b.info['genes_corrected']:,}"
                f" genes; variance explained by the batch {100 * e[0]['Batch'][0]:.1f}% before,"
                f" {100 * e[1]['Batch'][0]:.1f}% after"
                + ('' if b.condition else '; no condition in the model')
            )
        if not a.udp:
            s.normalize_all()
            say(
                f'all {len(s.rows):,} genes: TMM + voom done (factors {s.norm.factors.min():.2f} to'
                f' {s.norm.factors.max():.2f}); {100 * s.norm.zero.mean():.1f}% zero counts stay 0'
            )
            cfg = gamma2.Settings(
                max_overlap=a.max_overlap,
                min_size=a.state_size[0],
                size_unit=a.state_size[1],
                single_cutoff=a.single_cutoff,
                seed=s.seed,
            )
            s.updown(cfg, a.method, bar)
            say(
                'up/down states done'
                + (
                    f": {int((s.fits['status'] == 0).sum()):,} genes with two gamma distributions"
                    if s.fits is not None
                    else ''
                )
            )
        sel = (
            [s.db.index(l.strip()) for l in Path(a.pathways).read_text().splitlines() if l.strip()]
            if a.pathways
            else None
        )
        s.pathways(sel)
        say(f'{len(s.names):,} pathways scored')
        if a.explain:
            r, d = s.explain(a.explain[0], a.explain[1] if len(a.explain) > 1 else 0)
            say(f'{len(r) - 1} interactions calculated step by step, largest difference {d:.1g}')
        if not a.udp and (a.qc or a.deg or a.gsea or a.heatmap):
            s.normalize(a.low_count, a.low_samples)
            g = s.genes
            say(
                f'gene analysis: {len(g.rows):,} genes kept, {len(s.rows) - len(g.rows):,} left'
                f' out (normalized count below {g.low:g} in {g.size} or more samples)'
            )
        if a.qc:
            if a.udp:
                raise ValueError('--qc needs --counts.')
            q = s.sample_qc(a.qc_genes)
            say(
                f'sample QC: PC1 {100 * q.share[0]:.1f}%, PC2 {100 * q.share[1]:.1f}% of the'
                ' variance; to check: '
                + (', '.join(f'{c} ({t})' for c, t in zip(q.cols, q.flags) if t) or 'none')
            )
        for k in a.tests or []:
            r = s.test(
                k,
                a.group1,
                a.group2,
                a.test,
                min_group=a.min_group,
                cutoffs=None if a.own_cutoff else (a.active_cutoff, a.consistent_cutoff),
            )
            q = next(iter(r.columns.values()))
            say(f'top pathways, {k}:')
            [print(f'           {p:.3g}\t{n}') for p, n in list(zip(q, r.names))[:5]]
        if a.heatmap:
            s.heatmap('pathway', percent=a.heatmap)
            if s.genes is not None:
                s.heatmap('gene', percent=a.heatmap)
        if a.deg or a.gsea:
            d = s.differential(
                a.group1,
                a.group2,
                a.voom_span,
                a.keep_zero,
                a.lfc,
                a.fdr,
                a.batch_deg,
            )
            u = list(d.direction())
            s.deg_heatmap(a.deg_top)
            if a.deg_gene:
                s.show_gene(a.deg_gene)
            say(
                f"differential expression test, {d.group_names[0]} against {d.group_names[1]}: {len(u):,}"
                f" tested, {d.info['genes_filtered']:,} left out, {u.count('up'):,} higher, {u.count('down'):,} lower"
            )
            [print(f"           {d.columns['P.Value'][i]:.3g}\t{d.label(i)}") for i in range(5)]
        if a.gsea:
            g = s.enrichment(
                None if a.gsea == 'database' else a.gsea, a.rank, a.min_set, a.max_set, bar
            )
            s.dotplots(top=a.top_sets, by=a.top_by)
            say(f'GSEA: {len(g.names):,} gene sets')
            for w, i in (('activated', g.top(1, 3)), ('suppressed', g.top(-1, 3))):
                for j in i:
                    print(f"           {w}\tNES {g.columns['NES'][j]:.2f}\t{g.names[j]}")
        if a.save_project:
            say(f'project file: {s.save_project(a.save_project)}')
        if want == ['list']:
            print('In memory, nothing written. To save, add --out FOLDER --save with any of:')
            [print(f'  {k:<26}{v}') for k, v in s.available().items()]
        else:
            s.figure_width = a.figure_width
            f = s.save(want, a.out, names)
            say(f'saved {len(f)} files in {a.out}: ' + ', '.join(x.name for x in f))
    except (ValueError, OSError) as e:
        sys.exit(f'Error: {e}')
    finally:
        parallel.close()


def update(a):
    from . import versions

    try:
        if a.check:
            t = versions.check()
        else:
            t = [versions.update(a.file)]
        print('\n'.join(t))
        h, rows = versions.table()
        print()
        for r in rows:
            print(f'{r[1]:<42}in use: {r[2]:<14}newest: {r[4] or "?":<14}{r[7]}')
    except (ValueError, OSError) as e:
        sys.exit(f'Error: {e}')


def examples(a):
    from . import explain

    r, bad = explain.examples()
    for x in r:
        n = ['NA' if v != v else f'{v:.4g}' for v in (x[2], x[3], x[5], x[6])]
        print(f'{x[0]:<48}{x[1]:<24}{n[0]:>6} {n[1]:>6}   {x[4]:<56}{n[2]:>6} {n[3]:>6}  {x[7]}')
    print(
        'Case; activity, by hand and by the program; consistency, by hand and by the program: '
        + ('all equal' if not bad else f'{bad} different')
    )
    if a.out:
        explain.write(a.out, explain.EXAMPLE_HEAD, r)
    if bad:
        sys.exit(1)


def pathways(a):
    from . import data, pathfiles

    try:
        far = a.from_human and a.species != 'human'
        db = pathfiles.build_table(
            a.out,
            a.files,
            max_sub=a.reactome_inside if a.reactome_inside >= 0 else None,
            species='human' if far else a.species,
        )
        if far:
            pathfiles.convert_table(a.out, a.out, a.species)
    except (ValueError, OSError) as e:
        sys.exit(f'Error: {e}')
    for n, k, p, i in db.formats:
        print(f'{n} ({k}): {p:,} pathways, {i:,} interactions')
    [
        print(f'{n}: left out {x} pathways without own reactions, {y} with more pathways inside,'
            f' {z} of diseases or drugs')
        for n, (x, y, z) in db.skipped.items()
        if x or y or z
    ]
    if a.check:
        if far:
            db = data.PathwayDB(files=a.out, keep=False, species=a.species)
        data.write_check(a.check, db)


class _Help(argparse.ArgumentDefaultsHelpFormatter, argparse.RawDescriptionHelpFormatter):
    """Default values after the options, and the table below them as it is."""


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if not argv:
        from .gui import main as gui

        sys.exit(gui())
    from .annotation import MAX_SUB
    from .data import DATABASES, FORMER, ID_TYPES, SPECIES
    from . import gamma2, runtime
    from .session import DEFAULT_SEED

    p = argparse.ArgumentParser(
        prog='pathologist',
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    s = p.add_subparsers(required=True)
    q = s.add_parser(
        'run',
        help='raw counts -> normalized -> up/down states -> pathways and genes',
        formatter_class=_Help,
        epilog=runtime.table(),
    )
    g = q.add_mutually_exclusive_group(required=True)
    A = q.add_argument
    g.add_argument('--counts', help='raw count matrix, genes x samples')
    g.add_argument('--udp', help='continue from a saved UDP.txt')
    A(
        '--ids',
        type=lambda v: {
            'ensembl': ID_TYPES[1],
            'symbol': ID_TYPES[2],
            'entrez': ID_TYPES[3],
            'auto': None,
        }.get(v, v),
        help=(
            'ensembl, symbol, entrez, or a gene annotation file (GTF, table with gene ID, symbol'
            ' and/or entrez, chr, description, or two columns: row name, Entrez ID); default: detect'
        ),
    )
    A('--species', choices=list(SPECIES), help='default: found from the gene IDs')
    A(
        '--keep-rows',
        action='store_true',
        help=(
            'gene analysis with the rows of the file; default: one row per NCBI Entrez Gene ID in'
            ' all steps'
        ),
    )
    A(
        '--jobs',
        type=int,
        help='worker processes; default: the CPUs of the cluster job, otherwise all available CPUs',
    )
    A('--seed', type=int, default=DEFAULT_SEED, help='random seed')
    A('--method', choices=['gamma', 'percentile'], default='gamma', help='up/down model')
    A(
        '--max-overlap',
        type=float,
        default=gamma2.Settings.max_overlap,
        help=(
            'two gamma distributions are accepted only if they overlap by at most this share, 0'
            ' to 1 (default %(default)s); smaller is stricter'
        ),
    )
    A(
        '--state-size',
        type=group_size,
        default=(gamma2.Settings.min_size, gamma2.Settings.size_unit),
        metavar='SIZE',
        help=(
            'two gamma distributions are accepted only if each holds at least this many samples:'
            ' a share with a percent sign, such as 5%%, or a number of samples, such as 3'
            ' (default 10%%); below 3 samples the states are not calculated'
        ),
    )
    A(
        '--single-cutoff',
        type=float,
        default=gamma2.Settings.single_cutoff,
        help=(
            'genes with one gamma distribution: all samples are up if its mean log2-CPM is at or'
            ' above this (default %(default)s, which is 2 CPM)'
        ),
    )
    A(
        '--pathway-files',
        nargs='+',
        metavar='FILE',
        help=(
            'own pathway annotation: KEGG KGML, BioPAX Level 3 or 12-column tables; added to the'
            ' built-in database'
        ),
    )
    A('--only-own', action='store_true', help='use only --pathway-files, not the built-in database')
    A(
        '--database',
        choices=[*DATABASES, *FORMER],
        default='all',
        help=(
            'built-in database: Reactome, NCI/Nature, BioCarta and KEGG together (all), without'
            ' KEGG (nokegg), one of them, or the file of the original program'
        ),
    )
    A(
        '--reactome-inside',
        type=int,
        default=MAX_SUB,
        metavar='N',
        help=(
            'Reactome files: use pathways with own reactions and at most N pathways inside;'
            ' -1 = all pathways. Diseases and drugs are always left out'
        ),
    )
    A('--pathways', help='file with one pathway name per line')
    A('--repair', action='store_true', help='repair typos in the pathway database')
    A(
        '--explain',
        nargs='+',
        metavar=('PATHWAY', 'SAMPLE'),
        help=(
            'calculate activity and consistency of one pathway in one sample (default: the first)'
            ' step by step; result name: calculation'
        ),
    )
    A(
        '--samples',
        help=(
            'sample metadata: table with a header, one column with the sample names, any other'
            ' columns; Condition (or Class, Group, Treatment), Value, Survival and Censor (1 ='
            ' censored) are recognized'
        ),
    )
    A('--condition', metavar='COLUMN', help='metadata column that holds the condition')
    A(
        '--batch',
        metavar='COLUMN',
        help=(
            'metadata column with the known batch: the counts are corrected before the'
            ' normalization'
        ),
    )
    A(
        '--batch-method',
        choices=['combat', 'factors', 'combat_seq'],
        default='combat',
        help='ComBat (algorithm of sva), one factor per gene and batch, or ComBat-seq',
    )
    A('--combat-priors', choices=['parametric', 'nonparametric'], default='parametric')
    A('--mean-only', action='store_true', help='ComBat: correct the mean, not the spread')
    A('--ref-batch', metavar='BATCH', help='ComBat: this batch stays as it is')
    A(
        '--batch-deg',
        choices=['model', 'corrected', 'no'],
        help=(
            'differential expression test: batch in the linear model on the raw counts (default with'
            ' --batch), corrected counts, or not used'
        ),
    )
    A('--qc', action='store_true', help='sample QC: heatmap of the samples, PCA, table of measures')
    A('--qc-genes', type=int, default=500, help='most variable genes used for the PCA')
    A(
        '--tests',
        nargs='+',
        choices=['class', 'value', 'survival'],
        help='pathway tests: two conditions, correlation with Value, survival',
    )
    A('--group1')
    A('--group2')
    A('--test', choices=['ttest', 'ranksum'], default='ttest')
    A(
        '--active-cutoff',
        type=float,
        default=0.5,
        help='contingency test: a pathway is active in a sample at or above this activity',
    )
    A(
        '--consistent-cutoff',
        type=float,
        default=0.5,
        help='contingency test: a pathway is consistent in a sample at or above this consistency',
    )
    A(
        '--own-cutoff',
        action='store_true',
        help='contingency test: every pathway has its own cut-off (two-means split of its scores)',
    )
    A('--min-group', type=int, default=5)
    A('--heatmap', type=float, metavar='PERCENT', help='prepare heatmaps of the most variable rows')
    A(
        '--deg',
        action='store_true',
        help='differential expression test (limma-voom algorithm), --group1 against --group2',
    )
    A('--lfc', type=float, default=1.0, help='selected genes: |log2 fold change| at least')
    A('--fdr', type=float, default=0.05, help='selected genes: adjusted p below')
    A('--deg-top', type=int, default=50, help='genes in the heatmap')
    A(
        '--deg-gene',
        metavar='GENE',
        help='gene of the scatter plot (symbol or ID); default: the gene with the smallest p value',
    )
    A(
        '--low-count',
        type=float,
        default=10.0,
        help='gene analysis: a normalized count (TMM; not CPM) below this is low',
    )
    A(
        '--low-samples',
        type=int,
        help=(
            'gene analysis: leave out a gene that is low in this many samples or more; default:'
            ' the number of samples in the smallest condition'
        ),
    )
    A(
        '--keep-zero',
        action='store_true',
        help='zero counts enter the test as 0 (departs from limma)',
    )
    A(
        '--voom-span',
        type=float,
        help=(
            'fixed smoothing span of the voom trend, e.g. 0.5 as in limma before 3.66; default:'
            ' from the number of genes'
        ),
    )
    A(
        '--gsea',
        nargs='?',
        const='database',
        metavar='GMT',
        help=(
            'enrichment of the ranked genes in the pathway database or in a .gmt file; includes'
            ' --deg'
        ),
    )
    A('--rank', choices=['t', 'logFC', 'signed_p'], default='t')
    A('--min-set', type=int, default=10)
    A('--max-set', type=int, default=500)
    A('--top-sets', type=int, default=20, help='gene sets per dot plot')
    A('--top-by', choices=['NES', 'pvalue'], default='NES')
    A(
        '--save',
        nargs='+',
        metavar='NAME',
        help=(
            'results to write, or "all", or "list"; NAME=FILE gives the file another name, e.g.'
            ' deg=B_against_A'
        ),
    )
    A('--out', help='folder for the saved results')
    A(
        '--save-project',
        metavar='FILE',
        help='all inputs and results in one file (.mat); open it with "Load project"',
    )
    A(
        '--figure-width',
        type=float,
        metavar='INCH',
        help=(
            'width of the saved pictures (PNG, 300 dpi; fonts and lines are scaled with the'
            ' picture); default: 8 to 13 inches'
        ),
    )
    q.set_defaults(f=run)
    q = s.add_parser(
        'pathways', help='pathway files (BioPAX Level 3, KGML, 12-column tables) -> one table'
    )
    q.add_argument('files', nargs='+')
    q.add_argument('--out', required=True, help='12-column table; load it as an own pathway file')
    q.add_argument('--species', choices=list(SPECIES), default='human')
    q.add_argument(
        '--from-human',
        action='store_true',
        help='the files are human; convert them to --species with orthologs',
    )
    q.add_argument('--check', metavar='FILE', help='also write the completeness table')
    q.add_argument(
        '--reactome-inside', type=int, default=MAX_SUB, metavar='N', help='see run --help'
    )
    q.set_defaults(f=pathways)
    q = s.add_parser('update', help='update the built-in pathways: Reactome from the web, Reactome or KEGG from files')
    q.add_argument('--check', action='store_true', help='only compare the versions')
    q.add_argument(
        '--file',
        nargs='+',
        help=(
            'biopax.zip or Homo_sapiens.owl of Reactome, or KGML files of KEGG (hsa*.xml);'
            ' default: download the newest Reactome release'
        ),
    )
    q.set_defaults(f=update)
    q = s.add_parser('examples', help='worked examples of activity and consistency')
    q.add_argument('--out', help='also write them as a table')
    q.set_defaults(f=examples)
    a = p.parse_args(argv)
    a.f(a)


if __name__ == '__main__':
    main()
