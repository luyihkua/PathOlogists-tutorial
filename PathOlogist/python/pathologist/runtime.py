"""How long the steps take, for the tips of the buttons and the help of the command line.

The times were measured on 2 cores of a server processor of 2.3 GHz (Intel Xeon), with 12,000
genes in 46 samples and with 20,000 genes in 200 samples. A newer computer is often faster.
"""

TIMES = {  # button: estimated time
    'Load raw counts...': 'about 1 second, 2 seconds for 200 samples',
    'Load project...': '3 to 5 seconds',
    'Save project...': '2 to 8 seconds',
    'Correct the batch effect': (
        'ComBat and Factor per gene: 1 to 5 seconds. ComBat with non-parametric priors: 5 to 20'
        ' seconds. ComBat-seq: 5 to 45 seconds'
    ),
    'Normalize, filter, transform': 'up to 1 second',
    'Run sample QC': 'up to 1 second',
    'Run differential expression test': 'up to 1 second',
    'Run GSEA': 'about 15 seconds on 2 cores, 35 seconds on 1 core',
    'Run test': 'up to 1 second',
    'Draw heatmap': 'up to 2 seconds; more for several thousand rows',
    'Calculate metrics': '2 to 4 seconds for all pathways',
    'Draw pathway': 'about 1 second; longer with pathway friends',
    'Worked examples': 'up to 1 second',
    'Update from the web (Reactome)': (
        'the download (depends on your connection), then about 40 seconds'
    ),
    'Update from files (Reactome, KEGG)...': (
        'about 40 seconds for a release of Reactome, 1 second for a few maps of KEGG'
    ),
}
PER_VALUE = 1.5e-4  # seconds per gene and sample for the up/down states, on one core


def words(seconds):
    """'about 40 seconds', 'about 5 minutes'"""
    if seconds < 10:
        return 'a few seconds'
    if seconds < 95:
        return f'about {round(seconds / 10) * 10} seconds'
    return f'about {round(seconds / 60)} minutes'


def updown(genes, samples, jobs=1):
    """Estimated time of the up/down states."""
    return words(genes * samples * PER_VALUE / max(1, jobs))


def tip(button):
    t = TIMES.get(button)
    return f'Estimated time: {t}.' if t else ''


def table():
    """The estimates as text, for the help of the command line."""
    return '\n'.join([
        'estimated time of the steps (2 cores of 2.3 GHz):',
        '                              12,000 genes x 46   20,000 genes x 200',
        '  load, normalize, --qc       2 seconds           4 seconds',
        '  --batch (combat)            1 second            5 seconds',
        '  --batch-method combat_seq   5 seconds           45 seconds',
        '  --deg                       below 1 second      1 second',
        '  --gsea                      15 seconds          15 seconds',
        '  up/down states              35 seconds          5 minutes',
        '  pathway scores              2 seconds           3 seconds',
        '  --tests                     below 1 second      1 second',
        '  --save (tables, figures)    2 to 5 seconds      3 to 8 seconds',
        'On 1 core the up/down states and the GSEA take about twice as long.',
    ])
