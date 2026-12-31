"""The pathway databases in one file, data/pathway_database.txt (tab-delimited text).

The main table has one line per molecule in an interaction. The genes of human, mouse and rat
are in three columns next to each other, all other columns are the same for the three species:

Database, Pathway, Pathway_number, Molecule_type, Molecule, Molecule_number, Genes_human,
Genes_mouse, Genes_rat, State, Modification, Location, Role, Interaction_ID, Interaction_type

Above it are small tables that belong to the databases. Their lines begin with ## and the name
of the table, and the first line of each table has the names of its columns (NAMES). Lines with
a single # are comments. The file can be changed with a text editor. The Python and the MATLAB
program read the same file.
"""

import os
import shutil
from pathlib import Path

FILE = 'pathway_database.txt'
HEAD = [
    'Database',
    'Pathway',
    'Pathway_number',
    'Molecule_type',
    'Molecule',
    'Molecule_number',
    'Genes_human',
    'Genes_mouse',
    'Genes_rat',
    'State',
    'Modification',
    'Location',
    'Role',
    'Interaction_ID',
    'Interaction_type',
]
# the databases as in the first column, and the source at the end of a pathway name; the names
# of the original database have their source already
DATABASES = {
    'reactome': ('Reactome', 'REACTOME'),
    'nci': ('NCI/Nature', 'NCI/NATURE'),
    'biocarta': ('BioCarta', 'BIOCARTA'),
    'kegg': ('KEGG', 'KEGG'),
    'original': ('PathOlogist 2011', ''),
}
SPECIES = ('human', 'mouse', 'rat')
NAMES = {
    'excluded': 'pathways of diseases and drugs, which are not used; can be extended',
    'excluded_terms': 'words that mark a disease or drug in the name of a new pathway; can be extended',
    'categories': 'category of every pathway; can be edited',
    'versions': 'version in use and newest version of every database',
    'sources': 'where the databases come from',
    'file_formats': 'files that are accepted for an update',
    'kegg_maps': 'maps of KEGG',
    'corrections': 'genes that were corrected',
    'corrections_biocarta': 'complexes and gene families of BioCarta that were corrected',
    'orthologs_mouse': 'genes of human and mouse that belong together (HCOP)',
    'orthologs_rat': 'genes of human and rat that belong together (HCOP)',
    'scoring_examples': 'examples of the two scores, calculated by hand',
    'original_pathways': 'numbers and names in the original PathOlogist database',
    'original_gene_sets': 'gene lists of the original PathOlogist database, for the GSEA',
}
_cache = {}


def folder_of(folder=None):
    if folder:
        return Path(folder)
    from .data import data_dir

    return data_dir()


def stamp(folder=None):
    """Changes when the file changes."""
    p = folder_of(folder) / FILE
    s = p.stat()
    return str(p), s.st_mtime_ns, s.st_size


def _open(folder):
    p = folder_of(folder) / FILE
    return open(p, encoding='utf-8-sig', errors='replace', newline=None)


def tables(folder=None):
    """{name: lines} of the small tables; the first line holds the names of the columns."""
    key = stamp(folder)
    if key not in _cache:
        out = {k: [] for k in NAMES}
        with _open(folder) as f:
            for l in f:
                if not l.startswith('#'):
                    if l.strip():
                        break
                    continue
                if l.startswith('##'):
                    c = l[2:].rstrip('\r\n').split('\t')
                    out.setdefault(c[0], []).append(c[1:])
        _cache.clear()
        _cache[key] = out
    return _cache[key]


def table(name, folder=None):
    """Names of the columns and rows (copies) of a small table; short rows are filled up."""
    T = tables(folder).get(name) or [[]]
    n = len(T[0])
    return list(T[0]), [r + [''] * (n - len(r)) for r in T[1:]]


def rows(database, species='human', folder=None):
    """The rows of one database with 12 columns, as in data.DB_HEAD. database: a key of
    DATABASES. The pathway names of mouse and rat end with '-INFERRED)'."""
    label, end = DATABASES[database]
    end = end and f'({end}{"" if species == "human" else "-INFERRED"})'
    g = 6 + SPECIES.index(species)
    label += '\t'
    with _open(folder) as f:
        for l in f:
            if l.startswith(label):
                c = l.rstrip('\r\n').split('\t')
                c += [''] * (len(HEAD) - len(c))
                yield [c[1] + end, *c[2:6], c[g], *c[9:15]]


def _lines(database, human, mouse=None, rat=None):
    """Lines of the main table from the rows (12 columns) of the three species."""
    label, end = DATABASES[database]
    cut = len(end) + 2 if end else 0
    none = [None] * len(human)
    for h, m, r in zip(human, mouse or none, rat or none, strict=True):
        name = h[0][: len(h[0]) - cut]
        genes = [x[5] if x else '' for x in (h, m, r)]
        yield '\t'.join([label, name, *h[1:5], *genes, *h[6:12]]) + '\n'


def save(folder=None, small=None, large=None, keep=False):
    """Write new tables into the file. small: {name: rows with the names of the columns};
    large: {database: (human, mouse, rat)}. All other lines stay as they are, with their
    comments. keep: the former file goes to the folder previous."""
    folder = folder_of(folder)
    path = folder / FILE
    small, large = dict(small or {}), dict(large or {})
    text = lambda k, t: ('\t'.join(['##' + k, *r]) + '\n' for r in t)
    named = {v[0]: k for k, v in DATABASES.items()}
    done = set()
    new = path.with_suffix('.new')
    with open(new, 'w', encoding='utf-8', newline='\n') as f:

        def rest():  # tables that were not in the file
            for k, t in small.items():
                if k not in done:
                    f.write(f'# {k}: {NAMES.get(k, "")}\n')
                    f.writelines(text(k, t))

        if path.exists():
            with _open(folder) as g:
                for l in g:
                    a = l.rstrip('\n').split('\t', 1)[0]
                    if a == HEAD[0]:
                        rest()
                    k = a[2:] if a.startswith('##') else named.get(a)
                    if k in small or k in large:
                        if k not in done:
                            f.writelines(text(k, small[k]) if k in small else _lines(k, *large[k]))
                            done.add(k)
                        continue
                    f.write(l if l.endswith('\n') else l + '\n')
        else:
            f.write(
                '# Pathway databases of PathOlogist: Reactome, NCI/Nature, BioCarta, KEGG and'
                ' the original database of 2011\n'
                '# Lines that begin with ## and a name are small tables; the main table follows'
                ' after them\n'
            )
            rest()
            f.write('\t'.join(HEAD) + '\n')
        for k in large:
            if k not in done:
                f.writelines(_lines(k, *large[k]))
    if keep and path.exists():
        (folder / 'previous').mkdir(exist_ok=True)
        shutil.copy2(path, folder / 'previous' / FILE)
    os.replace(new, path)
