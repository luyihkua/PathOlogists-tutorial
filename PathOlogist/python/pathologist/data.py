"""Pathway database, gene IDs and file I/O (PathOlogist.m, loaddata_gui.m)."""

import os
import re
from pathlib import Path

import numpy as np

from . import annotation, categories, exclude, pathdb

HERE = Path(__file__).resolve().parent
ID_TYPES = ['Detect automatically', 'Ensembl gene ID', 'Gene symbol', 'Entrez gene ID']
# species and their Ensembl gene IDs
SPECIES = {'human': r'ENSG\d{6,}', 'mouse': r'ENSMUSG\d{6,}', 'rat': r'ENSRNOG\d{6,}'}
ANNOTATION = {
    'chr',
    'start',
    'end',
    'strand',
    'length',
    'effective_length',
    'geneid',
    'gene_id',
    'gene_name',
    'gene_symbol',
    'symbol',
    'hugo',
    'hgnc_symbol',
    'description',
    'biotype',
    'gene_biotype',
    'gene_type',
    'entrez',
    'entrezid',
    'entrezgene',
    'entrezgene_id',
    'chromosome',
    'width',
    'transcript_id(s)',
    'transcript_id',
}
SYMBOL_COLUMNS = ('gene_name', 'gene_symbol', 'symbol', 'hugo', 'hgnc_symbol')
ROLE_TYPOS = {
    'outpu': 'output',
    'ouput': 'output',
    'agetn': 'agent',
    'agentt': 'agent',
    'agemt': 'agent',
    'agetnt': 'agent',
}


def data_dir():
    for p in (
        os.environ.get('PATHOLOGIST_DATA'),
        HERE / 'data',
        HERE.parents[1] / 'data',
        Path.cwd() / 'data',
    ):
        if p and (Path(p) / pathdb.FILE).exists():
            return Path(p)
    raise FileNotFoundError(
        'pathway_database.txt not found: set PATHOLOGIST_DATA to the folder that holds it.'
    )


def _lines(path):
    with open(path, encoding='utf-8-sig', errors='replace', newline=None) as f:
        for l in f:
            l = l.rstrip('\r\n')
            if l:
                yield l


class Row:
    """One molecule in one interaction (one line of a pathway table)."""

    __slots__ = (
        'pw_name',
        'pw',
        'type',
        'name',
        'mol',
        'link',
        'state',
        'ptm',
        'loc',
        'role',
        'intxn',
        'itype',
    )

    def __init__(self, f):
        (
            self.pw_name,
            pw,
            self.type,
            self.name,
            mol,
            self.link,
            self.state,
            self.ptm,
            self.loc,
            self.role,
            self.intxn,
            self.itype,
        ) = (x.lstrip(' ') for x in f)
        self.pw, self.mol = int(float(pw)), int(float(mol))
        if self.name == 'null':
            self.name = self.link


def repair_link(link):
    """Fix missing separators or prefixes, e.g. 'LL:586.LL:587' or '1973,LL:1974'."""
    return ','.join(
        'LL:' + i
        for i in re.findall(r'(?<![A-Za-z0-9])(?:LL:)?(\d+)', re.sub(r'LL:', ' LL:', link))
    )


# pathway databases that come with the program: (description, parts of the file
# data/pathway_database.txt, see pathdb.py); {} is the release of Reactome, see
# database_name(). Genes are NCBI Entrez Gene IDs.
DATABASES = {
    'all': ('Reactome {}, NCI/Nature, BioCarta, KEGG', ['reactome', 'nci', 'biocarta', 'kegg']),
    'nokegg': ('Reactome {}, NCI/Nature, BioCarta', ['reactome', 'nci', 'biocarta']),
    'reactome': ('Reactome {}', ['reactome']),
    'nci': ('NCI/Nature', ['nci']),
    'biocarta': ('BioCarta', ['biocarta']),
    'kegg': ('KEGG', ['kegg']),
    'original': ('Original PathOlogist database', ['original']),
}
FORMER = {'2026': 'nokegg', '2026+KEGG': 'all'}  # names used up to version 2026.11
MAPPING = 'NCBI Entrez Gene ID'  # joins the count matrix and the pathway databases


def entrez_ids(link):
    """Entrez Gene IDs in the gene column of a pathway table."""
    return re.findall(r'LL:([A-Za-z0-9]+)', link)


def source_of(name):
    """'reactome', 'nci', 'biocarta' or 'kegg' from the end of a pathway name."""
    m = re.search(r'\((REACTOME|NCI|BIOCARTA|KEGG)[^()]*\)$', name, re.I)
    return m.group(1).lower() if m else ''


def database_name(source, species='human', folder=None):
    """Name of a built-in database with the release of Reactome in use."""
    v = next((r[2] for r in pathdb.table('versions', folder)[1] if r[0] == 'reactome'), '')
    return DATABASES[source][0].format(v) + (
        '' if species == 'human' else f' ({species}, inferred from human)'
    )


class PathwayDB:
    """PwData: database rows, pathway names and numbers. Genes are Entrez Gene IDs.

    files: pathway annotation of your own (KEGG KGML, BioPAX Level 3 or 12-column
    table, see annotation.py); keep: use it together with the built-in pathways.
    source: one of DATABASES; max_sub: Reactome files, largest number of pathways
    inside a pathway (None: take all pathways); species: 'human', 'mouse' or 'rat'. The
    pathways of mouse and rat were made from the human ones with orthologs (pathfiles.py);
    the original database is human only."""

    def __init__(
        self,
        folder=None,
        repair=False,
        files=None,
        keep=True,
        source='all',
        max_sub=annotation.MAX_SUB,
        species='human',
    ):
        source = FORMER.get(source, source)
        if source not in DATABASES:
            raise ValueError('Pathway databases: ' + ', '.join(DATABASES))
        if species not in SPECIES:
            raise ValueError('Species: ' + ', '.join(SPECIES))
        if species != 'human' and source == 'original':
            raise ValueError('The original PathOlogist database is human only.')
        self.species = species
        self.folder = Path(folder) if folder else data_dir()
        self.repaired = 0
        self.rows, self.by_pw, self.by_intxn, self.by_mol = [], {}, {}, {}
        self.files = [files] if isinstance(files, (str, Path)) else list(files or [])
        self.built_in = keep or not self.files
        self.formats = []
        self.source, self.max_sub, self.skipped = source, max_sub, {}
        first = source == 'original'
        repair = repair and first
        names = {}
        use = {}  # pathway -> is it used: none of diseases or drugs
        for f in (
            (f for k in DATABASES[source][1] for f in pathdb.rows(k, species, self.folder))
            if self.built_in
            else ()
        ):
            if f[0] not in use:
                use[f[0]] = not exclude.is_excluded(f[0], self.folder)
            if not use[f[0]]:
                continue
            r = Row(f)
            if repair:
                role, link = ROLE_TYPOS.get(r.role, r.role), r.link
                if link and not re.fullmatch(r'(LL|NOID):[^,:. ]+(,(LL|NOID):[^,:. ]+)*', link):
                    link = repair_link(link)
                self.repaired += (role, link) != (r.role, r.link)
                r.role, r.link = role, link
            names.setdefault(r.pw, r.pw_name)
            self.rows.append(r)
            self.by_pw.setdefault(r.pw, []).append(r)
            self.by_intxn.setdefault(r.intxn, []).append(r)
            self.by_mol.setdefault(r.mol, []).append(r)
        pws = (
            [
                p
                for p in pathdb.table('original_pathways', self.folder)[1]
                if not exclude.is_excluded(p[1], self.folder)
            ]
            if self.built_in and first
            else [(k, n) for k, n in names.items()]
        )
        own = {}
        self.no_id = 0  # molecules of own files without an Entrez Gene ID
        if self.files:
            _, sym, back = gene_ids(self.folder, species)
            T, ids, found = [], [], []
            for f in self.files:
                t, kind, info = annotation.read_pathways(f, back, sym, max_sub, species)
                T.append(t)
                ids.append(info.get('ids', {}))
                found.append(info)
                self.skipped[Path(f).name] = (
                    info.get('no_reaction', 0),
                    info.get('too_many', 0),
                    info.get('section', 0),
                )
                self.formats.append(
                    (Path(f).name, kind, len({x[0] for x in t}), len({(x[0], x[10]) for x in t}))
                )
            for x in annotation.merge(T, [p[1] for p in pws], ids=ids):
                r = Row(x)
                self.rows.append(r)
                own[r.pw] = r.pw_name
                for d, k in ((self.by_pw, r.pw), (self.by_intxn, r.intxn), (self.by_mol, r.mol)):
                    d.setdefault(k, []).append(r)
            self.no_id = len({
                r.mol
                for k in own
                for r in self.by_pw[k]
                if r.type not in ('compound', 'dna') and not entrez_ids(r.link)
            })
            pws += [(k, n) for k, n in own.items()]
        self.own = own
        self.own_categories = categories.of_files(found) if self.files else {}
        self.label = ' + '.join(
            ([database_name(source, species, self.folder)] if self.built_in else [])
            + [n for n, *_ in self.formats]
        )
        pws = sorted(((n.lower(), int(float(k))) for k, n in pws), key=lambda t: t[0])
        self.names = [n for n, _ in pws]
        self.nums = [k for _, k in pws]

    def category(self, name):
        """Category of a pathway, see categories.py."""
        return categories.of(name, self.folder, self.own_categories)

    def index(self, pathway):
        """Position in .names from a name, a pathway number or a position."""
        if isinstance(pathway, str):
            return self.names.index(pathway.lower())
        return self.nums.index(pathway) if pathway in self.nums else int(pathway)

    def gene_sets(self):
        """PwNames.mat / PwGenes.mat: Entrez IDs per pathway, in database order."""
        own = self.own if self.source == 'original' else dict(zip(self.nums, self.names))
        sets = [
            {int(z) for r in self.by_pw[k] for z in entrez_ids(r.link) if z.isdigit()}
            for k in own
        ]
        if not self.built_in or self.source != 'original':
            return list(own.values()), sets
        T = pathdb.table('original_gene_sets', self.folder)[1]
        names = [r[0] for r in T]
        # one entry reads '586.587' (two IDs)
        genes = [{int(x) for x in re.findall(r'\d+', r[1])} for r in T]
        k = [i for i, n in enumerate(names) if not exclude.is_excluded(n, self.folder)]
        return [names[i] for i in k] + list(self.own.values()), [genes[i] for i in k] + sets

    def check(self):
        """Is everything there that activity and consistency need? One line per
        pathway: interactions; with an enzyme or regulator; with an inhibitor; without
        an output; that cannot be scored because no input, agent or inhibitor has a known
        gene; genes; and the molecules without a gene (they are skipped)."""
        out = []
        for name, k in zip(self.names, self.nums):
            I, G, bad = {}, set(), []
            for r in self.by_pw.get(k, ()):
                role = ROLE_TYPOS.get(r.role, r.role)
                q = I.setdefault(r.intxn, [set(), []])
                q[0].add(role)
                if r.type in ('compound', 'dna'):
                    continue
                g = set(entrez_ids(r.link))
                G |= g
                if role != 'output':
                    q[1].append(bool(g))
                if not g:
                    bad.append(r.name)
            m = re.search(r'\(([^()]*)\)$', name)
            out.append((
                name,
                m.group(1).upper() if m else 'OWN FILE',
                len(I),
                sum('agent' in q[0] for q in I.values()),
                sum('inhibitor' in q[0] for q in I.values()),
                sum('output' not in q[0] for q in I.values()),
                sum(bool(q[1]) and not any(q[1]) for q in I.values()),
                len(G),
                '; '.join(dict.fromkeys(bad)),
            ))
        return out


CHECK_HEAD = [
    'Pathway',
    'Source',
    'Interactions',
    'With_enzyme_or_regulator',
    'With_inhibitor',
    'Without_output',
    'Not_scorable',
    'Genes',
    'Molecules_without_gene',
]


def sources(folder=None):
    """Pathway files that can be used: names of the columns and rows of the table sources."""
    return pathdb.table('sources', folder)


def check_sources(C):
    """Summary of PathwayDB.check() per source."""
    S = {}
    for c in C:
        q = S.setdefault(c[1], [0] * 6)
        q[0] += 1
        for i in range(5):
            q[i + 1] += c[i + 2]
    return [(s, *q) for s, q in sorted(S.items())]


def write_check(path, db):
    """PathwayDB.check() as a table, and <name>_sources.txt with a summary per source."""
    path = Path(path)
    C = db.check()
    side = path.with_name(path.stem + '_sources.txt')
    side.write_text(
        '\t'.join(['Source', 'Pathways', *CHECK_HEAD[2:7]])
        + '\n'
        + ''.join('\t'.join(map(str, q)) + '\n' for q in check_sources(C)),
        encoding='utf-8',
    )
    path.write_text(
        '\t'.join(CHECK_HEAD) + '\n' + ''.join('\t'.join(map(str, c)) + '\n' for c in C),
        encoding='utf-8',
    )
    return [path, side]


DB_HEAD = [
    'Pathway',
    'Pathway_number',
    'Molecule_type',
    'Molecule',
    'Molecule_number',
    'Gene_IDs',
    'State',
    'Modification',
    'Location',
    'Role',
    'Interaction_ID',
    'Interaction_type',
]


def write_database(path, db):
    """The pathway annotation in use: a table with 12 columns."""
    with open(path, 'w', encoding='utf-8') as f:
        f.write('\t'.join(DB_HEAD) + '\n')
        for r in db.rows:
            f.write(
                '\t'.join([
                    r.pw_name,
                    str(r.pw),
                    r.type,
                    r.name,
                    str(r.mol),
                    r.link,
                    r.state,
                    r.ptm,
                    r.loc,
                    r.role,
                    r.intxn,
                    r.itype,
                ])
                + '\n'
            )


def load_links(path):
    """Row name -> Entrez gene list; tolerates trailing tabs, CRLF and extra columns."""
    out = []
    for l in _lines(path):
        f = l.split('\t')
        if len(f) > 1 and f[0].strip() and f[1].strip():
            out.append((f[0].strip(), f[1].strip()))
    return out


def detect_ids(rows, own=False):
    """Which of ID_TYPES the row names are, and the species of Ensembl IDs ('' otherwise).
    own: a gene annotation file is used, so the row names can be of any species."""
    r = [x.strip() for x in rows[:5000]]
    n = max(1, len(r))
    f = lambda p: sum(bool(re.match(p, x)) for x in r) / n
    for k, v in SPECIES.items():
        if f(v) > 0.5:
            return ID_TYPES[1], k
    if not own and f(r'ENS[A-Z]{3,4}G\d{6,}') > 0.5:
        raise ValueError(
            'These are Ensembl IDs of another species. The program knows human, mouse and rat;'
            ' for other species give a two-column file (row name, human Entrez gene ID).'
        )
    return ID_TYPES[3] if f(r'\d+$') > 0.9 else ID_TYPES[2], ''


# gene columns of all gene tables
GENE_HEAD = ['Chr', 'ensgene', 'entrez', 'symbol', 'gene_description']
_genes = {}


def gene_rows(folder=None, species='human'):
    """All genes of a species: chromosome, Ensembl ID, Entrez ID, symbol, description
    (Ensembl, via annotables)."""
    p = (Path(folder) if folder else data_dir()) / f'gene_ids_{species}.txt'
    key = str(p), p.stat().st_mtime_ns, p.stat().st_size
    if key not in _genes:
        for k in [k for k in _genes if k[0] == key[0]]:
            del _genes[k]
        _genes[key] = [tuple((l.split('\t') + [''] * 5)[:5]) for l in _lines(p)][1:]
    return _genes[key]


def gene_ids(folder=None, species='human'):
    """Ensembl ID -> Entrez ID, symbol -> Entrez ID and Entrez ID -> symbol."""
    ens, sym, back = {}, {}, {}
    for _, e, z, s, _ in gene_rows(folder, species):
        if z.isdigit():
            ens.setdefault(e, z)
            if s:
                sym.setdefault(s.upper(), z)
                back.setdefault(z, s)
    return ens, sym, back


def _species_of(ids, folder, symbols=False):
    """The species that knows most of these Entrez IDs or symbols (written as in its table)."""
    ids = set(ids) - {''}
    n = {
        k: len(ids & set(back.values() if symbols else back))
        for k in SPECIES
        for back in [gene_ids(folder, k)[2]]
    }
    return max(n, key=n.get)


def map_rows(kind, rows, folder=None, symbols=None, species=None):
    """Entrez ID and symbol for every row ('' if unknown).

    kind: one of ID_TYPES or a gene annotation file (GTF, table with a header, or
    two columns; see annotation.read_genes). species: one of SPECIES, or None to find
    it from the IDs. Returns (entrez, symbols, kind used, species)."""
    own = bool(kind) and kind not in ID_TYPES
    found, sp = detect_ids(rows, own)
    if kind == ID_TYPES[0] or not kind:
        kind = found
    if sp and species and sp != species:
        raise ValueError(f'These are Ensembl IDs of {sp}, but the species is set to {species}.')
    species = species or sp
    if kind not in ID_TYPES:
        m, _ = annotation.read_genes(kind)
        got = [
            (m.get(r.strip()) or m.get(annotation._strip(r.strip())) or ('', ''))[:2] for r in rows
        ]
        if not any(e or y for e, y in got):
            raise ValueError(
                'None of the row names was found in the gene annotation file. The first column (or'
                ' gene_id) must hold the same IDs as the count matrix.'
            )
        z = [e for e, _ in got]
        by_symbol = not any(z)
        species = species or _species_of([y for _, y in got] if by_symbol else z, folder, by_symbol)
    elif not species:
        by_symbol = kind == ID_TYPES[2]
        species = _species_of(
            [r.strip() if by_symbol else r.strip().split('.')[0] for r in rows], folder, by_symbol
        )
    ens, sym, back = gene_ids(folder, species)
    if kind == ID_TYPES[1]:
        z = [ens.get(r.strip().split('.')[0].split('_')[0].split('|')[0], '') for r in rows]
    elif kind == ID_TYPES[2]:
        z = [sym.get(r.strip().upper(), '') for r in rows]
    elif kind == ID_TYPES[3]:
        z = [r.strip().split('.')[0] for r in rows]
        z = [x if x.isdigit() else '' for x in z]
    else:
        z = [
            e or ens.get(annotation._strip(r.strip()), '') or sym.get(y.upper(), '')
            for r, (e, y) in zip(rows, got)
        ]
        symbols = [y or back.get(e, '') for e, (_, y) in zip(z, got)]
    s = symbols or [r if kind == ID_TYPES[2] else back.get(e, '') for r, e in zip(rows, z)]
    return z, s, kind, species


def describe(rows, entrez, symbols, kind=None, species='human', folder=None):
    """The five columns GENE_HEAD for every row of a count matrix. entrez, symbols, kind and
    species as found by map_rows(). A gene annotation file (kind) comes first; what it does not
    have is taken from the table of the species, by the Ensembl ID or the Entrez Gene ID. A
    row that is in none of them keeps its name as symbol. If a gene has several Ensembl IDs,
    the one on a chromosome is used rather than one on an additional contig."""
    own = annotation.read_genes(kind)[0] if kind and kind not in ID_TYPES else {}
    by_ens, by_z = {}, {}
    for g in gene_rows(folder, species):
        by_ens.setdefault(g[1], g)
        if g[2] and (g[2] not in by_z or len(g[0]) < 3 <= len(by_z[g[2]][0])):
            by_z[g[2]] = g
    out = []
    for r, e, y in zip(rows, entrez, symbols):
        k = r.strip()
        o = own.get(k) or own.get(annotation._strip(k)) or ('',) * 5
        k = annotation._strip(k.split('_')[0].split('|')[0])
        k = k if re.fullmatch(r'ENS[A-Z]*G\d{6,}', k) else o[3]
        other = k and not re.fullmatch(SPECIES[species], k)
        g = by_ens.get(k)
        z = by_z.get(e, ('',) * 5) if g is None or e and g[2] != e else g
        g = g or z
        out.append((
            o[2] or ('' if other else g[0]),
            k or g[1],
            e,
            y or g[3] or ('' if e or k else r),
            o[4] or g[4] or z[4],
        ))
    return out


def links_for(entrez, rows, weight):
    """(row name, Entrez ID) pairs for the pathway step.  If several rows are the
    same gene (e.g. copies on alternative contigs), the row with the most reads
    is used: a copy without reads would otherwise set the whole gene to 0."""
    best = {}
    for i, e in enumerate(entrez):
        if e and (e not in best or weight[i] > weight[best[e]]):
            best[e] = i
    return [(rows[i], e) for e, i in best.items()]


def _num(s):
    try:
        return float(s)
    except ValueError:
        return np.nan


def _table(path):
    """Header and body cells of a text table (tab or comma; '#' lines skipped)."""
    L = [l for l in _lines(path) if not l.startswith('#')]
    if len(L) < 2:
        raise ValueError('The file has no data rows.')
    sep = '\t' if '\t' in L[0] or '\t' in L[1] else ','
    T = [[c.strip().strip('"') for c in l.split(sep)] for l in L]
    head, body = T[0], T[1:]
    n = max(len(b) for b in body)
    while len(head) < n and all(len(b) < n or b[n - 1] == '' for b in body) and len(head) != n - 1:
        n -= 1  # trailing tabs
    if len(head) == n - 1:
        # header without the corner cell (R write.table)
        head = [''] + head
    if len(head) < n:
        raise ValueError('The number of column labels does not match the number of data columns.')
    return head[:n], [b[:n] + [''] * (n - len(b)) for b in body]


def _numbers(rows):
    try:
        return np.array(rows, dtype=float)
    except ValueError:
        return np.array([[_num(c) for c in r] for r in rows], dtype=float)


def read_matrix(path):
    """(values, row labels, column labels); blank or text cells become NaN."""
    head, body = _table(path)
    if len(head) < 2:
        raise ValueError('No numeric data found. Is the file tab-delimited?')
    X = _numbers([b[1:] for b in body])
    if np.isnan(X).all():
        raise ValueError('No numeric data found. Is the file tab-delimited?')
    return X, [b[0] for b in body], head[1:]


def read_counts(path):
    """Raw count matrix: gene IDs in the first column, one column per sample.

    Annotation columns of featureCounts, nf-core (gene_name) and similar tables
    are recognized by name or because they hold text.  Returns
    (counts, rows, samples, symbols or None, dropped column names).
    """
    head, body = _table(path)
    drop, keep, symbols = [], [], None
    for j in range(1, len(head)):
        h = head[j].lower()
        col = [b[j] for b in body[:200]]
        text = np.isnan([_num(c) for c in col]).mean() > 0.5
        if h in ANNOTATION or text:
            drop.append(head[j])
            if h in SYMBOL_COLUMNS and symbols is None:
                symbols = ['' if b[j] in ('NA', 'nan') else b[j] for b in body]
        else:
            keep.append(j)
    if not keep:
        raise ValueError('No numeric data found. Is the file tab- or comma-delimited?')
    rows = [b[0] for b in body]
    if len(set(rows)) < len(rows):
        d = next(r for i, r in enumerate(rows) if r in set(rows[:i]))
        raise ValueError(
            f'{len(rows) - len(set(rows)):,} row names occur more than once (e.g. {d}). Use unique'
            ' gene IDs, or add the counts of repeated genes first.'
        )
    return (
        _numbers([[b[j] for j in keep] for b in body]),
        rows,
        [head[j] for j in keep],
        symbols,
        drop,
    )


def write_matrix(path, X, rows, cols, corner='-', fmt='%1.6f'):
    with open(path, 'w', encoding='utf-8') as f:
        f.write('\t'.join([corner, *map(str, cols)]) + '\n')
        for r, v in zip(rows, np.asarray(X, float)):
            f.write(str(r) + '\t' + '\t'.join('0' if x == 0 else fmt % x for x in v) + '\n')


def match_samples(path, samples):
    """Values in sample order from a two-column file (name, value; any row order,
    header allowed) or a one-column file already in sample order."""
    rows = [[c.strip() for c in l.split('\t')] for l in _lines(path)]
    if all(len(r) >= 2 for r in rows):
        m = {r[0]: r[1] for r in rows}
        missing = [s for s in samples if s not in m]
        if missing:
            raise ValueError(f'No value for {len(missing)} sample(s), e.g. {missing[0]}')
        return [m[s] for s in samples]
    if len(rows) != len(samples):
        raise ValueError(f'{len(rows)} values for {len(samples)} samples')
    return [r[0] for r in rows]
