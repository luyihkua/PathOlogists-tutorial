"""Gene annotation and pathway annotation files.

Gene annotation   GTF/GFF (chromosome, gene_id, gene_name, description), a table with a
                  header (gene ID; symbol, entrez, chr, ensgene, description), or two
                  columns (row name, Entrez gene ID); .gz is accepted.
Pathway annotation, all turned into one table with 12 columns, in
which every interaction lists its molecules by role (as in the NCI Pathway
Interaction Database): input, agent, inhibitor, output.

  format            input        agent                    inhibitor               output
  PathOlogist/PID   input        agent                    inhibitor               output
  KEGG KGML         substrate    enzyme of the reaction   -                       product
    relation        target       source (activation)      source (inhibition)     target
  BioPAX Level 3    left         controller (Catalysis,   controller (control-    right
    (Reactome, ...)              ACTIVATION)              Type INHIBITION...)

The gene column (LL: NCBI Entrez Gene ID) keeps how a molecule is built: genes joined
by a comma are all needed (complex); (a|b) are alternatives (gene family). NOID: a
molecule without an Entrez Gene ID, e.g. a protein of a virus; it is skipped. UniProt
numbers are not used: a file that has no Entrez Gene ID is read by its gene symbols.
"""

import gzip
import re
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path

from . import exclude, pathdb

# Reactome: largest number of pathways inside a pathway
MAX_SUB = 2
# Reactome: sections whose pathways are not used; see also exclude.py
LEFT_OUT = ('Disease', 'Drug ADME')
# mark of a molecule without an Entrez Gene ID
NOID = 'NOID:'
# start of a name such as 'UniProt:Q13158 FADD'
CODED = r'^(UniProt|ENSEMBL|NCBI RefSeq|EMBL|miRBase):\S+\s+'
# proteins that are made by several identical genes, e.g. histone H4; a file lists all of
# these genes as names of the protein, and they are used as a gene family
SAME = r'^(H2AC|H2BC|H3C|H3-3|H4C|HBA|CGB|GSTT2|USP17L|NXF2|OR4F|OR2A)\d*[A-Z]?$'
ROLES = ('input', 'agent', 'inhibitor', 'output')
SYMBOLS, ENTREZ = (
    'gene_name',
    'gene_symbol',
    'symbol',
    'hugo',
    'hgnc_symbol',
    'name',
    'genename',
), (
    'entrez',
    'entrezid',
    'entrez_id',
    'entrezgene',
    'entrezgene_id',
    'ncbi_gene_id',
    'geneid',
    'gene_id_entrez',
)
CHROMOSOME = ('chr', 'chrom', 'chromosome', 'chromosome_name', 'seqname')
ENSEMBL = ('ensgene', 'ensembl', 'ensembl_id', 'ensembl_gene_id', 'gene_id')
DESCRIPTION = ('description', 'gene_description', 'gene_title', 'genename_full', 'full_name')


def _open(path):
    return (
        gzip.open(path, 'rt', encoding='utf-8', errors='replace')
        if str(path).lower().endswith('.gz')
        else open(path, encoding='utf-8-sig', errors='replace')
    )


def _strip(gene):
    return re.sub(r'(?<=\d)\.\d+$', '', gene)


def chromosome(t):
    """'chr1' and '1' are the same; 'M' is 'MT'."""
    t = re.sub(r'^chr(?=[0-9XYM])', '', t.strip(), flags=re.I)
    return 'MT' if t == 'M' else t


def read_genes(path):
    """{gene ID: (Entrez ID, symbol, chromosome, Ensembl ID, description)} and the format
    found; what the file does not have is ''."""
    out = {}
    if re.search(r'\.(gtf|gff|gff3)(\.gz)?$', str(path).lower()):
        with _open(path) as f:
            for l in f:
                c = l.split('\t', 8)
                if len(c) < 9 or l[0] == '#':
                    continue
                g = re.search(r'gene_id[ =]"?([^";]+)', c[8])
                if g:
                    k = _strip(g.group(1).strip())
                    if k not in out:
                        s = re.search(r'(?:gene_name|gene|Name)[ =]"?([^";]+)', c[8])
                        z = re.search(r'GeneID:(\d+)', c[8])
                        d = re.search(r'(?:description|product)[ =]"?([^";]+)', c[8])
                        out[k] = (
                            z.group(1) if z else '',
                            s.group(1).strip() if s else '',
                            chromosome(c[0]),
                            '',
                            _clean(d.group(1)) if d else '',
                        )
        if not out:
            raise ValueError('No gene_id was found in this GTF/GFF file.')
        return out, 'GTF/GFF'
    with _open(path) as f:
        L = [l.rstrip('\r\n') for l in f if l.strip() and l[0] != '#']
    sep = '\t' if L and '\t' in L[0] else ','
    T = [[x.strip().strip('"') for x in l.split(sep)] for l in L]
    h = [x.lower() for x in T[0]] if T else []
    s = next((i for i, x in enumerate(h) if i and x in SYMBOLS), None)
    z = next((i for i, x in enumerate(h) if i and x in ENTREZ), None)
    more = [
        next((i for i, x in enumerate(h) if i and x in w), None)
        for w in (CHROMOSOME, ENSEMBL, DESCRIPTION)
    ]
    kind = 'table with a header'
    if s is None and z is None:
        z, kind, more = 1, 'two columns', [None] * 3
    else:
        T = T[1:]
    cell = lambda r, i: '' if i is None or i >= len(r) or r[i] in ('NA', 'nan') else r[i]
    for r in T:
        e, y = cell(r, z), cell(r, s)
        if r[0] and (e or y) and (not e or re.fullmatch(r'\d+(\.0)?', e)):
            c, g, d = (cell(r, i) for i in more)
            out.setdefault(_strip(r[0]), (e.split('.')[0], y, chromosome(c), _strip(g), d))
    if not out:
        raise ValueError(
            'No gene annotation found. Use a GTF file, a table with the columns gene ID, symbol'
            ' and/or entrez, or two columns: row name and Entrez gene ID.'
        )
    return out, kind


# ------------------------------------------------------------------- pathways
def read_pathways(
    path, symbol_of=None, entrez_of=None, max_sub=MAX_SUB, species='human'
):
    """Rows of the 12 columns (text) from one file, the format found, and a dict with
    the Reactome IDs of the pathways and the number of pathways left out.
    symbol_of: Entrez ID -> symbol; entrez_of: symbol -> Entrez ID; max_sub: see
    _biopax(); species: file taken from Reactome's biopax.zip, and organism whose gene
    symbols are looked up."""
    with _source(path, species) as f:
        top = f.read(4000).decode('utf-8', 'replace')
    if re.search(r'<!DOCTYPE pathway|<pathway\s', top):
        info = dict(section=0)
        n = re.search(r'<pathway\s[^>]*number="(\d+)"', top)
        if n and exclude.kegg_section(n[1]):
            raise ValueError(LEFT_ONLY)
        r = _sort_out(_kgml(path, symbol_of or {}), info)
        k = n and next((x[3] for x in pathdb.table('kegg_maps')[1] if x[0] == n[1]), '')
        info['tops'] = {r[0][0]: [k]} if k else {}
        return r, 'KEGG KGML', info
    if 'biopax-level3' in top:
        r, info = _biopax(path, entrez_of or {}, max_sub, species)
        return _sort_out(r, info), 'BioPAX Level 3', info
    if 'biopax-level2' in top or '<sbml' in top or 'http://pathvisio.org' in top:
        raise ValueError(
            'This format cannot be read. Use BioPAX Level 3 (Reactome, Pathway Commons), KEGG KGML'
            ' or the 12-column table.'
        )
    rows = []
    with _open(path) as f:
        for l in f:
            c = l.rstrip('\r\n').split('\t')
            if len(c) >= 11 and c[9].strip() in ROLES:
                c = (c + [''])[:12]
                c[5] = re.sub(r'UP:[A-Za-z0-9-]+', NOID + 'protein', c[5])
                rows.append(c)
    if not rows:
        raise ValueError(
            'No interaction found. A pathway annotation is a KEGG KGML file, a BioPAX Level 3 file'
            ' or a tab-separated table with 12 columns: pathway, pathway number, molecule type,'
            ' molecule name, molecule number, Entrez Gene IDs (LL:...), state, modification,'
            ' location, role (input, agent, inhibitor, output), interaction number, interaction'
            ' type.'
        )
    info = dict(section=0)
    return _sort_out(rows, info), 'PathOlogist table', info


LEFT_ONLY = (
    'This file holds only pathways of diseases or drugs. They are not used (see'
    ' the tab "Left out").'
)


def _sort_out(rows, info):
    """Leave out the pathways of diseases and drugs."""
    bad = {n for n in {r[0] for r in rows} if exclude.is_excluded(n)}
    if not bad:
        return rows
    info['section'] += len(bad)
    if 'ids' in info:
        info['ids'] = {n: k for n, k in info['ids'].items() if n not in bad}
    rows = [r for r in rows if r[0] not in bad]
    if not rows:
        raise ValueError(LEFT_ONLY)
    return rows


def no_id(name):
    """Gene column of a molecule without an Entrez Gene ID."""
    t = re.sub(CODED, '', name)
    t = t[len(NOID) :] if t.startswith(NOID) else t
    return NOID + (re.sub(r'[^A-Za-z0-9]+', '_', t).strip('_') or 'protein')


def _clean(t):
    return re.sub(r'\s+', ' ', t or '').strip()


class _Writer:
    """Collects the rows; the same molecule always gets the same number."""

    def __init__(self):
        self.rows, self.mol, self.k = [], {}, 0

    def add(self, pathway, kind, members):
        """members: (role, type, name, link, state, modification, location)."""
        r = {m[0] for m in members}
        if not members or not r & {'input', 'output'}:
            return
        self.k += 1
        seen = set()
        for role, typ, name, link, state, mod, loc in members:
            key = (typ, name, link, state, mod, loc)
            if (role, key) not in seen:
                seen.add((role, key))
                self.rows.append([
                    pathway,
                    '1',
                    typ,
                    name,
                    str(self.mol.setdefault(key, len(self.mol) + 1)),
                    link,
                    state,
                    mod,
                    loc,
                    role,
                    str(self.k),
                    kind,
                ])


def _kgml(path, symbol_of):
    """Reactions: substrate -> input, product -> output, enzyme -> agent.
    Relations: the target is input and output, the source is agent or inhibitor;
    gene expression has the DNA as input (as in the PathOlogist database)."""
    with _open(path) as f:
        root = ET.fromstring(re.sub(r'<!DOCTYPE[^>]*>', '', f.read()))
    E, W = {}, _Writer()
    title = _clean(root.get('title') or root.get('name')) + '(KEGG)'
    el = {e.get('id'): e for e in root.iter('entry')}
    for i, e in el.items():
        ids = e.get('name', '').split()
        g = [x.split(':')[1] for x in ids if re.fullmatch(r'[a-z]{3,4}:\d+', x) and x[:3] != 'cpd']
        lab = e.find('graphics')
        lab = _clean(lab.get('name') if lab is not None else '').split(',')[0].rstrip(
            '.'
        ) or ' '.join(x.split(':')[-1] for x in ids)
        t = e.get('type')
        if t == 'compound':
            E[i] = ('compound', lab, '')
        elif t in ('gene', 'ortholog', 'enzyme'):
            E[i] = (
                'protein',
                (
                    ','.join(symbol_of.get(x, x) for x in g)
                    if g and all(x in symbol_of for x in g)
                    else lab
                ),
                '(' * (len(g) > 1) + '|'.join('LL:' + x for x in g) + ')' * (len(g) > 1),
            )
    for i, e in el.items():
        if e.get('type') == 'group':
            m = [E[c.get('id')] for c in e.findall('component') if c.get('id') in E]
            E[i] = ('complex', '/'.join(x[1] for x in m), ','.join(x[2] for x in m if x[2]))
    member = lambda role, i: (role, *E[i], '', '', '')
    react = list(root.iter('reaction'))
    by_name = {}
    for r in react:
        by_name.update({
            x.get('name'): x.get('id')
            for x in (*r.findall('substrate'), *r.findall('product'))
            if x.get('id')
        })
    for r in react:
        names = set(r.get('name', '').split())
        side = lambda t: [
            (
                member(q, x.get('id'))
                if x.get('id') in E
                else (q, 'compound', x.get('name', '').split(':')[-1], '', '', '', '')
            )
            for x in r.findall(t)
            for q in ['input' if t == 'substrate' else 'output']
        ]
        # alternative enzymes: one interaction each
        for i in [
            i
            for i, e in el.items()
            if i in E and e.get('type') != 'compound' and names & set(e.get('reaction', '').split())
        ] or [None]:
            W.add(
                title,
                'reaction',
                side('substrate') + side('product') + ([member('agent', i)] if i else []),
            )
    order = (
        'phosphorylation',
        'dephosphorylation',
        'ubiquitination',
        'methylation',
        'glycosylation',
        'inhibition',
        'repression',
        'activation',
        'expression',
        'binding/association',
        'dissociation',
        'indirect effect',
        'state change',
        'missing interaction',
    )
    for r in root.iter('relation'):
        a, b, t = r.get('entry1'), r.get('entry2'), r.get('type')
        s = {x.get('name') for x in r.findall('subtype')}
        if a not in E or b not in E or t == 'maplink' or (t == 'ECrel' and react):
            continue
        neg = s & {'inhibition', 'repression'}
        kind = next((x for x in order if x in s), 'interaction')
        first = (
            ('input', 'dna', 'dna', '', '', '', '')
            if t == 'GErel' or kind in ('expression', 'repression')
            else member('input', b)
        )
        W.add(
            title,
            'expression' if kind == 'repression' else kind,
            [first, member('output', b), member('inhibitor' if neg else 'agent', a)],
        )
    if not W.rows:
        raise ValueError('No reaction or relation was found in this KGML file.')
    return W.rows


CONVERSIONS = {
    'BiochemicalReaction': 'reaction',
    'ComplexAssembly': 'binding',
    'Transport': 'translocation',
    'TransportWithBiochemicalReaction': 'translocation',
    'Degradation': 'degradation',
    'Conversion': 'conversion',
    'TemplateReaction': 'expression',
}
TYPES = {
    'Protein': 'protein',
    'Complex': 'complex',
    'SmallMolecule': 'compound',
    'Dna': 'dna',
    'DnaRegion': 'dna',
    'Rna': 'rna',
    'RnaRegion': 'rna',
    'PhysicalEntity': 'protein',
}


def join_genes(op, parts):
    """Gene structure of a molecule: ('id', 'LL:5'), ('and', (...)) for a complex,
    ('or', (...)) for a family; flat, without repeats."""
    out = []
    for p in parts:
        for q in () if p is None else p[1] if p[0] == op else (p,):
            if q not in out:
                out.append(q)
    return None if not out else out[0] if len(out) == 1 else (op, tuple(out))


def link_text(x):
    """Gene structure as text: a comma joins parts that are all needed, (a|b) are
    alternatives, e.g. LL:5,(LL:7|LL:8|(LL:1,LL:2))."""
    if x is None:
        return ''
    if x[0] == 'id':
        return x[1]
    return (
        ','.join(map(link_text, x[1]))
        if x[0] == 'and'
        else '('
        + '|'.join('(' + link_text(q) + ')' if q[0] == 'and' else link_text(q) for q in x[1])
        + ')'
    )


# name in the files of Reactome, taxonomy number
ORGANISMS = {
    'human': ('homo.sapiens', '9606'),
    'mouse': ('mus.musculus', '10090'),
    'rat': ('rattus.norvegicus', '10116'),
}


def _source(path, species='human'):
    """The file itself, the unpacked .gz, or the file of the species in Reactome's biopax.zip."""
    p = str(path).lower()
    if p.endswith('.zip'):
        z = zipfile.ZipFile(path)
        n = [x for x in z.namelist() if re.search(r'(owl|xml)$', x, re.I)]
        h = [x for x in n if re.search(ORGANISMS[species][0], x, re.I)] or n * (len(n) == 1)
        if not h:
            raise ValueError(f'No BioPAX file (.owl) for {species} was found in this zip file.')
        return z.open(h[0])
    return gzip.open(path, 'rb') if p.endswith('.gz') else open(path, 'rb')


def _biopax(path, entrez_of, max_sub, species='human'):
    """Conversion: left -> input, right -> output.  Catalysis, Control, Modulation and
    TemplateReactionRegulation: controller -> agent, or inhibitor if the controlType
    starts with INHIBITION.

    * Alternative enzymes give one interaction each. A regulator that is no enzyme
      is a further agent of these interactions; without any enzyme, every regulator
      gives one interaction.
    * A complex needs all its parts, a family (memberPhysicalEntity) is a list of
      alternatives; both are kept in the gene column, see link_text().
    * Genes: Entrez Gene ID from the file, otherwise from the gene symbol.
    * Reactome: only pathways with reactions of their own and at most max_sub
      pathways inside (max_sub=None: all), and none of the sections Disease and Drug
      ADME."""
    RDF = '{http://www.w3.org/1999/02/22-rdf-syntax-ns#}'
    N, order = {}, []
    loc = lambda t: t.split('}')[-1]

    def node(e):
        i = e.get(RDF + 'about') or e.get(RDF + 'ID') or f'_{len(order)}'
        i = i.lstrip('#')
        if i not in N:
            N[i] = (loc(e.tag), {})
            order.append(i)
        d = N[i][1]
        for p in e:
            t = loc(p.tag)
            if t == 'comment':
                continue
            r = p.get(RDF + 'resource')
            v = [r.lstrip('#')] if r else [node(c) for c in p] if len(p) else [_clean(p.text)]
            d.setdefault(t, []).extend(x for x in v if x)
        return i

    # piece by piece: the complete Reactome file is large
    with _source(path, species) as f:
        base, depth, root = '', 0, None
        for event, e in ET.iterparse(f, ('start', 'end')):
            if event == 'start':
                if root is None:
                    root = e
                    base = e.get('{http://www.w3.org/XML/1998/namespace}base', '')
                depth += 1
            else:
                depth -= 1
                if depth == 1:
                    if 'biopax' in e.tag:
                        node(e)
                    root.clear()
    ref = lambda i: (
        i
        if i in N
        else (
            i.split('#')[-1]
            if i.split('#')[-1] in N
            else base + '#' + i if base + '#' + i in N else None
        )
    )
    val = lambda i, p: N[i][1].get(p, [])
    obj = lambda i, p: [r for r in map(ref, val(i, p)) if r]
    name = lambda i: next(
        (val(i, p)[0] for p in ('displayName', 'standardName', 'name') if val(i, p)),
        re.split(r'[#/:]', i)[-1],
    )
    memo, by_name = {}, {}

    def own_species(r):
        """Gene symbols are used only for molecules of the species, not e.g. of a virus."""
        o = obj(r, 'organism')
        return not o or any(
            ORGANISMS[species][1] in val(x, 'id') or re.search(ORGANISMS[species][0], name(x), re.I)
            for q in o
            for x in [q, *obj(q, 'xref')]
        )

    def by_symbol(names):
        # Reactome puts the present symbol after the accession; the names that follow are
        # old ones, which can be the present symbol of another gene
        for n in [n for n in names if re.match(CODED, n)][:1] or names:
            for x in (re.sub(CODED, '', n), n):
                x = re.sub(r'\s+(pre-mRNA|mRNA|gene|RNA)$', '', x).strip().upper()
                if x in entrez_of:
                    g = [x]
                    if re.match(SAME, x):
                        g += [y.upper() for y in names if re.match(SAME, y.upper())]
                    return join_genes(
                        'or',
                        [
                            ('id', 'LL:' + i)
                            for i in dict.fromkeys(entrez_of[y] for y in g if y in entrez_of)
                        ],
                    )

    def one(r, names):
        """Gene ID of a reference (or of a molecule that has no reference)."""
        got = None
        protein = 'uniprot' in r.lower()
        for x in obj(r, 'xref'):
            db, k = ' '.join(val(x, 'db')).lower(), ' '.join(val(x, 'id'))
            protein = protein or 'uniprot' in db
            if re.search(r'entrez|ncbi gene|geneid', db) and k.isdigit():
                got = got or ('id', 'LL:' + k)
            elif 'hgnc symbol' in db and k.upper() in entrez_of:
                got = got or ('id', 'LL:' + entrez_of[k.upper()])
        got = (
            got
            or (
                by_symbol(
                    [*val(r, 'displayName'), *val(r, 'standardName'), *val(r, 'name'), *names]
                )
                if own_species(r)
                else None
            )
        )
        n = [*val(r, 'displayName'), *val(r, 'standardName'), *val(r, 'name'), *names]
        if not got and (protein or n and n[0].startswith(NOID)):
            got = ('id', no_id(n[0] if n else ''))
        return got

    def genes(i, depth=0):
        """Gene structure of a molecule: its own gene, all parts of a complex, any
        member of a family."""
        if i in memo:
            return memo[i]
        memo[i] = None
        k = N[i][0]
        if k in ('SmallMolecule', 'Dna', 'DnaRegion') or depth > 20:
            return None
        parts = join_genes('and', [genes(c, depth + 1) for c in obj(i, 'component')])
        alt = join_genes('or', [genes(c, depth + 1) for c in obj(i, 'memberPhysicalEntity')])
        out = parts or alt
        if out is None and k != 'Complex':
            for r in obj(i, 'entityReference'):
                own = one(r, val(i, 'displayName') + val(i, 'name'))
                out = (
                    join_genes('or', [one(q, []) for q in obj(r, 'memberEntityReference')])
                    if own is None or str(own[1]).startswith(NOID)
                    else None
                )
                out = out or own
                if out:
                    break
            else:
                if k in ('Rna', 'RnaRegion'):
                    g = by_symbol(val(i, 'displayName') + val(i, 'name'))
                    out = g
        memo[i] = out
        return out

    def silent(i, depth=0):
        """No gene can be expected: small molecules, DNA, polymers, and complexes of these."""
        k = N[i][0]
        q = obj(i, 'component') + obj(i, 'memberPhysicalEntity')
        return (
            k in ('SmallMolecule', 'Dna', 'DnaRegion')
            or (k == 'PhysicalEntity' or bool(q))
            and depth < 20
            and all(silent(c, depth + 1) for c in q)
        )

    def member(role, i):
        g = genes(i)
        t = TYPES.get(N[i][0], 'protein')
        # e.g. a PID complex whose parts are listed elsewhere under the same name
        if g is None and not silent(i):
            g = next(
                (by_name[n] for n in val(i, 'displayName') + val(i, 'name') if n in by_name), None
            )
        if g is None and silent(i) and t != 'dna':
            t = 'compound'
        elif N[i][0] == 'PhysicalEntity' and g and g[0] == 'and':
            t = 'complex'
        lo = next((v for q in obj(i, 'cellularLocation') for v in val(q, 'term')), '')
        mod = sorted({
            _clean(v)
            for f in obj(i, 'feature')
            for q in obj(f, 'modificationType')
            for v in val(q, 'term')[:1]
        })
        return (
            role,
            t,
            name(i),
            '' if t in ('compound', 'dna') else link_text(g),
            '',
            ', '.join(mod),
            lo,
        )

    control = {}
    for i in order:
        if N[i][0] in TYPES and genes(i):
            for n in val(i, 'displayName') + val(i, 'name'):
                by_name.setdefault(n, genes(i))
        if val(i, 'controlled') and val(i, 'controller'):
            for c in obj(i, 'controlled'):
                control.setdefault(c, []).append(i)

    def controllers(i, kegg, depth=0):
        """One entry per control: (is an enzyme, [controllers], inhibits). Controllers of
        one control are all needed; in files made from KEGG they are alternatives."""
        for c in control.get(i, ()) if depth < 4 else ():
            neg = ' '.join(val(c, 'controlType')).upper().startswith('INHIBITION')
            q = [x for x in obj(c, 'controller') if N[x][0] in TYPES]
            for m in [[x] for x in q] if kegg else [q] if q else []:
                yield N[c][0] == 'Catalysis', m, neg
            yield from controllers(c, kegg, depth + 1)

    def own(p):
        """Reactions of the pathway itself."""
        for c in obj(p, 'pathwayComponent'):
            if N[c][0] in CONVERSIONS:
                yield c
            elif N[c][0] != 'Pathway':
                yield from (q for q in obj(c, 'controlled') if N[q][0] in CONVERSIONS)

    inside = lambda p: [c for c in obj(p, 'pathwayComponent') if N[c][0] == 'Pathway']

    def below(p, seen):
        """All pathways inside a pathway, at any depth."""
        for c in inside(p):
            if c not in seen:
                seen.append(c)
                below(c, seen)
        return seen

    W = _Writer()
    info = dict(ids={}, tops={}, pathways=0, no_reaction=0, too_many=0, section=0)
    P = [i for i in order if N[i][0] == 'Pathway']
    plan = []
    used = set()

    def source(p):
        n = re.sub(
            r'[^A-Za-z0-9 /_-]', '', name(obj(p, 'dataSource')[0]) if obj(p, 'dataSource') else ''
        ).upper()
        return (
            'NCI/NATURE'
            if 'pid.nci' in base or 'PATHWAY INTERACTION DATABASE' in n or n == 'PID'
            else (
                'KEGG'
                if n.startswith('KEGG')
                else 'REACTOME' if 'reactome' in base else n[:20].strip() or 'BIOPAX'
            )
        )

    parents = {}
    for p in P:
        for c in inside(p):
            parents.setdefault(c, []).append(p)

    def tops(p, seen=()):
        """Names of the pathways at the top of the hierarchy above p (or of p itself)."""
        up = [q for q in parents.get(p, ()) if q not in seen]
        return set().union(*(tops(q, (*seen, p)) for q in up)) if up else {name(p)}

    out = set()
    for p in P:
        if name(p) in LEFT_OUT and source(p) == 'REACTOME':
            out |= {p, *below(p, [])}
    for p in P:
        q = [p, *(x for x in below(p, []) if x != p)]
        s = list(dict.fromkeys(c for x in q for c in own(x)))
        used.update(s)
        info['pathways'] += 1
        if p in out:
            info['section'] += 1
            continue
        if not s:
            info['no_reaction'] += 1
            continue
        if 'REACTOME' in source(p) and max_sub is not None:
            if not any(True for _ in own(p)):
                info['no_reaction'] += 1
                continue
            if len(q) - 1 > max_sub:
                info['too_many'] += 1
                continue
        plan.append((p, s))
    rest = [i for i in order if N[i][0] in CONVERSIONS and i not in used]
    if rest and not used:
        plan = [(None, rest)]
    taken = {}
    for p, s in plan:
        t = name(p) if p else re.sub(r'\.(owl|xml|rdf)(\.gz)?$', '', Path(path).name, flags=re.I)
        src = source(p) if p else 'BIOPAX'
        t = f'{t}({src})'
        taken[t] = n = taken.get(t, 0) + 1
        t = t if n == 1 else f'{t[:t.rindex("(")]} [{n}]({src})'
        if p:
            info['tops'][t] = sorted(tops(p) - set(LEFT_OUT))
            info['ids'][t] = next(
                (
                    k
                    for x in obj(p, 'xref')
                    for k in val(x, 'id')
                    if re.fullmatch(r'R-[A-Z]{3}-\d+', k)
                ),
                '',
            )
        for c in s:
            k = N[c][0]
            a, b = (
                (obj(c, 'template'), obj(c, 'product'))
                if k == 'TemplateReaction'
                else (obj(c, 'left'), obj(c, 'right'))
            )
            if ' '.join(val(c, 'conversionDirection')).upper() == 'RIGHT-TO-LEFT' or any(
                ' '.join(val(q, 'catalysisDirection')).upper() == 'RIGHT-TO-LEFT'
                for q in control.get(c, ())
            ):
                a, b = b, a
            q = [member('input', x) for x in a] or (
                [('input', 'dna', 'dna', '', '', '', '')] if k == 'TemplateReaction' else []
            )
            g = list(controllers(c, 'KEGG' in src))
            down = [member('inhibitor', x) for _, m, neg in g if neg for x in m]
            enzymes = [m for z, m, neg in g if z and not neg]
            helpers = [m for z, m, neg in g if not z and not neg]
            more = [member('agent', x) for m in helpers for x in m] if enzymes else []
            kind = CONVERSIONS[k] if src != 'REACTOME' else re.sub(r'\s+', ' ', name(c))
            for m in enzymes or helpers or [[]]:
                W.add(
                    t,
                    kind,
                    q
                    + [member('agent', x) for x in m]
                    + more
                    + down
                    + [member('output', x) for x in b],
                )
    if not W.rows:
        raise ValueError(
            'No pathway with input and output molecules was found in this BioPAX file'
            + (' that fits the Reactome rule.' if info['no_reaction'] or info['too_many'] or out else '.')
        )
    return W.rows, info


def merge(tables, taken=(), first=9, ids=()):
    """One database from several files: pathways, molecules and interactions are
    numbered anew (first: leading digit of the numbers); pathway names stay unique,
    also against `taken`. ids: {pathway: Reactome ID} per file; a pathway that is in
    several files is used once."""
    out, pw, mol, ix, names, seen = [], {}, {}, {}, {x.lower() for x in taken}, {}
    for t, rows in enumerate(tables):
        for r in rows:
            k = (t, r[0], r[1])
            z = ids[t].get(r[0]) if t < len(ids) else None
            if z and seen.setdefault(z, t) != t:
                continue
            if k not in pw:
                n, j = r[0], 1
                while n.lower() in names:
                    j += 1
                    q = r[0].rfind('(')
                    n = (
                        f'{r[0][:q]} [{j}]{r[0][q:]}'
                        if q > 0 and r[0][-1] == ')'
                        else f'{r[0]} [{j}]'
                    )
                names.add(n.lower())
                pw[k] = (n, len(pw) + first * 100000 + 1)
            m = (r[2], r[3], r[5], r[6], r[7], r[8])
            q = (t, r[0], r[1], r[10])
            n, p = pw[k]
            out.append([
                n,
                str(p),
                r[2],
                r[3],
                str(mol.setdefault(m, len(mol) + first * 1000000 + 1)),
                r[5],
                r[6],
                r[7],
                r[8],
                r[9],
                str(ix.setdefault(q, len(ix) + first * 10000000 + 1)),
                r[11],
            ])
    return out
