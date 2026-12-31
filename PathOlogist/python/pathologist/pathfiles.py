"""Maintenance of the pathway databases (command line only, both programs read the result).

python -m pathologist pathways FILE... --out table.txt
    turns pathway files (BioPAX Level 3, KEGG KGML, 12-column tables) into one
    12-column table, for example after a new Reactome release

    --species mouse (or rat) takes this species from Reactome's biopax.zip;
    --from-human with it converts human pathways with orthologs

convert() made the mouse and rat databases from the human ones, with the tables
orthologs_mouse and orthologs_rat of data/pathway_database.txt (orthologs that at least 3 sources of HCOP support). BIOCARTA_FIXES corrects entries of
BioCarta in which a complex is stored as one protein with several genes, or in which
interchangeable genes are listed like the parts of a complex.

write_biopax() writes a part of the original PathOlogist file as BioPAX Level 3; the
file pathway_files/BioCarta_PID.bp3.owl.gz was made with it.
"""

import gzip
import re
from pathlib import Path
from xml.sax.saxutils import escape

from . import annotation, data, pathdb

# Interchangeable genes that BioCarta lists inside complexes as if all were needed
BIOCARTA_FAMILIES = [
    'CALM1 CALM2 CALM3',
    'PRKACA PRKACB PRKACG',
    'PRKAR1A PRKAR1B PRKAR2A PRKAR2B',
    'PIK3CA PIK3CG',
    'PPP3CA PPP3CB PPP3CC',
    'CAMK2A CAMK2B CAMK2D CAMK2G',
    'CAMK1 CAMK1G',
    'CAMKK1 CAMKK2',
    'CCNE1 CCNE2',
    'CCNB1 CCNB2',
    'CDK1 CDK2 CDK3 CDK4 CDK5 CDK6 CDK7 CDK8',
    'CDC25A CDC25B CDC25C',
    'STAT5A STAT5B',
    'MAPK1 MAPK3',
    'MAP2K1 MAP2K2',
    'PRKCA PRKCB',
    'RAP1A RAP1B',
    'PAK1 PAK2 PAK3 PAK4 PAK5 PAK6',
    'PRKAA1 PRKAA2',
    'PRKAB1 PRKAB2',
    'PRKAG1 PRKAG2 PRKAG3',
    'PIP5K1A PIP5K1B',
    'ADCY1 ADCY2 ADCY3',
    'PDE3A PDE3B',
    'PDE6A PDE6B',
    'MEF2A MEF2B MEF2C MEF2D',
    'ETS1 ETS2',
    'FOXO1 FOXO3 FOXO4',
    'NFATC1 NFATC2 NFATC3 NFATC4',
    'IRF1 IRF2 IRF3 IRF4 IRF5 IRF6 IRF7',
    'MAFF MAFG MAFK',
    'CREBBP EP300',
    'NCOR1 NCOR2',
    'HDAC1 HDAC2',
    'HDAC2 HDAC5',
    'SIN3A SIN3B',
    'EZH1 EZH2',
    'RBBP4 RBBP7',
    'TOP2A TOP2B',
    'H3-3A H3-3B',
    'SUMO2 SUMO3',
    'UBE2E1 UBE2E2 UBE2E3',
    'UBE2G1 UBE2G2',
    'UBE2E2 UBE2L3 UBE2L6',
    'BIRC2 BIRC3',
    'TNFRSF1A TNFRSF1B',
    'TNFRSF10A TNFRSF10B',
    'IRAK1 IRAK2 IRAK3',
    'TGFB1 TGFB2 TGFB3',
    'BMP10 BMP2 BMP4 BMP5 BMP7',
    'NRG1 NRG2 NRG3 NRG4',
    'TFF1 TFF2 TFF3',
    'EDNRA EDNRB',
    'LPAR1 LPAR2 LPAR3',
    'PAQR5 PAQR7',
    'GABRA1 GABRA2 GABRA3 GABRA4 GABRA5 GABRA6',
    'GRIN2A GRIN2B GRIN2C GRIN2D',
    'KLRC1 KLRC2 KLRC3 KLRC4',
    'HBA1 HBA2',
    'WNT8A WNT8B',
    'WASF1 WASF2 WASF3',
    'ARPC1A ARPC1B',
    'ACTN1 ACTN2 ACTN3 ACTN4',
    'CTNNA1 CTNNA2 CTNNA3',
    'LAMA1 LAMA2 LAMA3 LAMA4 LAMA5',
    'LAMB1 LAMB2 LAMB3',
    'LAMC1 LAMC2 LAMC3',
    'CAPNS1 CAPNS2',
    'EIF4G1 EIF4G2 EIF4G3',
    'EIF4A1 EIF4A2',
    'PTBP1 PTBP2',
    'SYNJ1 SYNJ2',
    'KDELR1 KDELR2 KDELR3',
    'APH1A APH1B',
    'AGO1 AGO2 AGO3',
    'CELA1 CELA2A CELA2B CELA3B ELANE',
    'PTGS1 PTGS2',
    'SOD1 SOD2 SOD3',
    'TOB1 TOB2',
    'ADRA1B ADRB2 AGTR2 CCR3 CCR5 CHRM1 CXCR4 FPR1 HTR2C P2RY2 PTGER1',
    '155971 AGT CCL11 CCL4 CXCL12 EDN1 F2',
]
# Entries of BioCarta that are complexes although they are stored as one protein
BIOCARTA_FIXES = {
    'IKKs': 'CHUK,IKBKB,IKBKG',
    'NFkB': 'NFKB1,RELA',
    'IL-12': 'IL12A,IL12B',
    'AP-1': 'FOS,JUN',
    'CD18-CD11a': 'ITGAL,ITGB2',
    'PI3K': '(PIK3CA|PIK3CG),PIK3R1',
    'PKA': '(PRKACB|PRKACG),(PRKAR1A|PRKAR1B|PRKAR2A|PRKAR2B)',
    'SGC': '(GUCY1A1|GUCY1A2),(GUCY1B1|GUCY1B2)',
    'guanylate cyclase': '(((GUCY1A1|GUCY1A2),(GUCY1B1|GUCY1B2))|GUCY2C|2985|GUCY2D|GUCY2F)',
    'Laminin': '(LAMA1|LAMA2|LAMA3|LAMA4|LAMA5),(LAMB1|LAMB2|LAMB3),(LAMC1|LAMC2|LAMC3)',
    'dynactin': 'DCTN1,DCTN2,DCTN3,DCTN6',
    'PA-28 Activator': '((PSME1,PSME2)|PSME3)',
    '2-oxoisovalerate dehydrogenase': 'BCKDHA,BCKDHB,DBT',
    'propionyl-CoA carboxylase': 'PCCA,PCCB',
    'gamma-glutyamylcysteine synthase': 'GCLC,GCLM',
    'succinate dehydrogenase': 'SDHA,SDHB,SDHC,SDHD',
    'cytochrome oxidase': 'MT-CO1,MT-CO2,MT-CO3',
}


def read_structure(link):
    """The gene column as a structure, see annotation.join_genes()."""
    at = 0

    def item():
        nonlocal at
        if link[at] == '(':
            at += 1
            v = expr()
            at += 1
            return v
        j = at
        while j < len(link) and link[j] not in ',|()':
            j += 1
        t = link[at:j]
        at = j
        return ('id', t)

    def expr():
        nonlocal at
        v, sep = [item()], ','
        while at < len(link) and link[at] in ',|':
            sep = link[at]
            at += 1
            v.append(item())
        return annotation.join_genes('or' if sep == '|' else 'and', v)

    return expr() if link else None


def fix_biocarta(name, link, back):
    """Corrected gene column of a BioCarta molecule; back: Entrez ID -> symbol."""
    ids = re.findall(r'LL:(\d+)', link)
    sym = {back.get(i, i): f'LL:{i}' for i in ids}
    if len(sym) < 2:
        return link
    if '|' in link:
        new = BIOCARTA_FIXES.get(name)
        if new and set(re.findall(r'[^,|()]+', new)) == set(sym):
            return re.sub(r'[^,|()]+', lambda m: sym[m[0]], new)
        return link
    parts, used = [], set()
    for f in BIOCARTA_FAMILIES:
        q = [x for x in f.split() if x in sym and x not in used]
        if len(q) > 1:
            used |= set(q)
            parts.append(annotation.join_genes('or', [('id', sym[x]) for x in q]))
    if not parts:
        return link
    return annotation.link_text(
        annotation.join_genes('and', [('id', v) for x, v in sym.items() if x not in used] + parts)
    )


def _is_complex(link):
    q = read_structure(link)
    return bool(q) and q[0] == 'and'


def convert(rows, species, folder=None):
    """Human pathway rows (12 columns) for mouse or rat. A gene with several orthologs
    becomes a family; a gene without one is kept as HUMAN:<Entrez ID> and is skipped in
    the scores. The pathway names get '-INFERRED' after their source."""
    folder = Path(folder) if folder else data.data_dir()
    O = {}
    for h, _, x, _ in pathdb.table(f'orthologs_{species}', folder)[1]:
        O.setdefault(h, []).append(x)
    memo = {'': ''}

    def ortholog(q):
        if q is None:
            return None
        if q[0] != 'id':
            return annotation.join_genes(q[0], [ortholog(x) for x in q[1]])
        kind, _, i = q[1].partition(':')
        if kind != 'LL':  # e.g. a protein of a virus
            return q
        return annotation.join_genes('or', [('id', 'LL:' + x) for x in O.get(i, ())]) or (
            'id',
            'HUMAN:' + i,
        )

    out = []
    for r in rows:
        if r[5] not in memo:
            memo[r[5]] = annotation.link_text(ortholog(read_structure(r[5])))
        name = re.sub(r'\(([^()]*)\)$', r'(\1-INFERRED)', r[0])
        out.append([name, *r[1:5], memo[r[5]], *r[6:]])
    return out


def build_table(
    path, files, parts=(), folder=None, max_sub=annotation.MAX_SUB, first=9, species='human'
):
    """Write one 12-column table from pathway files and from parts of the original file
    (e.g. 'BIOCARTA', 'KEGG'). In these parts typing errors are repaired, and several
    genes of one protein, or a list of isoenzymes, become alternatives."""
    folder = Path(folder) if folder else data.data_dir()
    T, ids = [], []
    if files:
        db = data.PathwayDB(folder, files=files, keep=False, max_sub=max_sub, species=species)
        T.append([
            [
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
            ]
            for r in db.rows
        ])
    if parts:
        old, t = data.PathwayDB(folder, True, source='original'), []
        back = data.gene_ids(folder)[2]
        for r in old.rows:
            if r.pw_name.endswith(tuple(f'({p})' for p in parts)):
                g = r.link.split(',')
                family = len(g) > 1 and (r.type == 'protein' or len(r.name.split(',')) == len(g))
                link = '(' + '|'.join(g) + ')' if family else r.link
                if r.pw_name.endswith('(BIOCARTA)'):
                    link = fix_biocarta(r.name, link, back)
                # e.g. NF-kB, stored as a protein with two genes
                kind = 'complex' if r.type == 'protein' and _is_complex(link) else r.type
                t.append([
                    r.pw_name,
                    str(r.pw),
                    kind,
                    r.name,
                    str(r.mol),
                    link,
                    r.state,
                    r.ptm,
                    r.loc,
                    r.role,
                    r.intxn,
                    r.itype,
                ])
        T.append(t)
    with open(path, 'w', encoding='utf-8') as f:
        f.write('\t'.join(data.DB_HEAD) + '\n')
        for r in annotation.merge(T, first=first):
            f.write('\t'.join(r) + '\n')
    return db if files else None


def convert_table(source, path, species, folder=None):
    """A human 12-column table -> the table of mouse or rat."""
    L = [l.split('\t') for l in data._lines(source)]
    rows = convert([l for l in L if l[1].isdigit()], species, folder)
    with open(path, 'w', encoding='utf-8') as f:
        f.write('\n'.join('\t'.join(r) for r in [data.DB_HEAD, *rows]) + '\n')


def write_biopax(path, table, source):
    """A 12-column table as BioPAX Level 3 (.owl or .owl.gz). Every interaction becomes a
    BiochemicalReaction with left, right, one Catalysis for all agents that act together
    and one Control (INHIBITION) per inhibitor."""
    q = lambda t: escape(str(t), {'"': '&quot;'})
    out, ent, refs, pw, k = [], {}, {}, {}, 0
    res = lambda p, i: f'  <bp:{p} rdf:resource="#{i}"/>\n'
    txt = lambda p, t: (
        f'  <bp:{p} rdf:datatype="http://www.w3.org/2001/XMLSchema#string">{q(t)}</bp:{p}>\n'
    )
    el = lambda c, i, body: out.append(f'<bp:{c} rdf:ID="{i}">\n{body}</bp:{c}>\n')

    def gene(g):
        if g not in refs:
            n = len(refs) + 1
            refs[g] = r = f'ref{n}'
            kind, i = g.split(':')
            if kind == 'LL':
                el('UnificationXref', f'xref{n}', txt('db', 'NCBI Gene') + txt('id', i))
            el('ProteinReference', r, res('xref', f'xref{n}') if kind == 'LL' else txt('name', g))
        return refs[g]

    def part(g, name=None):
        """The protein of one gene, as part of a complex or family."""
        if ('part', g) not in ent:
            ent['part', g] = i = f'part{len(ent) + 1}'
            el('Protein', i, txt('displayName', name or g) + res('entityReference', gene(g)))
        return ent['part', g]

    def inner(q):
        """Parts of a complex (component) or members of a family (memberPhysicalEntity)."""
        p = 'memberPhysicalEntity' if q[0] == 'or' else 'component'
        return ''.join(res(p, group(x)) for x in q[1]) if q[0] != 'id' else res(p, part(q[1]))

    def group(q):
        if q[0] == 'id':
            return part(q[1])
        if q not in ent:
            ent[q] = i = f'group{len(ent) + 1}'
            t = annotation.link_text(q)
            el('Protein' if q[0] == 'or' else 'Complex', i, txt('displayName', t) + inner(q))
        return ent[q]

    def molecule(r):
        key = tuple(r[2:9])
        if key not in ent:
            ent[key] = i = f'mol{len(ent) + 1}'
            g = re.findall(r'(?:LL|NOID|HUMAN):\w+', r[5])
            c = {
                'compound': 'SmallMolecule',
                'dna': 'Dna',
                'rna': 'Rna',
                'complex': 'Complex',
                'protein': 'Protein',
            }.get(r[2], 'PhysicalEntity')
            body = txt('displayName', r[3])
            if len(g) == 1 and c == 'Protein':
                body += res('entityReference', gene(g[0]))
            elif g:
                body += inner(read_structure(r[5]))
            for t, p, w in (
                (r[8], 'cellularLocation', 'CellularLocationVocabulary'),
                (r[7], 'feature', ''),
            ):
                if t and w:
                    if (w, t) not in ent:
                        ent[w, t] = v = f'voc{len(ent) + 1}'
                        el(w, v, txt('term', t))
                    body += res(p, ent[w, t])
            el(c, i, body)
        return ent[key]

    I = {}
    for r in table:
        I.setdefault((r[0], r[10]), []).append(r)
    el('Provenance', 'source', txt('displayName', source))
    for (name, _), rows in I.items():
        k += 1
        x = f'reaction{k}'
        side = {
            s: list(dict.fromkeys(molecule(r) for r in rows if r[9] == s)) for s in annotation.ROLES
        }
        el(
            'BiochemicalReaction',
            x,
            txt('displayName', rows[0][11])
            + ''.join(res('left', m) for m in side['input'])
            + ''.join(res('right', m) for m in side['output']),
        )
        pw.setdefault(name, []).append(x)
        if side['agent']:
            el(
                'Catalysis',
                f'{x}_catalysis',
                txt('controlType', 'ACTIVATION')
                + res('controlled', x)
                + ''.join(res('controller', m) for m in side['agent']),
            )
        for n, m in enumerate(side['inhibitor']):
            el(
                'Control',
                f'{x}_inhibition{n + 1}',
                txt('controlType', 'INHIBITION') + res('controlled', x) + res('controller', m),
            )
    for n, (name, x) in enumerate(pw.items()):
        el(
            'Pathway',
            f'pathway{n + 1}',
            txt('displayName', re.sub(r'\([^()]*\)$', '', name))
            + res('dataSource', 'source')
            + ''.join(res('pathwayComponent', i) for i in x),
        )
    with (
        gzip.open(path, 'wt', encoding='utf-8')
        if str(path).endswith('.gz')
        else open(path, 'w', encoding='utf-8')
    ) as f:
        f.write(
            '<?xml version="1.0" encoding="UTF-8"?>\n<rdf:RDF'
            ' xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#"'
            ' xmlns:owl="http://www.w3.org/2002/07/owl#"'
            ' xmlns:bp="http://www.biopax.org/release/biopax-level3.owl#"'
            ' xml:base="http://pathologist/pathways">\n<owl:Ontology rdf:about=""><owl:imports'
            ' rdf:resource="http://www.biopax.org/release/biopax-level3.owl#"/></owl:Ontology>\n'
            + ''.join(out)
            + '</rdf:RDF>\n'
        )
