"""Versions of the pathway databases and gene tables, and the update of the databases.

The tables are in data/pathway_database.txt, see pathdb.py. The table versions lists every database with the version in use and the newest
version. check() asks Reactome and Ensembl for their present release. update() puts files
into the built-in tables, and finds out what they are:

* Reactome (biopax.zip or Homo_sapiens.owl, or downloaded from the web): the file of a newer
  release replaces the Reactome pathways; NCI/Nature, BioCarta and KEGG stay;
* KEGG (KGML files hsa*.xml, one per pathway map): every map replaces the map with the same
  number, or is added; the other maps stay.

Pathways of diseases and drugs are left out (exclude.py), and the pathways of mouse and rat
are made again. The table file_formats lists the files that are accepted. The former
database file is kept in data/previous. Both programs, Python and MATLAB, read the same file.

python -m pathologist update --check            compare the versions
python -m pathologist update                    download the newest release and use it
python -m pathologist update --file biopax.zip  use a file that is already there
python -m pathologist update --file hsa04010.xml hsa04110.xml
"""

import re
import tempfile
import time
import urllib.request
from pathlib import Path

from . import annotation, categories, data, exclude, pathdb, pathfiles

REACTOME_VERSION = 'https://reactome.org/ContentService/data/database/version'
REACTOME_FILE = 'https://reactome.org/download/current/biopax.zip'
ENSEMBL_VERSION = 'https://rest.ensembl.org/info/software?content-type=application/json'
CURRENT, NEWER = 'current', 'newer version available'
# files that are numbered together; KEGG has its own numbers
PARTS = ('reactome', 'nci', 'biocarta')
NEW_MAP = 'New map'  # section of a map that is not in the table
KEGG_YEAR = 2021  # of the built-in KEGG maps


def table(folder=None):
    """Names of the columns and rows of the table of the versions."""
    return pathdb.table('versions', folder)


def _get(url):
    with urllib.request.urlopen(url, timeout=30) as f:
        return f.read().decode('utf-8', 'replace')


def _status(row, newest):
    """Row of the table with the newest version found now."""
    number = lambda t: re.sub(r'\D+', '', t)
    if number(newest) != number(row[4]):
        row[4], row[5] = newest, ''
    row[6] = time.strftime('%Y-%m-%d')
    row[7] = CURRENT if int(number(row[2]) or 0) >= int(number(newest)) else NEWER


def check(folder=None, get=None):
    """Ask for the present releases, update the table, and return one line per database
    that was asked. A server that cannot be reached is reported and changes nothing."""
    head, rows = table(folder)
    at = {r[0]: r for r in rows}
    said = []
    for key, url, pattern, form in (
        ('reactome', REACTOME_VERSION, r'^\s*(\d+)\s*$', '{}'),
        ('genes', ENSEMBL_VERSION, r'"release"\s*:\s*"?(\d+)', 'Ensembl {}'),
    ):
        r = at[key]
        try:
            m = re.search(pattern, (get or _get)(url))
            if not m:
                raise ValueError('unexpected answer')
        except (OSError, ValueError) as e:
            said.append(f'{r[1]}: not checked ({url.split("/")[2]}: {e})')
            continue
        _status(r, form.format(m.group(1)))
        said.append(f'{r[1]}: in use {r[2]}, newest {r[4]}, {r[7]}')
    if rows != pathdb.table('versions', folder)[1]:
        pathdb.save(folder, {'versions': [head, *rows]})
    return said


def release_of(path):
    """Number of the Reactome release of a BioPAX file, from its address in the file."""
    with annotation._source(path) as f:
        m = re.search(r'reactome\.org/biopax/(\d+)/', f.read(4000).decode('utf-8', 'replace'))
    return m.group(1) if m else ''


def download(path, url=None, progress=None):
    """The file of the present release (a large file)."""
    with urllib.request.urlopen(url or REACTOME_FILE, timeout=60) as f, open(path, 'wb') as g:
        n, size = 0, int(f.headers.get('Content-Length') or 0)
        while True:
            b = f.read(1 << 20)
            if not b:
                break
            g.write(b)
            n += len(b)
            if progress and size and progress(0.4 * n / size) is False:
                return None
    if size and n != size:
        raise OSError('The download is not complete. Try again.')
    return path


def formats(folder=None):
    """Header and rows of the table with the files that are accepted."""
    return pathdb.table('file_formats', folder)


def kegg_map(path):
    """(organism, map number, year in which the file was made) of a KGML file, or None."""
    try:
        with annotation._source(path) as f:
            t = f.read(4000).decode('utf-8', 'replace')
    except (ValueError, OSError):
        return None
    m = re.search(r'<pathway\s[^>]*>', t)
    if not m:
        return None
    a = dict(re.findall(r'(\w+)="([^"]*)"', m[0]))
    n = re.sub(r'\D', '', a.get('number') or a.get('name', ''))
    y = re.search(r'Creation date:[^>]*?\b(20\d\d)\b', t)
    return (a.get('org', ''), n, y and int(y[1])) if n else None


def update(files=None, folder=None, progress=None):
    """Put files into the built-in tables: Reactome or KEGG, found from the files. Without
    files, the newest release of Reactome is downloaded."""
    if not files:
        return update_reactome(None, folder, progress)
    files = [files] if isinstance(files, (str, Path)) else list(files)
    kegg = [kegg_map(f) for f in files]
    if all(kegg):
        return update_kegg(files, folder)
    if not any(kegg):
        try:
            known = all(release_of(f) for f in files)
        except ValueError:
            known = False
        if known:
            return update_reactome(files, folder, progress)
    raise ValueError(
        'These files cannot update a built-in database. Accepted are: biopax.zip or'
        ' Homo_sapiens.owl of Reactome (BioPAX Level 3), or KGML files of KEGG for human'
        ' (hsa*.xml). Use "Load pathway files" for files of other sources.'
    )


def _section(number, known):
    """KEGG section of a map: from the table of the maps, or from its number."""
    return known.get(number) or exclude.kegg_section(number) or NEW_MAP


def update_kegg(files, folder=None):
    """KGML files (human) into the built-in KEGG pathways, see the head of this file."""
    folder = Path(folder) if folder else data.data_dir()
    maps = [kegg_map(f) for f in files]
    if any(m[0] != 'hsa' for m in maps):
        raise ValueError(
            'The built-in KEGG pathways are updated with the maps of human (hsa*.xml); those of'
            ' mouse and rat are made from them. Use "Load pathway files" for other organisms.'
        )
    aged = sorted(f'{m[1]} ({m[2]})' for m in maps if m[2] and m[2] < KEGG_YEAR)
    if aged:
        raise ValueError(
            f'These maps are older than the built-in ones of late {KEGG_YEAR}, so they were not used:'
            f' {", ".join(aged)}. Download them again.'
        )
    today = time.strftime('%Y-%m-%d')
    head, T = pathdb.table('kegg_maps', folder)
    known = {r[0]: r[3] for r in T}
    back = data.gene_ids(folder)[2]
    new, gone, left = {}, set(), []
    for f, (_, n, _) in zip(files, maps):
        if _section(n, known) in ('Human Diseases', 'Drug Development'):
            left.append(n)
            continue
        rows = annotation._kgml(f, back)
        if exclude.is_excluded(rows[0][0], folder):
            left.append(n)
            continue
        new[n] = rows
    if not new:
        raise ValueError(
            'These maps belong to diseases or drugs, which are not used.'
        )
    for n, rows in new.items():
        gone |= {r[1] for r in T if r[0] == n} | {rows[0][0][: -len('(KEGG)')]}
    old = list(pathdb.rows('kegg', folder=folder))
    kept = [r for r in old if r[0][: -len('(KEGG)')] not in gone]
    count = lambda x: len({r[0] for r in x})
    human = annotation.merge([kept, *new.values()], first=7)
    large = {'kegg': (human, *(pathfiles.convert(human, s, folder) for s in ('mouse', 'rat')))}
    small = {}
    for n, rows in new.items():
        t = rows[0][0][: -len('(KEGG)')]
        T = [r for r in T if r[0] != n] + [[n, t, t, _section(n, known), 'yes', today]]
    small['kegg_maps'] = [head, *sorted(T)]
    part = {r[1].lower(): r[3] for r in T if r[3] != NEW_MAP}
    small[categories.NAME] = categories.renew(
        'KEGG',
        dict.fromkeys(r[0] for r in human),
        lambda n: part.get(categories.split(n)[0]),
        folder,
    )
    vh, vr = table(folder)
    r = next(x for x in vr if x[0] == 'kegg')
    k = sum(x[5] != '' for x in T)
    r[2] = f'late 2021; {k} map{"s" * (k != 1)} renewed'
    r[6] = today
    pathdb.save(folder, {**small, 'versions': [vh, *vr]}, large, keep=True)
    m = count(old) - count(kept)
    return (
        f'KEGG: {len(new)} map{"s" * (len(new) != 1)} read, {m} of the former maps replaced; now'
        f' {count(human)} pathways (before: {count(old)}).'
        + (f' Left out, diseases or drugs: {", ".join(sorted(left))}.' if left else '')
        + ' The pathways of mouse and rat were made again. The former database file is in data/previous.'
    )


def update_reactome(files=None, folder=None, progress=None):
    """Put a release of Reactome into the built-in tables. files: biopax.zip or
    Homo_sapiens.owl (None: download it). The former file is kept in data/previous.
    Returns a text that says what was changed, or None if it was stopped."""
    folder = Path(folder) if folder else data.data_dir()
    step = lambda v: progress(v) if progress else None
    with tempfile.TemporaryDirectory() as tmp:
        if not files:
            files = download(Path(tmp) / 'biopax.zip', progress=progress)
            if files is None:
                return None
        files = [files] if isinstance(files, (str, Path)) else list(files)
        new = release_of(files[0])
        if not new:
            raise ValueError(
                'This is not a pathway file of Reactome. Use biopax.zip or Homo_sapiens.owl from'
                ' reactome.org/download-data (BioPAX Level 3).'
            )
        head, rows = table(folder)
        r = next(x for x in rows if x[0] == 'reactome')
        was = r[2]
        if int(new) < int(was):
            raise ValueError(f'This file is release {new}; release {was} is in use already.')
        _, sym, back = data.gene_ids(folder)
        T, ids, gone, top = [], [], 0, {}
        for f in files:
            t, _, info = annotation.read_pathways(f, back, sym)
            T.append(t)
            ids.append(info['ids'])
            gone += info['section']
            for n, t in info['tops'].items():
                top.setdefault(categories.split(n)[0], set()).update(t)
        if step(0.8) is False:
            return None
        old = {k: list(pathdb.rows(k, folder=folder)) for k in PARTS}
        n0 = len({x[0] for x in old['reactome']})
        n1 = len({k for q in ids for k in q.values()})
        if n1 < 0.7 * n0:
            raise ValueError(
                f'Only {n1} pathways were found in this file ({n0} are in use), so it was not'
                ' used. Is the file complete?'
            )
        human = annotation.merge([*T, old['nci'] + old['biocarta']], first=8, ids=ids)
    large = {}
    for k in PARTS:
        part = [x for x in human if data.source_of(x[0]) == k]
        large[k] = (part, *(pathfiles.convert(part, s, folder) for s in ('mouse', 'rat')))
    group = categories.renew(
        'Reactome',
        dict.fromkeys(x[0] for x in large['reactome'][0]),
        lambda n: '; '.join(sorted(top.get(categories.split(n)[0], ()))),
        folder,
    )
    step(0.95)
    if new != was:
        same = new == re.sub(r'\D+', '', r[4])
        r[2], r[3] = new, r[5] if same else ''
        if int(new) >= int(r[4] or 0):
            r[4], r[5], r[7] = new, r[3], CURRENT
        r[6] = time.strftime('%Y-%m-%d')
    pathdb.save(
        folder, {'versions': [head, *rows], categories.NAME: group}, large, keep=True
    )
    step(1)
    return (
        f'Reactome {was} replaced by {new}: {n1:,} pathways (before: {n0:,}). Left out, diseases'
        f' or drugs: {gone:,}. The pathways of mouse and rat were made again. The former database file is in data/previous.'
    )
