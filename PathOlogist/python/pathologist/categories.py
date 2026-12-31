"""Category of every pathway, for the result tables.

The table categories is in data/pathway_database.txt, see pathdb.py.

Source      Category
Reactome    top level of the Reactome hierarchy; several are separated by '; '
KEGG        section of the KEGG map
NCI/Nature, BioCarta
            these databases have no categories; the names of the Reactome top levels were
            assigned from the name and the genes of each pathway
own files   section of the KEGG map (KGML), or the pathway at the top of the file (BioPAX)

The table can be edited; a pathway that is not in it is 'not classified'. The pathways of
mouse and rat have the category of the human pathway.
"""

import re

from . import pathdb

NAME = 'categories'
HEAD = ['Source', 'Pathway', 'Category', 'Basis']
NONE = 'not classified'
BASIS = {
    'Reactome': 'top level of the Reactome hierarchy',
    'KEGG': 'section of the KEGG map',
}
_cache = {}


def split(name):
    """('name', 'source'), small letters, from 'Name [2](SOURCE-INFERRED)'."""
    m = re.match(r'(.*?)(?: \[\d+\])?\(([^()]*)\)$', name.strip().lower())
    return (m[1].strip(), re.sub('-inferred$', '', m[2])) if m else (name.strip().lower(), '')


def rows(folder=None):
    return pathdb.table(NAME, folder)[1]


def _table(folder):
    key = pathdb.stamp(folder)
    if key not in _cache:
        exact, any_source = {}, {}
        for s, n, c, *_ in rows(folder):
            n = split(n + '(x)')[0]
            exact.setdefault((n, s.lower()), c)
            any_source.setdefault(n, c)
        _cache.clear()
        _cache[key] = exact, any_source
    return _cache[key]


def of(name, folder=None, own=None):
    """Category of a pathway. own: {name in small letters: category} of files of the user."""
    n, s = split(name)
    exact, any_source = _table(folder)
    c = exact.get((n, s)) or any_source.get(n) or (own or {}).get(n)
    return c or NONE


def of_files(infos):
    """{name: category} from what annotation.read_pathways found in the files."""
    out = {}
    for info in infos:
        for name, tops in info.get('tops', {}).items():
            n = split(name)[0]
            t = [x for x in tops if x.lower() != n]
            if t:
                out.setdefault(n, '; '.join(t))
    return out


def renew(source, names, category, folder):
    """The table after an update of one database. names: its pathways, as in the
    database; category: function name -> category. If a file does not say what is above a
    pathway, the former category stays."""
    old = rows(folder)
    was = {split(r[1] + '(x)')[0]: r[2] for r in old if r[0] == source}
    new = []
    for n in names:
        k, c = split(n)[0], category(n) or ''
        c = was.get(k) or c if c.lower() in ('', k) else c
        new.append([source, re.sub(r'\([^()]*\)$', '', n), c or NONE, BASIS[source]])
    at = next((i for i, r in enumerate(old) if r[0] == source), len(old))
    old = [r for r in old[:at]] + new + [r for r in old[at:] if r[0] != source]
    return [HEAD, *old]
