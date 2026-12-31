"""Pathways of diseases and drugs are not used.

Two tables in data/pathway_database.txt (see pathdb.py):

excluded         the pathways by name, with the reason: the section of the database, or name
                 and content of the pathway
excluded_terms   words at the beginning of which a name is recognized, for pathways that come
                 with updates or files of your own

Both can be extended with a text editor. The Python and the MATLAB program read them whenever
pathways are loaded; upper and lower case make no difference.
"""

import re

from . import pathdb

LIST, TERMS = 'excluded', 'excluded_terms'
_cache = {}


def table(folder=None, name=LIST):
    """Names of the columns and rows of one of the two tables."""
    return pathdb.table(name, folder)


def plain(name):
    """Name for the comparison: lower case, without the mark of mouse and rat."""
    return re.sub(r'-inferred\)$', ')', name.strip().lower())


def _rule(folder):
    key = pathdb.stamp(folder)
    if key not in _cache:
        words = [r[0].strip().lower() for r in table(folder, TERMS)[1]]
        _cache.clear()
        _cache[key] = (
            {plain(r[1]) for r in table(folder)[1]},
            re.compile(r'(?<![a-z])(?:' + '|'.join(map(re.escape, words)) + ')'),
        )
    return _cache[key]


def is_excluded(name, folder=None):
    """Does this pathway belong to diseases or drugs?"""
    names, words = _rule(folder)
    n = plain(name)
    return n in names or bool(words.search(n))


def kegg_section(number):
    """Section of a KEGG map from its number: diseases, drugs, or ''."""
    if number.startswith('07'):
        return 'Drug Development'
    if number.startswith(('05', '0493', '0494', '0495', '0150', '0152')):
        return 'Human Diseases'
    return ''
