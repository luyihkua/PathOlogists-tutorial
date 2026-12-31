"""Molecule probabilities, interaction scores, pathway activity/consistency (calcpw_gui.m).

For an interaction (paper, Fig. 1), with p = up/down probability of a gene in a sample:

    activity    = prod p(input) * prod p(agent) * prod (1 - p(inhibitor))
    consistency = activity * p(output) + (1 - activity) * (1 - p(output)), mean over outputs

    single protein              p of its gene
    complex (a,b)               all parts are needed: p(a) * p(b)
    family (a|b)                p of the member with the highest expression in that sample
    agent (enzyme, activator)   needed, like an input
    inhibitor                   must be absent: 1 - p; an inhibiting complex: 1 - p(a) * p(b)
    small molecule, DNA         present (1) as input, agent or output; not used as inhibitor

A gene that is not in the data is skipped: it is never counted as 0. The complex, family
or interaction is calculated from the genes that were measured. An interaction gets no
score if no gene of its inputs, agents and inhibitors was measured although it has some,
and no consistency if none of its outputs was measured. A measured count of 0 is no
missing value; its p is 0. A gene that occurs in several inputs and agents of one
interaction (e.g. an enzyme that is also listed as input) is counted once.
A pathway score is the mean over its scored interactions.
"""

import re

import numpy as np

UNGENED = ('compound', 'dna')
# marks in the gene column: family; human gene without ortholog; no Entrez Gene ID
UNKNOWN = ('|', 'HUMAN:', 'NOID:')


def parse_link(link):
    """get_parsedlink: Entrez Gene IDs of a molecule."""
    # notation with families or molecules without an ID, see annotation.link_text
    if any(x in link for x in UNKNOWN):
        return re.findall(r'LL:([A-Za-z0-9]+)', link)
    starts = [m.end() for m in re.finditer('LL:', link)]
    commas = [i for i, c in enumerate(link) if c == ',']
    return [link[s : commas[i]] if i < len(commas) else link[s:] for i, s in enumerate(starts)]


class Molecule:
    """The genes of a molecule that count in each sample. use: {row of the data: mask of
    the samples in which this row is used}; level: expression per sample (of a complex:
    its least expressed part); skipped: a gene of the molecule is not in the data."""

    __slots__ = ('use', 'level', 'skipped')

    def __init__(self, use, level, skipped):
        self.use, self.level, self.skipped = use, level, skipped


def all_of(parts):
    """A complex: every measured part is needed."""
    got = [q for q in parts if q.use]
    use = {}
    for q in got:
        for r, k in q.use.items():
            use[r] = use[r] | k if r in use else k
    return Molecule(
        use,
        np.min([q.level for q in got], 0) if got else None,
        any(q.skipped for q in parts),
    )


def one_of(parts):
    """A family: in each sample the measured member with the highest expression."""
    got = [q for q in parts if q.use]
    skipped = any(q.skipped for q in parts)
    if len(got) < 2:
        return Molecule(got[0].use, got[0].level, skipped) if got else Molecule({}, None, skipped)
    level = np.array([q.level for q in got])
    best = level.argmax(0)
    use = {}
    for i, q in enumerate(got):
        for r, k in q.use.items():
            k = k & (best == i)
            if k.any():
                use[r] = use[r] | k if r in use else k
    return Molecule(use, level.max(0), skipped)


class MoleculeModel:
    """Looks up the probability that each molecule is present ('up') per sample.
    expression: genes x samples like udp, decides which member of a family counts; without
    it (up/down values loaded from a file) the member with the highest probability counts."""

    def __init__(self, db, udp, probes, links, expression=None):
        self.db = db
        self.udp = np.asarray(udp, float)
        self.level = self.udp if expression is None else np.asarray(expression, float)
        self.n = self.udp.shape[1]
        self.all = np.ones(self.n, bool)
        rows = {}
        for i, p in enumerate(probes):
            rows.setdefault(p, []).append(i)
        self.gene_rows = {}
        for probe, gene in links:
            if probe in rows:
                self.gene_rows.setdefault(gene, []).extend(rows[probe])
        self._cache = {}

    @property
    def matched_rows(self):
        return len({r for v in self.gene_rows.values() for r in v})

    def gene(self, g):
        """One gene; several rows of the same gene are treated like a family."""
        r = self.gene_rows.get(g)
        return (
            one_of([Molecule({i: self.all}, self.level[i], False) for i in r])
            if r
            else Molecule({}, None, True)
        )

    def molecule(self, link):
        m = self._cache.get(link)
        if m is None:
            m = self._cache[link] = (
                self._structure(link)
                if '|' in link
                else all_of([self.gene(g) for g in dict.fromkeys(parse_link(link))])
            )
            if any(x in link for x in UNKNOWN[1:]):
                m.skipped = True
        return m

    def _structure(self, link):
        """Reads the notation with families: a comma joins parts that are all needed,
        (a|b) are alternatives."""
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
            return self.gene(t[3:] if t[:3] == 'LL:' else None)

        def expr():
            nonlocal at
            v, sep = [item()], ''
            while at < len(link) and link[at] in ',|':
                sep = link[at]
                at += 1
                v.append(item())
            return v[0] if len(v) == 1 else one_of(v) if sep == '|' else all_of(v)

        return expr()

    def product(self, use):
        """Product of the up/down probabilities of the rows, each in its samples."""
        p = np.ones(self.n)
        for r, k in use.items():
            p = p * (self.udp[r] if k.all() else np.where(k, self.udp[r], 1))
        return p

    def prob(self, mtype, link):
        """Probability per sample; NaN if no gene of the molecule was measured."""
        if mtype in UNGENED:
            return np.ones(self.n)
        m = self.molecule(link)
        return self.product(m.use) if m.use else np.full(self.n, np.nan)


def score_rows(rows, model):
    """pw_calc for a list of database rows.

    Returns dict with: intxn (sorted ids), groups (row positions per interaction),
    activity, consistency (interactions x samples), scorable and has_output masks,
    skipped (a gene or molecule of the interaction is not in the data), row_prob
    (rows x samples) and edge_consistency {(interaction, row): values}.
    """
    first = {}
    for r in rows:
        first.setdefault(r.mol, r)
    known = {k: model.prob(r.type, r.link) for k, r in first.items()}
    P = np.array([known[r.mol] for r in rows]).reshape(len(rows), model.n)
    # molecules without any measured gene, and those with at least one gene that is missing
    none = {k: r.type not in UNGENED and not model.molecule(r.link).use for k, r in first.items()}
    part = {
        k: none[k] or r.type not in UNGENED and model.molecule(r.link).skipped
        for k, r in first.items()
    }
    groups = {}
    for i, r in enumerate(rows):
        groups.setdefault(r.intxn, []).append(i)
    ids = sorted(groups)
    m = len(ids)
    act = np.full((m, model.n), np.nan)
    con = act.copy()
    ok, has_out, skipped = (np.zeros(m, bool) for _ in range(3))
    edges = {}
    for k, iid in enumerate(ids):
        need, stop, outs = [], [], []
        for i in groups[iid]:
            r = rows[i]
            if r.role in ('agent', 'input', 'regulator'):
                need += [r.mol] * (r.mol not in need)
            elif r.role == 'inhibitor' and r.type not in UNGENED:
                stop += [r.mol] * (r.mol not in stop)
            elif r.role == 'output':
                outs.append(i)
        genes = [q for q in need + stop if first[q].type not in UNGENED]
        skipped[k] = any(part[rows[i].mol] for i in groups[iid])
        if genes and all(none[q] for q in genes):
            continue
        ok[k] = True
        q = [q for q in need if q in genes and not none[q]]
        use = [r for m in q for r in model.molecule(first[m].link).use]
        if len(set(use)) == len(use):
            a = np.prod([np.ones(model.n), *(known[m] for m in q)], 0)
        else:  # a gene occurs in several molecules: once
            a = model.product(all_of([model.molecule(first[m].link) for m in q]).use)
        for q in stop:
            if not none[q]:
                a = a * (1 - known[q])
        act[k] = a
        outs = [i for i in outs if not none[rows[i].mol]]
        if outs:
            has_out[k] = True
            c = np.array([a * P[i] + (1 - a) * (1 - P[i]) for i in outs])
            for i, v in zip(outs, c):
                edges[k, i] = v
            con[k] = c.mean(0)
    return dict(
        intxn=ids,
        groups=[groups[i] for i in ids],
        activity=act,
        consistency=con,
        scorable=ok,
        has_output=has_out,
        skipped=skipped,
        row_prob=P,
        edge_consistency=edges,
    )


def _mean(X, mask):
    return X[mask].mean(0) if mask.any() else np.full(X.shape[1], np.nan)


def calculate(db, model, pathways=None, progress=None):
    """Scores for the chosen pathways (positions in db.names; default all).

    Returns dict(names, activity, consistency, interactions, coverage); interactions
    is a list of (labels[6], activity, consistency) in the order of the script; coverage:
    interactions, with an activity, with a consistency, scored with a gene skipped.
    """
    pathways = range(len(db.names)) if pathways is None else list(pathways)
    A, C, inter, cover = [], [], [], []
    for n, i in enumerate(pathways):
        rows = db.by_pw.get(db.nums[i], [])
        s = score_rows(rows, model)
        A.append(_mean(s['activity'], s['scorable']))
        C.append(_mean(s['consistency'], s['scorable'] & s['has_output']))
        cover.append((
            len(s['intxn']),
            int(s['scorable'].sum()),
            int((s['scorable'] & s['has_output']).sum()),
            int((s['scorable'] & s['skipped']).sum()),
        ))
        for k, iid in enumerate(s['intxn']):
            g = s['groups'][k]
            lab = [rows[g[0]].pw_name, iid] + [
                ','.join(rows[j].link for j in g if rows[j].role == role and rows[j].link)
                for role in ('input', 'agent', 'inhibitor', 'output')
            ]
            inter.append((lab, s['activity'][k], s['consistency'][k]))
        if (
            progress
            and (n % 10 == 9 or n + 1 == len(pathways))
            and progress((n + 1) / len(pathways)) is False
        ):
            return None
    return dict(
        names=[db.names[i] for i in pathways],
        activity=np.array(A),
        consistency=np.array(C),
        interactions=inter,
        coverage=np.array(cover),
    )


def write_interactions(path, inter, which, samples):
    with open(path, 'w', encoding='utf-8') as f:
        f.write(
            '\t'.join(
                ['Pathway', 'Interaction_ID', 'Input', 'Agent', 'Inhibitor', 'Output', *samples]
            )
            + '\n'
        )
        for lab, a, c in inter:
            f.write(
                '\t'.join(lab)
                + '\t'
                + '\t'.join('%.6g' % x for x in (a if which == 'activity' else c))
                + '\n'
            )
