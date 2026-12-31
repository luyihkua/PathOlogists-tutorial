"""The calculation of activity and consistency, step by step and side by side.

explain()    every interaction of one pathway in one sample: which genes were used with
             which up/down probability, the activity, and next to it the consistency
examples()   the cases of the table scoring_examples (single protein, complex, family,
             activation, inhibition, missing genes ...) with results worked out by hand,
             compared with the results of the program

The steps are calculated here once more from the single genes, apart from
metrics.score_rows(), so that both can be compared.
"""

import re

import numpy as np

from . import data, metrics, pathdb

HEAD = [
    'Interaction_ID',
    'Activity_calculation',
    'Activity',
    'Consistency_calculation',
    'Consistency',
    'Input',
    'Agent',
    'Inhibitor',
    'Output',
]
EXAMPLE_HEAD = [
    'Case',
    'Activity_calculation',
    'Activity_by_hand',
    'Activity_program',
    'Consistency_calculation',
    'Consistency_by_hand',
    'Consistency_program',
    'Result',
    'Input',
    'Agent',
    'Inhibitor',
    'Output',
    'Probability',
]


def _n(v):
    """Number in a formula: at most 4 significant digits."""
    return 'NA' if v != v else '%.4g' % v


class _Steps:
    """One interaction in sample j."""

    def __init__(self, rows, model, j, names):
        self.model, self.j, self.names = model, j, names
        self.text = {k: [] for k in ('input', 'agent', 'inhibitor', 'output')}
        need, stop, outs, seen = [], [], [], set()
        missing = genes = False
        for r in rows:
            role = 'agent' if r.role == 'regulator' else r.role
            if role not in self.text:
                continue
            q = self.used(r)
            self.text[role].append(self.describe(r, q, role))
            if role == 'output':
                if q is None or q:
                    outs.append(1.0 if q is None else self.product(q))
                continue
            if q is None or (role == 'inhibitor', r.mol) in seen:
                continue
            seen.add((role == 'inhibitor', r.mol))
            genes = genes or bool(q)
            missing = missing or not q
            if role == 'inhibitor':
                stop += [q] if q else []
            else:
                need += [i for i in q if i not in need]
        self.activity = self.consistency = float('nan')
        self.act_text = self.con_text = 'NA'
        if missing and not genes:
            return
        p = [self.p(i) for i in need]
        self.act_text = (
            ' x '.join(
                [_n(v) for v in p]
                + ['(1 - ' + ' x '.join(_n(self.p(i)) for i in q) + ')' for q in stop]
            )
            or '1'
        )
        a = 1.0
        for v in p:
            a *= v
        for q in stop:
            a *= 1 - self.product(q)
        self.activity = a
        if outs:
            c = [a * v + (1 - a) * (1 - v) for v in outs]
            t = [f'{_n(a)} x {_n(v)} + {_n(1 - a)} x {_n(1 - v)}' for v in outs]
            self.consistency = sum(c) / len(c)
            self.con_text = t[0] if len(t) == 1 else 'mean of: ' + '; '.join(t)

    def p(self, row):
        return float(self.model.udp[row, self.j])

    def product(self, q):
        v = 1.0
        for i in q:
            v *= self.p(i)
        return v

    def used(self, r):
        """Rows of the data that count in this sample; None: small molecule or DNA."""
        if r.type in metrics.UNGENED:
            return None
        return [i for i, k in self.model.molecule(r.link).use.items() if k[self.j]]

    def describe(self, r, q, role):
        if q is None:
            return f'{r.name} ' + ('not used' if role == 'inhibitor' else '1')
        if not q:
            return f'{r.name} skipped (no data)'
        t = ' x '.join(f'{self.names[i]} {_n(self.p(i))}' for i in q)
        return t + (' (genes without data skipped)' if self.model.molecule(r.link).skipped else '')


def explain(db, model, pathway, j, names):
    """Rows for HEAD, the last one with the pathway scores, and the largest difference
    between these steps and the program. pathway: position in db.names; j: sample of the
    model; names: gene names of the rows of the data."""
    rows = db.by_pw.get(db.nums[pathway], [])
    s = metrics.score_rows(rows, model)
    out, worst, A, C = [], 0.0, [], []
    for k, iid in enumerate(s['intxn']):
        t = _Steps([rows[i] for i in s['groups'][k]], model, j, names)
        a, c = float(s['activity'][k, j]), float(s['consistency'][k, j])
        for x, y in ((a, t.activity), (c, t.consistency)):
            if (x != x) != (y != y):
                worst = float('inf')
            elif x == x:
                worst = max(worst, abs(x - y))
        A += [a] if a == a else []
        C += [c] if c == c else []
        out.append([
            iid,
            t.act_text,
            a,
            t.con_text,
            c,
            *('; '.join(t.text[r]) for r in ('input', 'agent', 'inhibitor', 'output')),
        ])
    mean = lambda v: float(np.mean(v)) if v else float('nan')
    out.append([
        'PATHWAY',
        f'mean of {len(A)} interactions',
        mean(A),
        f'mean of {len(C)} interactions',
        mean(C),
        *[''] * 4,
    ])
    return out, worst


def _case(c):
    """Database rows and model of one line of the table scoring_examples."""
    genes = list(dict.fromkeys(re.findall(r'[A-Z]+\d?', ' '.join(c[2:6]).replace('ATP', ''))))
    genes = [g for g in genes if g]
    rows = []
    for role, cell in zip(('input', 'agent', 'inhibitor', 'output'), c[2:6]):
        for m in cell.split(' + ') if cell else ():
            kind = 'compound' if m.startswith('compound:') else 'protein'
            name = m.split(':')[-1]
            link = (
                ''
                if kind == 'compound'
                else re.sub(r'[A-Z]+\d?', lambda g: f'LL:{genes.index(g[0]) + 1}', m)
            )
            mol = len({r.link for r in rows} | {link}) if link else 99
            mol = next((r.mol for r in rows if link and r.link == link), mol)
            rows.append(
                data.Row(['Example', '1', kind, name, str(mol), link, '', '', '', role, '1', ''])
            )
    get = lambda t: dict((x.split('=')[0], float(x.split('=')[1])) for x in t.split('; ') if x)
    p, x = get(c[6]), get(c[7])
    have = [g for g in genes if g in p]
    U = np.array([[p[g]] for g in have]).reshape(len(have), 1)
    X = np.array([[x[g]] for g in have]).reshape(len(have), 1) if x else None
    db = None
    links = [(g, str(genes.index(g) + 1)) for g in have]
    return rows, metrics.MoleculeModel(db, U, have, links, X), have


def examples(folder=None):
    """Rows for EXAMPLE_HEAD and the number of cases in which the program, the steps and
    the result by hand are not equal."""
    out, bad = [], 0
    for c in pathdb.table('scoring_examples', folder)[1]:
        rows, m, names = _case(c)
        s = metrics.score_rows(rows, m)
        t = _Steps(rows, m, 0, names)
        v = [float(s['activity'][0, 0]), float(s['consistency'][0, 0])]
        hand = [float('nan') if q == 'NA' else float(q) for q in c[8:10]]
        same = all(
            (x != x and y != y and z != z) or max(abs(x - y), abs(x - z)) < 1e-12
            for x, y, z in zip(hand, v, (t.activity, t.consistency))
        )
        bad += not same
        out.append([
            c[1],
            c[10],
            hand[0],
            v[0],
            c[11],
            hand[1],
            v[1],
            'equal' if same else 'DIFFERENT',
            *c[2:7],
        ])
    return out, bad


def write(path, head, rows):
    cell = lambda v: v if isinstance(v, str) else 'NA' if v != v else '%.6g' % v
    with open(path, 'w', encoding='utf-8') as f:
        f.write('\t'.join(head) + '\n')
        for r in rows:
            f.write('\t'.join(map(cell, r)) + '\n')
