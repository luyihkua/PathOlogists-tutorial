"""Draw Single Pathway (drawpw_gui.m) and the stand-alone create_pw.m."""

import re
import webbrowser
from collections import defaultdict
from pathlib import Path

import numpy as np

from .data import write_matrix
from .metrics import parse_link, score_rows

GENE_URL = 'https://www.ncbi.nlm.nih.gov/gene/{}'  # CGAP was retired
SYMBOL_URL = 'https://www.ncbi.nlm.nih.gov/gene/?term={}%5Bsym%5D+AND+{}%5Borgn%5D'


def add_levels(db, pwnum, levels=1):
    """addpw_levels: 'Add Pathway Friends' adds every interaction, from any
    pathway, that involves a molecule of the current set."""
    rows = list(db.by_pw[pwnum])
    seen = set(r.intxn for r in rows)
    done = set()
    for _ in range(1, levels):
        new = sorted({r.mol for r in rows} - done)
        add = []
        for m in new:
            for i in sorted({r.intxn for r in db.by_mol[m]} - seen):
                seen.add(i)
                add.append(i)
        for i in add:
            rows.extend(db.by_intxn[i])
        done |= set(new)
    return rows


class Network:
    """Nodes, edges and drawing attributes for one pathway (pw_draw)."""

    def __init__(
        self, rows, title='', model=None, samples=(), highlight=None, values=None
    ):
        self.rows, self.title, self.model, self.samples = rows, title, model, list(samples)
        ids = sorted({r.intxn for r in rows})
        kind = {}
        for r in rows:
            kind.setdefault(r.intxn, r.itype)
        name = lambda r: r.name + {'active': '+', 'inactive': '-'}.get(r.state, '')
        self.mols = sorted({name(r) for r in rows})
        self.intxns = [f'{k + 1}:{kind[i]}' for k, i in enumerate(ids)]
        self.nodes = self.mols + self.intxns
        self.n_mol = len(self.mols)
        mi = {m: k for k, m in enumerate(self.mols)}
        ii = {i: self.n_mol + k for k, i in enumerate(ids)}
        self.mol_row = {}
        self.edges = {}
        self.in_text = [''] * len(ids)
        self.out_text = [''] * len(ids)
        for k, r in enumerate(rows):
            a, b = mi[name(r)], ii[r.intxn]
            self.mol_row.setdefault(a, r)
            j = b - self.n_mol
            txt = f'{self.nodes[a]}({r.role}), '
            if r.role == 'output':
                self.edges[b, a] = dict(role='output', row=k)
                self.out_text[j] += txt
            else:
                self.edges[a, b] = dict(role=r.role, row=k)
                self.in_text[j] += txt
        self.score = score_rows(rows, model) if model is not None else None
        self.highlight, self.values = set(highlight or ()), values or {}
        self.pos = None

    # -- attributes for sample s (None = structure only) ------------------
    def mol_prob(self, a, s):
        if self.values:
            v = self.values.get(self.mol_row[a].name)
            m = max(self.values.values(), default=1) or 1
            return np.nan if v is None else v / m
        if self.score is None or s is None:
            return np.nan
        for k, r in enumerate(self.rows):
            if r is self.mol_row[a]:
                return self.score['row_prob'][k, s]

    def attributes(self, s=None):
        """bg2text columns: shape, fill, line color, line width, size; and edge color, width."""
        N, E = [], {}
        sc = self.score if s is not None else None
        pr = {id(r): k for k, r in enumerate(self.rows)}
        for n, lab in enumerate(self.nodes):
            if n >= self.n_mol:
                a = sc['activity'][n - self.n_mol, s] if sc else np.nan
                d = 20 if np.isnan(a) else 10 + 20 * a
                N.append(('circle', (0.75, 0.85, 1), (0.4, 0.4, 0.4), 0.5, (d, d), a))
            else:
                p = sc['row_prob'][pr[id(self.mol_row[n])], s] if sc else self.mol_prob(n, None)
                line, lw = (0, 0, 0), 0.5
                if self.mol_row[n].name in self.highlight:
                    line, lw = (1, 0.92, 0), 2.5
                N.append((
                    'box',
                    (0.85, 0.85, 0.85) if np.isnan(p) else (1 - min(1, p), 1, 1),
                    line,
                    lw,
                    (7 * len(lab), 20),
                    p,
                ))
        col = {'agent': (0.5, 0.75, 0), 'regulator': (0.5, 0.75, 0), 'inhibitor': (0.95, 0.6, 0.4)}
        for (a, b), e in self.edges.items():
            if sc is None:
                E[a, b] = (col.get(e['role'], (0.6, 0.6, 0.6)), 0.8)
            elif e['role'] == 'output':
                v = sc['edge_consistency'].get((a - self.n_mol, e['row']))
                v = np.nan if v is None else v[s]
                E[a, b] = ((1, 0.85, 0) if np.isnan(v) else (0, 0.25, float(np.clip(v, 0, 1))), 2)
            else:
                E[a, b] = (col.get(e['role'], (0.5, 0.5, 0.5)), 0.8)
        return N, E

    # -- layered layout ----------------------------------------------------
    def layout(self):
        if self.pos is not None:
            return self.pos
        n = len(self.nodes)
        succ = [[] for _ in range(n)]
        pred = [[] for _ in range(n)]
        state = [0] * n
        out = defaultdict(list)
        for a, b in self.edges:
            out[a].append(b)
        dag = set()
        indeg = [0] * n
        for _, b in self.edges:
            indeg[b] += 1
        # depth-first search reverses back edges
        for root in sorted(range(n), key=lambda v: (indeg[v], v)):
            if state[root]:
                continue
            st = [(root, iter(out[root]))]
            state[root] = 1
            while st:
                v, it = st[-1]
                w = next(it, None)
                if w is None:
                    state[v] = 2
                    st.pop()
                elif state[w] == 1:
                    dag.add((w, v))
                else:
                    dag.add((v, w))
                    if not state[w]:
                        state[w] = 1
                        st.append((w, iter(out[w])))
        dag = {(a, b) for a, b in dag if a != b and (b, a) not in dag or a < b}
        for a, b in dag:
            succ[a].append(b)
            pred[b].append(a)
        layer = [0] * n
        deg = [len(p) for p in pred]
        q = [v for v in range(n) if deg[v] == 0]
        order = []
        while q:
            v = q.pop()
            order.append(v)
            for w in succ[v]:
                layer[w] = max(layer[w], layer[v] + 1)
                deg[w] -= 1
                if deg[w] == 0:
                    q.append(w)
        # pull sources down to their users
        for v in reversed(order):
            if succ[v] and not pred[v]:
                layer[v] = min(layer[w] for w in succ[v]) - 1
        L = defaultdict(list)
        for v in range(n):
            L[layer[v]].append(v)
        keys = sorted(L)
        width = lambda v: 7.5 * len(self.nodes[v]) + 26 if v < self.n_mol else 62
        x = np.zeros(n)

        total = {k: sum(width(v) for v in L[k]) for k in keys}
        goal = max(900, 1.6 * np.sqrt(sum(total.values()) * 60))
        rows = {k: int(min(5, np.ceil(total[k] / goal))) for k in keys}
        sub = np.zeros(n)  # wide layers use staggered rows

        def place(k):
            end = [0.0] * rows[k]
            last = -1e9
            for j, v in enumerate(L[k]):
                i = j % rows[k]
                w = width(v)
                x[v] = last = max(end[i] + w / 2, last + 30)
                end[i] = x[v] + w / 2
                sub[v] = i
            x[L[k]] -= max(end) / 2

        for k in keys:
            place(k)
        nb = [succ[v] + pred[v] for v in range(n)]
        for sweep in range(24):
            for k in (keys if sweep % 2 == 0 else keys[::-1]):
                ref = pred if sweep % 2 == 0 else succ
                want = {
                    v: np.mean([x[w] for w in ref[v] or nb[v]]) if nb[v] else x[v] for v in L[k]
                }
                L[k].sort(key=lambda v: want[v])
                place(k)
                shift = np.mean([want[v] - x[v] for v in L[k]])
                x[L[k]] += shift
        gap = max(80, min(420, 0.75 * np.ptp(x) / max(4, len(keys))))
        y, base = np.zeros(n), 0.0
        for k in keys:
            y[L[k]] = base - 36 * sub[L[k]]
            base -= gap + 36 * (rows[k] - 1)
        self.pos = np.column_stack([x - x.min(), y])
        return self.pos

    def draw(self, ax, s=None):
        """Draw on matplotlib axes; colors and sizes follow the paper's Figures 5-6."""
        from matplotlib.collections import PatchCollection
        from matplotlib.patches import Ellipse, FancyArrowPatch, FancyBboxPatch

        P = self.layout()
        N, E = self.attributes(s)
        ax.clear()
        big = len(self.nodes) > 400
        half = np.array([a[4][0] for a in N]) / 2 + 12
        xl = (P[:, 0] - half).min(), (P[:, 0] + half).max()
        w0, h0 = xl[1] - xl[0], np.ptp(P[:, 1]) + 80
        ax.set_xlim(*xl)
        ax.set_ylim(P[:, 1].min() - 40, P[:, 1].max() + 40)
        fig = ax.figure
        box = ax.get_position()
        scale = min(
            fig.get_figwidth() * box.width * 72 / w0, fig.get_figheight() * box.height * 72 / h0
        )
        for (a, b), (c, lw) in E.items():
            p, q = P[a], P[b]
            d = q - p
            r = lambda k, v: (
                N[k][4][0] / 2
                if N[k][0] == 'circle'
                else min(N[k][4][0] / 2 / max(abs(v[0]), 1e-9), 10 / max(abs(v[1]), 1e-9))
            )
            u = d / (np.hypot(*d) or 1)
            s0, s1 = p + u * r(a, u), q - u * r(b, u)
            if big:
                ax.plot([s0[0], s1[0]], [s0[1], s1[1]], color=c, lw=max(0.3, lw * 0.4), zorder=1)
            else:
                ax.add_patch(
                    FancyArrowPatch(
                        s0,
                        s1,
                        arrowstyle='-|>',
                        mutation_scale=max(3, min(11, 11 * scale)),
                        color=c,
                        lw=max(0.5, lw * min(1, scale)),
                        connectionstyle='arc3,rad=0.06',
                        shrinkA=0,
                        shrinkB=0,
                        zorder=1,
                    )
                )
        self.artists = []
        self.texts = []
        for k, (sh, fc, lc, lw, (w, h), _) in enumerate(N):
            pt = (
                Ellipse(P[k], w, h)
                if sh == 'circle'
                else FancyBboxPatch(
                    P[k] - (w / 2 + 3, 10), w + 6, 20, boxstyle='round,pad=0,rounding_size=4'
                )
            )
            pt.set(facecolor=fc, edgecolor=lc, linewidth=lw, zorder=2)
            ax.add_patch(pt)
            self.artists.append(pt)
            self.texts.append(
                ax.text(
                    *P[k],
                    self.nodes[k] if sh == 'box' else self.nodes[k].split(':')[0],
                    ha='center',
                    va='center',
                    zorder=3,
                    clip_on=True,
                )
            )
        ax.set_aspect('equal', adjustable='datalim')
        ax.axis('off')
        self._lw = [a[3] for a in N]
        self.sizes = [a[4] for a in N]
        self.rescale(ax)
        t = self.title + (f'\n{self.samples[s]}' if s is not None and self.samples else '')
        fig.suptitle(t, fontsize=11, y=0.99)
        return N

    def rescale(self, ax):
        """Keep text and outlines in proportion when the view is zoomed."""
        fig = ax.figure
        box = ax.get_position()
        (x0, x1), (y0, y1) = ax.get_xlim(), ax.get_ylim()
        k = min(
            fig.get_figwidth() * box.width * 72 / abs(x1 - x0),
            fig.get_figheight() * box.height * 72 / abs(y1 - y0),
        )
        for i, t in enumerate(self.texts):
            fs = (9.5 if i < self.n_mol else 6.5) * k
            t.set_fontsize(max(1, min(22, fs)))
            t.set_visible(fs > 1.5)
        for a, lw in zip(self.artists, self._lw):
            a.set_linewidth(max(0.3, lw * min(1.6, k)))

    def describe(self, k, s=None):
        """Hover text: probability for molecules, activity/consistency for interactions."""
        v = lambda x: 'unknown' if x is None or np.isnan(x) else f'{x:.3f}'
        if k < self.n_mol:
            r = self.mol_row[k]
            return f'{self.nodes[k]}  ({r.type})\nprobability: {v(self.mol_prob(k, s))}'
        j = k - self.n_mol
        t = (
            f'{self.nodes[k]}\nin: {self.in_text[j].rstrip(", ")}\nout:'
            f' {self.out_text[j].rstrip(", ")}'
        )
        return (
            t
            if self.score is None or s is None
            else t
            + f'\nactivity: {v(self.score["activity"][j, s])}\nconsistency:'
            f' {v(self.score["consistency"][j, s])}'
        )

    def components(self, k, s=None):
        """nodeclick on a complex: member genes with their own probabilities."""
        if k >= self.n_mol or self.model is None:
            return []
        out = []
        for g in parse_link(self.mol_row[k].link):
            p = self.model.prob('protein', 'LL:' + g)[s] if s is not None else np.nan
            out.append(('LL:' + g, g, p))
        return out

    def open_gene(self, k, opener=webbrowser.open):
        if k < self.n_mol:
            r = self.mol_row[k]
            g = re.findall(r'LL:(\d+)', r.link)
            url = (
                GENE_URL.format(g[0])
                if g
                else SYMBOL_URL.format(
                    re.sub(r'\W+', '+', r.name), self.model.db.species if self.model else 'human'
                )
            )
            opener(url)
            return url

    # -- text output ---------------------------------------------------------
    def tables(self, s=None):
        """bg2text: rows of the node table and of the edge table for one sample."""
        n = self.samples[s] if s is not None and self.samples else 'all'
        g = lambda x: 'NA' if x != x else '%.4f' % x
        A = self.attributes(s)[0]
        q = self.score['edge_consistency'] if self.score is not None and s is not None else {}
        N = [
            [n, str(k + 1), x, 'molecule' if k < self.n_mol else 'interaction', g(A[k][5])]
            for k, x in enumerate(self.nodes)
        ]
        none = [np.nan] * max(1, len(self.samples))
        return N, [
            [
                n,
                str(a + 1),
                str(b + 1),
                e['role'],
                g(q.get((a - self.n_mol, e['row']), none)[s or 0]),
            ]
            for (a, b), e in sorted(self.edges.items())
        ]

    def write_text(self, folder, stem, structure=True):
        """'Text Output': _molprobs, _act, _con, _cna, and the tables _nodes and _edges
        with the structure of the network (all samples in one file each)."""
        d = Path(folder) / stem
        d.mkdir(parents=True, exist_ok=True)
        done = []
        mol = sorted(self.mol_row, key=lambda a: self.mol_row[a].mol)
        first = {}
        for a in mol:
            first.setdefault(self.mol_row[a].mol, a)
        keep = list(first.values())
        lab = [self.mol_row[a].name for a in keep]
        pr = {id(r): k for k, r in enumerate(self.rows)}
        if self.score is not None:
            f = d / f'{stem}_molprobs.txt'
            write_matrix(
                f,
                self.score['row_prob'][[pr[id(self.mol_row[a])] for a in keep]],
                lab,
                self.samples,
                'Molecule',
                '%1.4f',
            )
            done.append(f)
            for key, suf in (('activity', 'act'), ('consistency', 'con')):
                f = d / f'{stem}_{suf}.txt'
                done.append(f)
                rows = [
                    f'{n}\t{i}\t{o}' for n, i, o in zip(self.intxns, self.in_text, self.out_text)
                ]
                write_matrix(
                    f, self.score[key], rows, self.samples, 'Interaction\tInputs\tOutputs', '%1.4f'
                )
        if structure:
            T = [
                self.tables(s)
                for s in (
                    range(len(self.samples))
                    if self.samples and self.score is not None
                    else [None]
                )
            ]
            for i, (suf, head) in enumerate((
                ('nodes', 'Sample\tNode\tName\tKind\tProbability_or_activity'),
                ('edges', 'Sample\tSource_node\tSink_node\tRole\tConsistency'),
            )):
                f = d / f'{stem}_{suf}.txt'
                f.write_text(
                    head + '\n' + ''.join('\t'.join(r) + '\n' for t in T for r in t[i]),
                    encoding='utf-8',
                )
                done.append(f)
        return d, done


def safe_name(name, plus=False):
    """Folder name used by drawpw_gui: 35 characters + source, punctuation -> _."""
    p = name.rfind('(')
    if p > 34:
        name = name[:35] + name[p:]
    return re.sub(r'[^\w ]', '_', name) + ('_plus' if plus else '')


def create_pw(db, genes, values=None, title='Pathway Graph'):
    """create_pw.m: graph of every interaction that touches the listed molecules.
    values: dict molecule name -> number (shaded relative to the maximum)."""
    genes = set(genes)
    ids = sorted({r.intxn for r in db.rows if r.name in genes})
    rows = [r for i in ids for r in db.by_intxn[i]]
    if not rows:
        raise ValueError('None of the listed names occurs in the pathway database.')
    net = Network(rows, title, highlight=genes, values=values)
    m = np.zeros((len(net.nodes),) * 2)
    for a, b in net.edges:
        m[a, b] = 1
    return net, net.nodes, m
