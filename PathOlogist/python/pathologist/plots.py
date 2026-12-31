"""Figures opened by 'Plot Selected Pw' and kmplot.m (matplotlib)."""

import numpy as np

from .analysis import METRICS, kaplan_meier

BLUE, RED, GREY = '#2166ac', '#c0392b', '#555555'


def _steps(ax, km, color, label):
    ax.step(
        np.r_[km['t'], km['t'][-1]],
        np.r_[km['s'], km['s'][-1]],
        where='post',
        color=color,
        lw=1.8,
        label=label,
    )
    ax.plot(km['censor_t'], km['censor_s'], '+', color=color, ms=7)


def km_single(fig, time, censor, alpha=0.05):
    """kmplot.m: one survival curve with its confidence band and median."""
    ax = fig.subplots()
    k = kaplan_meier(time, censor, alpha)
    _steps(ax, k, BLUE, 'Data')
    ax.fill_between(
        k['t'],
        k['lower'],
        k['upper'],
        step='post',
        color=BLUE,
        alpha=0.15,
        lw=0,
        label=f'{100 * (1 - alpha):g}% confidence interval',
    )
    if not np.isnan(k['median']):
        ax.plot(
            [0, k['median'], k['median']],
            [0.5, 0.5, 0],
            ':',
            color=GREY,
            label=f"Median time {k['median']:.4g}",
        )
    ax.set(
        xlabel='Time',
        ylabel='Estimated survival function',
        ylim=(0, 1.05),
        title='Kaplan-Meier estimate of survival function',
    )
    ax.set_xlim(left=0)
    ax.legend(frameon=False)
    return k


def plot_result(fig, res, rank, title=None):
    """One pathway from an analysis.Result, chosen by its rank."""
    i = int(res.order[rank])
    name = res.labels[i]
    x = res.extra
    y = x['data'][i]
    metric = METRICS.get(name[:4], 'score')
    p = res.columns[next(iter(res.columns))][rank]
    if res.test == 'binary':
        ax = fig.subplots()
        for g, c in ((1, BLUE), (2, RED)):
            k = np.where(x['group'] == g)[0]
            ax.plot(k + 1, y[k], 'o', color=c, ms=5, label=x['group_names'][g - 1])
            ax.plot([k[0] + 1, k[-1] + 1], [y[k].mean()] * 2, color=c, lw=1.5)
        ax.set(xlabel='samples', ylabel=metric)
        if 'states' in x and x['states']['ok'][i]:
            s = x['states']
            ax.axhline(s['cutoff'][i], color='#777777', lw=1, ls='--')
            w = 'active' if name[:4] == 'act:' else 'consistent'
            p = (
                f"{p:.3g}; {w}: {s['on1'][i]} of {(x['group'] == 1).sum()} against"
                f" {s['on2'][i]} of {(x['group'] == 2).sum()} samples, contingency p ="
                f" {s['p'][i]:.3g}"
            )
        ax.legend(frameon=False)
    elif res.test == 'correlation':
        ax = fig.subplots()
        v = x['values']
        ax.plot(v, y, 'o', color=BLUE, ms=5)
        if np.isfinite(y).all() and np.ptp(v) > 0:
            b = np.polyfit(v, y, 1)
            q = np.array([v.min(), v.max()])
            ax.plot(q, np.polyval(b, q), color=RED, lw=1.5)
        ax.set(xlabel='sample value', ylabel=metric)
        p = f"{p:.3g}, rho = {res.columns['Rho'][rank]:.3f}"
    elif res.test == 'survival':
        ax, bx = fig.subplots(1, 2)
        g = x['groups'][i]
        if g[0] == 0:
            ax.text(0.5, 0.5, 'No valid split into two groups', ha='center', transform=ax.transAxes)
            ax.axis('off')
            bx.axis('off')
        else:
            for k, c, l in ((1, RED, 'high'), (2, BLUE, 'low')):
                w = np.where(g == k)[0]
                ax.plot(w + 1, y[w], 'o', color=c, ms=5, label=f'{l} (n={len(w)})')
                _steps(bx, kaplan_meier(x['time'][w], x['censor'][w]), c, l)
            ax.set(xlabel='samples', ylabel=metric)
            ax.legend(frameon=False)
            bx.set(
                xlabel='Time',
                ylabel='Estimated survival',
                ylim=(0, 1.05),
                title='Kaplan-Meier (+ = censored)',
            )
            bx.set_xlim(left=0)
            bx.legend(frameon=False)
            p = f"{p:.3g}, hazard ratio per SD = {res.columns['HR_per_SD'][rank]:.2f}"
    fig.suptitle(
        f'{title or name}\np = {p if isinstance(p, str) else format(p, ".3g")}', fontsize=10
    )


# ------------------------------------------------ views of the input data
# classes, as in the heatmap
PAL = ['#228833', '#ddaa33', '#aa3377', '#777777', '#44bb99', '#8c564b', '#bbbbbb']


def _ticks(ax, cols):
    """Sample names in the size that fits between two samples; none if that is too small to read."""
    q = ax.get_subplotspec()
    w = (
        (q.get_position(ax.figure).width if q else ax.get_position().width)
        * ax.figure.get_figwidth()
        * 72
        / (len(cols) + 1)
    )
    size = min(8, 0.85 * w)
    few = size >= 3.2
    ax.set_xticks(
        np.arange(len(cols)) if few else [],
        cols if few else [],
        rotation=90,
        fontsize=size if few else 8,
    )
    ax.set_xlim(-1, len(cols))


def library_overview(fig, Y, cols):
    """Raw counts: reads and share of zero counts per sample."""
    a, b = fig.subplots(2, 1)
    x = np.arange(len(cols))
    a.bar(x, Y.sum(0) / 1e6, color='#4477aa')
    a.axhline(np.median(Y.sum(0)) / 1e6, color=RED, lw=1)
    a.set(title='Library size (red: median)', ylabel='million reads')
    _ticks(a, cols)
    b.bar(x, 100 * (Y == 0).mean(0), color='#ccbb44')
    b.set(title='Genes with a zero count', ylabel='% of genes')
    _ticks(b, cols)


def _box(ax, X, cols, title, label):
    q = np.nanpercentile(X, [5, 25, 50, 75, 95], axis=0)
    x = np.arange(len(cols))
    ax.vlines(x, q[0], q[4], color='#9fb3c8', lw=1)
    ax.bar(x, q[3] - q[1], bottom=q[1], width=0.7, color='#bcd3ea', edgecolor='#4477aa', lw=0.6)
    ax.plot(x, q[2], '_', color=RED, ms=7, mew=1.6)
    ax.set(title=title, ylabel=label)
    _ticks(ax, cols)


def normalized_overview(fig, Y, n, cols, what='Raw counts'):
    """Non-zero values per sample before and after normalization."""
    ax = fig.subplots(2, 2, width_ratios=[1.6, 1])
    R = np.where(n.zero, np.nan, np.log2(np.maximum(Y, 1)))
    L = np.where(n.zero, np.nan, n.logcpm)
    for i, (X, t, l) in enumerate((
        (R, f'{what}, log2 (non-zero)', 'log2 count'),
        (L, 'After TMM + voom (non-zero)', 'log2-CPM'),
    )):
        _box(ax[i, 0], X, cols, t, l)
        v = X[np.isfinite(X)]
        e = np.linspace(v.min(), v.max(), 60)
        for j in range(min(len(cols), 200)):
            h = np.histogram(X[:, j][np.isfinite(X[:, j])], e, density=True)[0]
            ax[i, 1].plot((e[1:] + e[:-1]) / 2, h, color='#4477aa', lw=0.7, alpha=0.45)
        ax[i, 1].set(title='Density, one line per sample', xlabel=l)


def normal_check(fig, n):
    """Is the transformed value of a gene normal over the samples?"""
    from scipy.stats import norm as N
    from .normalize import normality

    q = normality(n)
    a, b, c = fig.subplots(1, 3)
    if q['genes'] == 0:
        a.text(0.5, 0.5, 'Too few samples for this check', ha='center', transform=a.transAxes)
        return
    x = np.linspace(-4, 4, 200)
    a.hist(
        np.clip(q['raw'], -4, 4), 80, density=True, histtype='step', color='#999999', label='CPM'
    )
    a.hist(np.clip(q['z'], -4, 4), 80, density=True, color='#bcd3ea', label='after voom')
    a.plot(x, N.pdf(x), color=RED, lw=1.8, label='normal')
    a.set(title='Standardized values, all genes', xlabel='SD units')
    a.legend(frameon=False, loc='upper left', fontsize=7.5)
    p = np.r_[
        np.linspace(0.0005, 0.01, 20), np.linspace(0.01, 0.99, 150), np.linspace(0.99, 0.9995, 20)
    ]
    t = N.ppf(p)
    b.plot(t, np.quantile(q['raw'], p), color='#999999', lw=1.5, label='CPM')
    b.plot(t, np.quantile(q['z'], p), color=BLUE, lw=2, label='after voom')
    b.plot(t, t, ':', color=RED, label='normal')
    b.set(title='Q-Q plot', xlabel='normal quantile', ylabel='observed', ylim=(-5, 6))
    b.legend(frameon=False, fontsize=7.5)
    e = np.linspace(-3, 6, 60)
    c.hist(
        np.clip(q['skew_raw'], -3, 6),
        e,
        histtype='step',
        color='#999999',
        lw=1.5,
        label=f"CPM, median {np.nanmedian(q['skew_raw']):.2f}",
    )
    c.hist(
        np.clip(q['skew'], -3, 6),
        e,
        color='#bcd3ea',
        label=f"after voom, median {np.nanmedian(q['skew']):.2f}",
    )
    c.axvline(0, color=RED, lw=1)
    c.set(title='Skewness per gene (normal: 0)', xlabel='skewness', ylabel='genes')
    c.legend(frameon=False, fontsize=7.5)
    fig.suptitle(
        f"{q['genes']:,} genes with at least 10 non-zero samples; zero counts are left out"
    )


def factor_overview(fig, n, cols):
    a, b = fig.subplots(1, 2, width_ratios=[1.8, 1])
    x = np.arange(len(cols))
    a.bar(x, np.log2(n.factors), color='#4477aa')
    a.axhline(0, color=GREY, lw=0.8)
    a.set(title='TMM factor', ylabel='log2 factor')
    _ticks(a, cols)
    b.plot(n.library / 1e6, n.library * n.factors / 1e6, 'o', color=BLUE, ms=4)
    m = [0, max(n.library.max(), (n.library * n.factors).max()) / 1e6]
    b.plot(m, m, ':', color=GREY)
    b.set(title='Library size', xlabel='million reads', ylabel='effective (x TMM factor)')


def udp_overview(fig, U, status, names):
    a, b = fig.subplots(1, 2) if status is not None else (fig.subplots(), None)
    a.hist(U[np.isfinite(U)], 40, color='#4477aa')
    a.set(title='All UDP values', xlabel='P(up)', ylabel='count')
    a.set_yscale('log')
    if b is None:
        return
    k = [int((status == c).sum()) for c in names]
    b.barh(
        [names[c] for c in names],
        k,
        color=['#228833', '#4477aa', '#ccbb44', '#bbbbbb', '#777777', '#dddddd', '#99bbdd'][
            : len(k)
        ],
    )
    b.invert_yaxis()
    b.set_title('Calls per gene')
    for i, v in enumerate(k):
        b.text(v, i, f' {v}', va='center')
    b.set_xlim(0, max(k + [1]) * 1.2)


def gene_fit(fig, s, i, ax=None):
    """Histogram of one gene (non-zero samples, log2-CPM) with the gamma distributions in use
    (solid), those that were not accepted (dotted) and the UDP curve."""
    from . import gamma2

    ax = ax or fig.subplots()
    t, off = s.fits, s.norm.offset
    z = s.norm.zero[i]
    x = s.X[i][~z]
    u = s.U[i][~z]
    st = gamma2.STATUS[int(t['status'][i])]
    if len(x):
        ax.hist(
            x - off,
            max(8, int(np.sqrt(len(x)) * 2)),
            density=True,
            color='#d9e2ec',
            edgecolor='white',
        )
    if np.isfinite(t['shape1'][i]):
        g = np.linspace(x.min() - 0.06 * np.ptp(x), x.max() + 0.06 * np.ptp(x), 400)
        g = g[g + t['shift'][i] > 1e-6]
        if t['status'][i] != 0:
            on = u.max() > 0
            ax.plot(
                g - off,
                gamma2.gamma.pdf(g + t['shift'][i], t['shape1'][i], scale=t['scale1'][i]),
                color=RED if on else BLUE,
                lw=2.4,
                label=f"one gamma, all samples {'up' if on else 'down'}",
            )
            ax.legend(frameon=False, loc='upper left')
            st += f': P(up) = {int(on)} in all samples'
    if np.isfinite(t['shape'][i]).all():
        d, p, c = gamma2.curves(t, i, g)
        ls = '-' if t['status'][i] == 0 else ':'
        no = '' if t['status'][i] == 0 else ', not accepted'
        ax.plot(g - off, d, color=BLUE, lw=2, ls=ls, label='down' + no)
        ax.plot(g - off, p, color=RED, lw=2, ls=ls, label='up' + no)
        st += f"\noverlap {t['overlap'][i]:.2f}"
        if t['status'][i] == 0:
            r = ax.twinx()
            r.plot(g - off, c, color='#333333', lw=1.2, ls='--')
            r.plot(x - off, u, 'o', color='#333333', ms=3.5)
            r.set(ylim=(-0.03, 1.03), ylabel='P(up), dashed')
        ax.legend(frameon=False, loc='upper left')
    ax.set(
        title=f'{s.gene_label(i)}: {st}'
        + (f' | {int(z.sum())} zero-count samples (UDP 0)' if z.any() else ''),
        xlabel='log2-CPM, non-zero samples',
        ylabel='density',
    )


def gene_profile(fig, s, i):
    """One gene over all samples: expression, up/down probability and fit."""
    cols = s.cols
    cl = s.S['Class'] if len(s.S['Class']) == len(cols) else None
    o = np.argsort(np.array(cl), kind='stable') if cl else np.arange(len(cols))
    u = sorted(set(cl)) if cl else ['']
    col = [PAL[u.index(cl[j]) % 7] if cl else BLUE for j in o]
    x = np.arange(len(cols))
    fit = s.X is not None and s.fits is not None
    ax = np.atleast_1d(fig.subplots((s.U is not None) + (s.X is not None) + fit, 1))
    k = 0
    if s.X is not None:
        ax[0].bar(x, s.X[i][o], color=col)
        z = np.where(s.norm.zero[i][o])[0]
        ax[0].plot(z, np.zeros(len(z)), 'x', color=GREY, ms=5, label='zero count')
        c, *_, about = s.annot[i]
        about = [f'chromosome {c}' if len(c) < 3 else c, about]
        ax[0].set(
            ylabel='normalized expression',
            title=', '.join([s.gene_label(i), *(x for x in about if x and x != 'chromosome ')]),
        )
        _ticks(ax[0], [] if s.U is not None else [cols[j] for j in o])
        ax[0].set_xlim(-1, len(cols))
        k = 1
        for g, c in zip(u, PAL):
            if cl:
                ax[0].bar(0, 0, color=c, label=g)
        if cl or len(z):
            ax[0].legend(frameon=False, ncols=6, loc='upper right', fontsize=7.5)
            ax[0].margins(y=0.18)
    if s.U is None:
        return
    ax[k].scatter(x, s.U[i][o], c=col, s=18)
    ax[k].set(ylabel='P(up)', ylim=(-0.05, 1.05))
    _ticks(ax[k], [cols[j] for j in o])
    if fit:
        gene_fit(fig, s, i, ax[-1])


def sample_overview(fig, table):
    """Class sizes, sample values and survival, whichever were entered."""
    cls, val, tim, cen = table
    have = [k for k, v in (('c', cls), ('v', val), ('s', tim and cen)) if v]
    if not have:
        ax = fig.subplots()
        ax.axis('off')
        ax.text(
            0.5,
            0.5,
            'Enter the condition, a value or survival data\nto see a summary here',
            ha='center',
            va='center',
            color=GREY,
        )
        return
    for ax, k in zip(np.atleast_1d(fig.subplots(len(have), 1)), have):
        if k == 'c':
            u, n = np.unique(cls, return_counts=True)
            ax.bar(u, n, color=[PAL[i % 7] for i in range(len(u))], width=0.6)
            ax.set(title='Samples per condition')
            for i, v in enumerate(n):
                ax.text(i, v, str(v), ha='center', va='bottom')
            ax.margins(y=0.15)
        elif k == 'v':
            v = np.array(val, float)
            ax.hist(v[np.isfinite(v)], 20, color='#4477aa')
            ax.set(title=f'Value ({np.isnan(v).sum()} missing)')
        else:
            t, c = np.array(tim, float), np.array(cen, float)
            ok = np.isfinite(t) & np.isfinite(c)
            _steps(ax, kaplan_meier(t[ok], c[ok] != 0), BLUE, 'all samples')
            ax.set(
                title=(
                    f'Survival, all samples ({int((c[ok] == 0).sum())} events,'
                    f' {int((c[ok] != 0).sum())} censored)'
                ),
                xlabel='time',
                ylim=(0, 1.05),
            )


def metrics_overview(fig, r):
    a, b = fig.subplots(1, 2)
    e = np.linspace(0, 1, 41)
    for k, c in (('activity', BLUE), ('consistency', RED)):
        v = r[k][np.isfinite(r[k])]
        a.hist(v, e, histtype='step', color=c, lw=1.8, label=k)
    a.set(title='Pathway scores', xlabel='score', ylabel='count')
    a.legend(frameon=False)
    q = r['coverage']
    b.hist(q[:, 1] / np.maximum(q[:, 0], 1), 25, color='#228833')
    b.set(
        title='Share of interactions that could be scored',
        xlabel='scored / all interactions',
        ylabel='pathways',
    )


# ------------------------------------------ differential expression test and GSEA
def volcano(fig, d, k=None, labels=10):
    """Fold change against p value of every tested gene; k: row to mark."""
    ax = fig.subplots()
    f, p = d.columns['logFC'], np.maximum(d.columns['P.Value'], 1e-300)
    y = -np.log10(p)
    u = d.direction()
    for t, c, n in (
        ('', '#c3c9d0', 'not selected'),
        ('down', BLUE, f'lower in {d.group_names[0]}'),
        ('up', RED, f'higher in {d.group_names[0]}'),
    ):
        i = u == t
        ax.plot(
            f[i],
            y[i],
            'o',
            color=c,
            ms=3 if t == '' else 4,
            mew=0,
            alpha=0.6 if t == '' else 0.85,
            label=f'{n} ({int(i.sum()):,})',
            rasterized=len(f) > 3000,
        )
    for x in ([-d.lfc, d.lfc] if d.lfc else []):
        ax.axvline(x, color='#9aa5b1', lw=0.7)
    q = np.where(d.columns['adj.P.Val'] < d.fdr)[0]
    if len(q):
        ax.axhline(y[q].min(), color='#9aa5b1', lw=0.7)
    m = 1.12 * max(1e-9, abs(f).max())
    t = 1.06 * max(1, y.max())
    ax.set_xlim(-m, m)
    ax.set_ylim(-0.02 * t, t)
    w, h = fig.get_figwidth() * 34 / m, fig.get_figheight() * 58 / t
    put = []  # points per unit
    # best genes first; a label that would cover another one is left out
    for i in np.where(u != '')[0]:
        a, b = f[i] * w, y[i] * h
        z = 4.6 * len(d.label(i)) + 6
        box = (a if f[i] > 0 else a - z, a + z if f[i] > 0 else a)
        if len(put) == labels:
            break
        if any(box[0] < q[1] and q[0] < box[1] and abs(b - q[2]) < 9 for q in put):
            continue
        put.append((*box, b))
        ax.annotate(
            d.label(i),
            (f[i], y[i]),
            xytext=(4 if f[i] > 0 else -4, 3),
            textcoords='offset points',
            ha='left' if f[i] > 0 else 'right',
            fontsize=7.5,
        )
    if k is not None:
        ax.plot(f[k], y[k], 'o', mfc='none', mec='#1f2933', ms=10, mew=1.5)
    ax.set(
        xlabel=f'log2 fold change ({d.group_names[0]} against {d.group_names[1]})',
        ylabel='-log10(p value)',
        title=(
            f'{len(f):,} genes tested; selected: adjusted p < {d.fdr:g} and |log2 fold change| at'
            f' least {d.lfc:g}'
        ),
    )
    ax.legend(frameon=False, loc='upper center', bbox_to_anchor=(0.5, -0.09), ncols=3)


def deg_scatter(fig, d, k):
    """Expression of one gene in every sample, on the scale that was tested: the group of
    interest first, then the reference, with the mean of each group."""
    ax = fig.subplots()
    o = np.argsort(d.group, kind='stable')
    y, at = d.E[k][o], 0
    for g, c in ((1, RED), (2, BLUE)):
        v = y[d.group[o] == g]
        x = np.arange(at, at + len(v))
        ax.plot(x, v, 'o', color=c, ms=5, label=f'{d.group_names[g - 1]} (n={len(v)})')
        ax.plot([x[0] - 0.4, x[-1] + 0.4], [v.mean()] * 2, color=c, lw=1.5)
        at += len(v)
    ax.axvline((d.group == 1).sum() - 0.5, color='#bbbbbb', lw=0.8, ls=':')
    _ticks(ax, [d.samples[i] for i in o])
    s, n, c = d.symbols[k], d.names[k], d.columns
    ax.set(
        xlabel='Samples',
        ylabel=(
            'Expression (log2-CPM)'
            if d.info['zeros'] == 'as limma'
            else 'Normalized expression (zeros at 0)'
        ),
    )
    ax.legend(frameon=False)
    ax.set_title(
        (f'{s} ({n})' if s and s != n else n)
        + f"\nlog2FC = {c['logFC'][k]:.2f}, p value = {c['P.Value'][k]:.3g}, adjusted p value ="
        f" {c['adj.P.Val'][k]:.3g}"
    )


def voom_trend(fig, d):
    """Mean-variance trend from which voom takes the weights."""
    ax = fig.subplots()
    t = d.trend
    ax.plot(
        t['x'],
        t['y'],
        'o',
        color='#9fb3c8',
        ms=2.5,
        mew=0,
        alpha=0.5,
        label='gene',
        rasterized=True,
    )
    ax.plot(t['line_x'], t['line_y'], color=RED, lw=2, label=f"lowess trend (span {t['span']:.2f})")
    ax.set(
        xlabel='log2(count size + 0.5)',
        ylabel='square root of the standard deviation',
        title='voom mean-variance trend',
    )
    ax.legend(frameon=False)


def _wrap(t, n=46):
    import textwrap

    q = textwrap.wrap(t, n)
    return '\n'.join(q[:2]) + (' ...' if len(q) > 2 else '')


def gsea_dotplot(fig, g, sign, n=20, by='NES'):
    """The n strongest activated (sign 1) or suppressed (sign -1) gene sets,
    whatever their p value. x: gene ratio (core genes / set size); dot size:
    core genes; color: -log10 adjusted p, blue (low) to red (high); the scale
    ends at 2 (adjusted p = 0.01) or at the largest value, if that is higher.
    Activated sets run from bottom left to top right, suppressed sets from top
    left to bottom right."""
    from .heatmap import color_scale

    fig.clear()
    c = g.columns
    i = g.top(sign, n, by)
    word = 'Activated' if sign > 0 else 'Suppressed'
    if not len(i):
        ax = fig.add_axes([0, 0, 1, 1])
        ax.axis('off')
        ax.text(0.5, 0.5, f'No {word.lower()} gene set', ha='center', color=GREY)
        return i
    i = i[np.lexsort((abs(c['NES'][i]), c['GeneRatio'][i]))][::sign]
    both = np.r_[g.top(1, n, by), g.top(-1, n, by)]
    q = lambda k: -np.log10(np.maximum(c['p.adjust'][k], 1e-300))
    hi = max(2, q(both).max())
    cnt = c['Count'][both]
    lo, up = cnt.min(), cnt.max()
    # one scale for both plots
    area = lambda v: 28 + 230 * (np.asarray(v, float) - lo) / max(1, up - lo)
    fw, fh = fig.get_figwidth(), fig.get_figheight()
    lab = [_wrap(g.names[k]) for k in i]
    fs = max(5.5, min(9, 0.8 * fh * 72 / len(i) / 2.5))
    left = min(0.5, max(len(x) for l in lab for x in l.split('\n')) * fs * 0.55 / 72 / fw + 0.03)
    W = 0.80 - left
    ax = fig.add_axes([left, 0.1, W, 0.81])
    y = np.arange(len(i))
    s = ax.scatter(
        c['GeneRatio'][i],
        y,
        s=area(c['Count'][i]),
        c=q(i),
        cmap=color_scale(),
        vmin=0,
        vmax=hi,
        edgecolors='#334e68',
        linewidths=0.7,
        zorder=3,
    )
    ax.set_yticks(y, lab, fontsize=fs)
    ax.set_ylim(-0.8, len(i) - 0.2)
    ax.grid(color='#e4e9ee', lw=0.7)
    ax.set_axisbelow(True)
    ax.margins(x=0.09)
    ax.set(xlabel='Gene ratio (core genes / genes in the set)')
    title = (
        f"{word}: top {len(i)} gene sets by {'|NES|' if by == 'NES' else 'p value'}, no"
        ' significance limit'
    )
    fig.text(
        left,
        0.955,
        title,
        fontsize=min(11, (0.98 - left) * fw * 72 / (0.6 * len(title))),
        fontweight='bold',
        va='center',
    )
    cb = fig.colorbar(s, cax=fig.add_axes([0.84, 0.55, 0.022, 0.3]))
    cb.outline.set_linewidth(0.5)
    fig.text(0.84, 0.88, '-log10(adjusted p)', fontsize=8.5)
    v = np.unique(np.round(np.linspace(lo, up, 4)).astype(int))
    bx = fig.add_axes([0.83, 0.14, 0.15, 0.3])
    bx.axis('off')
    bx.set(xlim=(0, 1), ylim=(-0.6, max(3, len(v) - 1) + 0.6))
    bx.scatter(
        np.full(len(v), 0.15),
        np.arange(len(v)),
        s=area(v),
        c='#d9e2ec',
        edgecolors='#334e68',
        linewidths=0.7,
    )
    for j, x in enumerate(v):
        bx.text(0.36, j, str(x), va='center', fontsize=8.5)
    fig.text(0.84, 0.46, 'Core genes', fontsize=8.5)
    ax.info = i
    return i


def gsea_curve(fig, g, k):
    """Running enrichment score of one gene set (as gseaplot)."""
    from .gsea import running_score

    a, b, e = fig.subplots(3, 1, height_ratios=[3, 0.5, 1.4], sharex=True)
    r = running_score(g, k)
    c = g.columns
    x = np.arange(1, len(r) + 1)
    col = RED if c['NES'][k] > 0 else BLUE
    a.plot(x, r, color=col, lw=1.8)
    a.axhline(0, color='#9aa5b1', lw=0.8)
    j = int(np.argmax(r) if c['NES'][k] > 0 else np.argmin(r))
    a.plot([j + 1] * 2, [0, r[j]], color='#1f2933', lw=1)
    a.set(
        ylabel='running score',
        title=(
            f"{g.names[k]}\nNES {c['NES'][k]:.2f}, p = {c['pvalue'][k]:.3g}, adjusted p ="
            f" {c['p.adjust'][k]:.3g}; {c['Count'][k]} core genes of {c['setSize'][k]}"
        ),
    )
    b.vlines(g.members[k] + 1, 0, 1, color='#52606d', lw=0.7)
    b.set_yticks([])
    b.set_ylabel('genes', rotation=0, ha='right', va='center')
    e.fill_between(x, g.stats, color='#9fb3c8', lw=0, rasterized=True)
    e.set(ylabel='statistic', xlabel='rank in the ordered gene list')
    e.set_xlim(1, len(r))


# ------------------------------------------------ sample QC
def pca(ax, q, a, b, groups=None, by=None, names=None, legend=True):
    """Component a against component b, one dot per sample, colored by group."""
    x, y = q.scores[:, a - 1], q.scores[:, b - 1]
    num = None
    if groups is not None:
        u = sorted({str(g) for g in groups})
        if len(u) > 12:
            try:
                num = np.array([float(g) if str(g).strip() else np.nan for g in groups])
            except ValueError:
                groups = by = None
    if num is not None:
        from .heatmap import color_scale

        s = ax.scatter(x, y, c=num, cmap=color_scale(), s=42, edgecolors='#334e68', linewidths=0.6)
        ax.figure.colorbar(s, ax=ax, label=by, shrink=0.7) if legend else None
    elif groups is not None:
        for i, g in enumerate(u):
            k = np.array([str(v) == g for v in groups])
            ax.scatter(
                x[k],
                y[k],
                s=42,
                color=PAL[i % 7],
                marker='os^Dv'[i // 7 % 5],
                edgecolors='white',
                linewidths=0.6,
                label=g or '(empty)',
            )
        if legend:
            ax.legend(frameon=False, title=by, fontsize=7.5)
    else:
        ax.scatter(x, y, s=42, color=BLUE, edgecolors='white', linewidths=0.6)
    for i, f in enumerate(q.flags):
        if f:
            ax.plot(x[i], y[i], 'o', mfc='none', mec=RED, ms=12, mew=1.4)
    for i in range(len(x)) if names is not None else [i for i, f in enumerate(q.flags) if f]:
        ax.annotate(
            names[i] if names is not None else q.cols[i],
            (x[i], y[i]),
            xytext=(5, 4),
            textcoords='offset points',
            fontsize=7,
        )
    ax.axhline(0, color='#d5dce3', lw=0.7, zorder=0)
    ax.axvline(0, color='#d5dce3', lw=0.7, zorder=0)
    ax.margins(0.08)
    ax.set(
        xlabel=f'PC{a} ({100 * q.share[a - 1]:.1f}% of the variance)',
        ylabel=f'PC{b} ({100 * q.share[b - 1]:.1f}%)',
        title=f'PC{a} against PC{b}, {q.top} most variable genes'
        + ('; red ring: sample to check' if any(q.flags) else ''),
    )


def pca_pair(fig, q, a, b, **view):
    if q.scores.shape[1] < max(a, b):
        ax = fig.subplots()
        ax.axis('off')
        ax.text(0.5, 0.5, 'Too few samples for this component', ha='center')
        return
    pca(fig.subplots(), q, a, b, **view)


def pca_both(fig, q, **view):
    """PC1-PC2 and PC2-PC3 side by side (saved picture)."""
    if q.scores.shape[1] < 3:
        return pca_pair(fig, q, 1, 2, **view)
    a, b = fig.subplots(1, 2)
    pca(a, q, 1, 2, legend=False, **view)
    pca(b, q, 2, 3, **view)


def batch_pca(fig, b, condition=None):
    """PC1 against PC2 before (left) and after (right) the batch correction, colored
    by batch and, below, by condition."""
    rows = [('Batch', b.batch)] + ([('Condition', condition)] if condition else [])
    ax = fig.subplots(len(rows), 2, squeeze=False)
    for i, (n, v) in enumerate(rows):
        for j, (q, t) in enumerate(((b.before, 'before'), (b.after, 'after the correction'))):
            pca(ax[i, j], q, 1, 2, groups=v, by=n, legend=j == 1)
            ax[i, j].set_title(f'{n}, {t}')


def batch_explained(fig, b):
    """Share of the variance between the samples that batch and condition explain."""
    ax = fig.subplots()
    e = b.info['explained']
    n = list(e[0])
    for j, (d, t, c) in enumerate(
        ((e[0], 'before', '#b8c4d0'), (e[1], 'after the correction', BLUE))
    ):
        v = [100 * d[w][0] for w in n]
        ax.barh([i + (j - 0.5) * 0.36 for i in range(len(n))], v, height=0.34, color=c, label=t)
        [
            ax.text(x, i + (j - 0.5) * 0.36, f' {x:.1f}%', va='center', fontsize=8)
            for i, x in enumerate(v)
        ]
    for i, w in enumerate(n):
        x = 100 * e[0][w][1]
        ax.plot(
            [x, x],
            [i - 0.42, i + 0.42],
            color='#444',
            ls=':',
            lw=1.4,
            label='expected by chance' if i == 0 else None,
        )
    ax.set_yticks(range(len(n)), n)
    ax.set_ylim(len(n) - 0.4, -0.6)
    ax.margins(x=0.15)
    ax.set_xlabel('variance explained, 500 most variable genes (%)')
    ax.legend(frameon=False, fontsize=8, loc='center left', bbox_to_anchor=(1, 0.5))


def pca_share(fig, q):
    """Variance per component and, on the right, what the metadata explain."""
    n = min(10, len(q.share))
    L = {}
    [L.setdefault(c, {}).update({i: (r, p)}) for c, i, t, r, p in q.links]
    ax = fig.subplots(1, 2 if L else 1, width_ratios=[1, 1.2] if L else None)
    a = ax[0] if L else ax
    a.bar(range(1, n + 1), 100 * q.share[:n], color=BLUE, width=0.7)
    a.plot(
        range(1, n + 1), 100 * np.cumsum(q.share[:n]), 'o-', color=GREY, ms=4, lw=1.2, label='sum'
    )
    a.set(
        title='Variance per component',
        xlabel='component',
        ylabel='% of the variance',
        xticks=range(1, n + 1),
        ylim=(0, 105),
    )
    a.legend(frameon=False)
    if L:
        from .heatmap import color_scale

        c = list(L)[:20]
        M = np.array([[L[k].get(i, (np.nan,))[0] for i in (1, 2, 3)] for k in c])
        b = ax[1]
        im = b.imshow(M, cmap=color_scale(), vmin=0, vmax=1, aspect='auto')
        b.set_xticks(range(3), ['PC1', 'PC2', 'PC3'])
        b.set_yticks(range(len(c)), [k[:30] for k in c])
        b.set_title('Share of a component explained by the metadata (R squared; p value)')
        fig.colorbar(im, ax=b, shrink=0.7)
        for r, k in enumerate(c):
            for i, (v, p) in L[k].items():
                b.text(
                    i - 1,
                    r,
                    f'{v:.2f}\np {p:.1g}',
                    ha='center',
                    va='center',
                    fontsize=7.5,
                    color='white' if v < 0.2 or v > 0.8 else 'black',
                )


def qc_bars(fig, q):
    """Library size, genes found and median correlation per sample; red: to check."""
    ax = fig.subplots(3, 1)
    T = q.table
    x = np.arange(len(q.cols))
    for a, k, t, w in zip(
        ax,
        ('Library_size', 'Genes_found', 'Median_correlation'),
        (
            'Library size (million reads)',
            'Genes found (count above 0)',
            'Median correlation with the other samples',
        ),
        ('low library size', 'few genes found', 'low correlation'),
    ):
        v = T[k] / (1e6 if k == 'Library_size' else 1)
        a.bar(x, v, color=[RED if w in f else BLUE for f in q.flags], width=0.8)
        a.set_title(t)
        m = np.median(v)
        a.axhline(m, color=GREY, lw=0.8, ls=':')
        _ticks(a, q.cols if a is ax[-1] else [''] * len(x))
        a.set_ylim((max(0, v.min() - 0.3 * np.ptp(v)) if k == 'Median_correlation' else 0), None)


# ------------------------------------------------ small pictures of the Input layout
def _card(fig, label):
    ax = fig.subplots()
    ax.set_xlabel(label, fontsize=8)
    ax.tick_params(labelsize=7)
    return ax


def card_bars(fig, v, label):
    ax = _card(fig, 'samples')
    ax.bar(range(1, len(v) + 1), v, color=BLUE, width=0.85)
    ax.set_ylabel(label, fontsize=8)


def card_hist(fig, X, label):
    x = np.asarray(X, float).ravel()
    x = x[~np.isnan(x)]
    ax = _card(fig, label)
    ax.hist(x, 40, (0, 1), color=BLUE)
    ax.set_yticks([])
    ax.spines['left'].set_visible(False)


def card_groups(fig, v):
    """Samples per condition."""
    u, n = np.unique([str(x) for x in v], return_counts=True)
    u, n = u[:8], n[:8]
    ax = _card(fig, 'samples')
    ax.barh(range(len(u)), n, color=[PAL[i % 7] for i in range(len(u))], height=0.65)
    ax.set_yticks(range(len(u)), [x[:14] for x in u])
    ax.invert_yaxis()
    ax.margins(x=0.18)
    for i, k in enumerate(n):
        ax.text(k, i, f' {k}', va='center', fontsize=7.5)


def card_share(fig, k, n):
    ax = fig.subplots()
    ax.pie(
        [k, n - k],
        colors=[BLUE, '#d9e2ec'],
        startangle=90,
        counterclock=False,
        wedgeprops=dict(width=0.38, edgecolor='w'),
    )
    ax.text(0, 0, f'{100 * k / max(1, n):.0f}%\nlinked', ha='center', va='center', fontsize=9)


def card_sources(fig, db):
    """Pathways per source (the text in parentheses at the end of the name)."""
    import re
    from collections import Counter

    c = Counter(
        (re.search(r'\(([^()]*)\)$', n) or [0, 'other'])[1].upper() for n in db.names
    ).most_common(6)[::-1]
    ax = _card(fig, 'pathways')
    ax.barh(
        [k.replace('-INFERRED', '')[:14] for k, _ in c], [v for _, v in c], color=BLUE, height=0.7
    )
    for i, (_, v) in enumerate(c):
        ax.text(v, i, f' {v:,}', va='center', fontsize=7.5)
    ax.margins(x=0.18)
