"""Row/column selection and clustered heatmap (view_heatmaps.m)."""

import numpy as np
from matplotlib.colors import ListedColormap
from scipy.cluster.hierarchy import dendrogram, linkage, optimal_leaf_ordering
from scipy.spatial.distance import pdist

LEVELS = 255


def color_scale():
    """The one color scale of all heatmaps: 255 levels from blue (low) through
    white (middle) to red (high).  The same colors as po_colors.m."""
    t = np.arange(LEVELS) / (LEVELS - 1)
    up, down = np.minimum(1, 2 * t), np.minimum(1, 2 - 2 * t)
    return ListedColormap(
        np.column_stack([up, np.minimum(up, down), down]), name='blue_white_red_255'
    )


def select_rows(act, con, use_act=True, use_con=True, mode='all', percent=10, chosen=None):
    """Indices into two stacked matrices: [activity; consistency] for pathways,
    [up/down probability; expression] for genes.

    mode 'variable' keeps the top `percent` % most variable rows of each
    metric.  (The original script mixes the two index ranges when both boxes
    are ticked, so it showed the wrong rows.)
    """
    n = len(act if act is not None else con)
    out = []
    for use, X, off in ((use_act, act, 0), (use_con, con, n)):
        if not use or X is None:
            continue
        if mode == 'variable':
            if not 0 <= percent <= 100:
                raise ValueError('Percent must be between 0 and 100.')
            v = X.var(1, ddof=1) if X.shape[1] > 1 else np.zeros(n)
            ok = np.where(~np.isnan(v))[0]
            i = ok[np.argsort(-v[ok], kind='stable')][
                : int(np.floor(percent * len(ok) / 100 + 0.5))
            ]
        elif mode == 'selected' and chosen is not None and len(chosen):
            i = np.asarray(chosen, int)
        else:
            i = np.arange(n)
        out.append(i[~np.isnan(X[i]).any(1)] + off)
    return np.concatenate(out).astype(int) if out else np.array([], int)


def _tree(X):
    """Clustering tree (Euclidean distance, average linkage) and row order."""
    if len(X) < 3:
        return None, np.arange(len(X))
    D = pdist(X)
    # clustergram defaults: Euclidean, average
    Z = linkage(D, 'average')
    if len(X) <= 600:
        Z = optimal_leaf_ordering(Z, D)
    d = dendrogram(Z, no_plot=True)
    return d, np.array(d['leaves'])


def short(name, n):
    """Name shortened to n characters; the source in parentheses at the end is kept."""
    name = str(name)
    if len(name) <= n:
        return name
    i = name.rfind('(')
    tail = name[i:] if i > 0 and name[-1] == ')' and len(name) - i < 20 else ''
    return name[: max(1, n - len(tail) - 3)] + '...' + tail


def draw(
    fig,
    X,
    rows,
    cols,
    cluster=True,
    standardize=False,
    classes=None,
    title='Pathway heatmap',
    limits=None,
    what=None,
):
    """Draw on a matplotlib figure. Returns (axes, ordered matrix, row order, column order)."""
    X = np.asarray(X, float)
    fig.clear()
    M = X
    if standardize and X.shape[1] > 1:
        s = X.std(1, ddof=1, keepdims=True)
        M = np.where(s > 0, (X - X.mean(1, keepdims=True)) / np.where(s > 0, s, 1), 0)
    # clustered on the values shown
    dr, ro = _tree(M) if cluster else (None, np.arange(len(M)))
    dc, co = _tree(M.T) if cluster else (None, np.arange(M.shape[1]))
    M = M[ro][:, co]
    vmin, vmax = (
        (-3, 3)
        if standardize
        else (0, 1) if np.nanmax(X) <= 1 else tuple(np.nanpercentile(X, [1, 99]))
    )
    if limits:
        vmin, vmax = limits if limits[1] > limits[0] else (limits[0] - 0.5, limits[0] + 0.5)
    cm = color_scale()
    what = what or ('z-score' if standardize else 'score' if np.nanmax(X) <= 1 else 'expression')
    fw, fh = fig.get_figwidth(), fig.get_figheight()
    long = lambda v: max((len(str(i)) for i in v), default=0)
    # font sizes that fit the height of a row and the width of a column; no names if they
    # would be too small to read
    wide = min(9, 0.7 * fw * 72 / max(X.shape[1], 1) * 0.85)
    high = 0.78 - min(0.3, long(cols) * wide * 0.58 / 72 / fh) * (wide >= 3.2)
    fr = min(9, high * fh * 72 / max(len(X), 1) * 0.92)
    sr = fr >= 3.2
    rows = [short(r, int(0.43 * fw * 72 / (max(fr, 1) * 0.53))) for r in rows] if sr else list(rows)
    right = min(0.45, long(rows) * fr * 0.53 / 72 / fw + 0.02) if sr else 0.03
    fc = min(9, (0.83 - right) * fw * 72 / max(X.shape[1], 1) * 0.85)
    sc = fc >= 3.2
    bottom = min(0.3, long(cols) * fc * 0.58 / 72 / fh + 0.02) if sc else 0.05
    L, B, W, H = 0.13, bottom, 0.87 - right - 0.02, 0.80 - bottom
    x0 = L + 0.02
    ax = fig.add_axes([x0, B, W - 0.02, H])
    im = ax.pcolormesh(
        np.arange(M.shape[1] + 1),
        np.arange(M.shape[0] + 1),
        M,
        cmap=cm,
        vmin=vmin,
        vmax=vmax,
        rasterized=True,
    )
    ax.invert_yaxis()
    y_names = y_title = 0.965
    if classes is not None:
        u = sorted(set(classes))
        # classes: not blue or red, which mean low and high
        tab = ['#228833', '#ddaa33', '#aa3377', '#777777', '#44bb99', '#8c564b', '#bbbbbb']
        ab = fig.add_axes([x0, B + H + 0.005, W - 0.02, 0.018])
        for j, k in enumerate(co):
            ab.axvspan(j, j + 1, color=tab[u.index(classes[k]) % 7], lw=0)
        ab.set_xlim(0, len(co))
        ab.axis('off')
        # names side by side; the title moves up if both do not fit on one line
        wide = [max(0.13, (len(str(c)) + 4) * 9 * 0.56 / 72 / fw) for c in u]
        small = min(1, (0.985 - x0) / sum(wide))
        if x0 + sum(wide) * small + len(title) * 10 * 0.56 / 72 / fw > 0.985:
            y_names, y_title = 0.95, 0.984
        for k, c in enumerate(u):
            fig.text(
                x0 + sum(wide[:k]) * small,
                y_names,
                '■ ' + str(c),
                color=tab[k % 7],
                fontsize=9 * small,
                va='center',
            )
    top = B + H + (0.03 if classes is not None else 0.008)
    if dc:
        a = fig.add_axes([x0, top, W - 0.02, 0.09])
        for i, d in zip(dc['icoord'], dc['dcoord']):
            a.plot(np.array(i) / 10, d, color='#555555', lw=0.7)
        a.set_xlim(0, len(co))
        a.axis('off')
    if dr:
        a = fig.add_axes([0.02, B, L - 0.005, H])
        for i, d in zip(dr['icoord'], dr['dcoord']):
            a.plot(d, np.array(i) / 10, color='#555555', lw=0.7)
        a.set_ylim(len(ro), 0)
        a.invert_xaxis()
        a.axis('off')
    ax.yaxis.tick_right()
    ax.tick_params(length=0)
    ax.set_yticks(
        np.arange(len(ro)) + 0.5 if sr else [], [rows[i] for i in ro] if sr else [], fontsize=fr
    )
    ax.set_xticks(
        np.arange(len(co)) + 0.5 if sc else [],
        [cols[i] for i in co] if sc else [],
        rotation=90,
        fontsize=fc,
    )
    cb = fig.colorbar(
        im,
        cax=fig.add_axes([0.025, 0.87, 0.105, 0.022]),
        orientation='horizontal',
        ticks=[vmin, (vmin + vmax) / 2, vmax],
    )
    cb.ax.set_xticklabels([f'{v:.3g}' for v in (vmin, (vmin + vmax) / 2, vmax)])
    cb.ax.tick_params(labelsize=7, length=2)
    fig.text(0.0775, 0.9, f'{what}\nlow to high', fontsize=8, ha='center', va='bottom')
    fig.text(0.985, y_title, title, fontsize=10, ha='right', va='center')
    ax.format_coord = lambda x, y: (
        f'{rows[ro[int(y)]]} | {cols[co[int(x)]]} | {X[ro[int(y)], co[int(x)]]:.3f}'
        if 0 <= x < len(co) and 0 <= y < len(ro)
        else ''
    )
    return ax, M, ro, co
