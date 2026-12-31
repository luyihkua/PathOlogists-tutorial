"""Pictures as files: PNG, 300 dots per inch.

Fonts, lines, symbols, ticks and margins follow the size of the picture. A picture is
drawn once at a size where its fonts and lines fit (about 8 x 7 inches) and the result is
scaled as a whole to the size that is saved, so a figure of 7 inches and one of 14 inches
look the same, with fonts and lines twice as large in the second. The pictures in the
window do the same when the window is resized (fit_screen).
"""

import matplotlib
import numpy as np

DPI = 300
matplotlib.rcParams.update({
    'font.size': 8.5,
    'figure.titlesize': 10,
    'axes.titlesize': 9,
    'axes.spines.top': False,
    'axes.spines.right': False,
    'savefig.dpi': DPI,
    'savefig.format': 'png',
})
# square inches at which font sizes and line widths are as written in the code
AREA = 8 * 7
# in the window the smallest fonts (7) are 2 points larger than in the saved files, all
# others more
SCREEN = (7 + 2) / 7


def scale(width, height):
    """How much larger than written fonts and lines are in a picture of this size (inch)."""
    return float(np.sqrt(width * height / AREA))


def save(path, draw, size, width=None):
    """draw(fig) into a new figure and save it. size: usual width and height in inches;
    width: another width, the height follows."""
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    w, h = size
    if width:
        w, h = float(width), h * float(width) / w
    k = scale(w, h)
    fig = Figure(figsize=(w / k, h / k), facecolor='w')
    FigureCanvasAgg(fig)
    r = draw(fig)
    fig.savefig(path, format='png', dpi=DPI * k, pil_kwargs={'dpi': (DPI, DPI)})
    return r


def fit_screen(fig, width, height, ratio=1.0, low=0.85, high=1.6):
    """Adjust fonts and lines of a picture in the window to its size in pixels."""
    d = 100 * SCREEN * min(high, max(low, scale(width / 100, height / 100)))
    if abs(d - getattr(fig, '_original_dpi', 100)) > 0.5:
        fig._original_dpi = d
        fig._set_dpi(d * ratio, forward=False)
