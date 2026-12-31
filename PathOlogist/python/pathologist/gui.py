"""PathOlogist window in three layouts: Input, Gene analysis, Pathway analysis.

Each layout has its own sections (pages).  All results stay in memory
(session.py).  Every section has its own "Save" box: files are written only from
there, and only for the results ticked in it (session.SECTIONS).  The window of the
original program that a page replaces is named in the class docstring.
"""

import logging
import sys
import traceback
from pathlib import Path

import matplotlib
import numpy as np
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg, NavigationToolbar2QT
from matplotlib.figure import Figure
from PySide6 import QtCore, QtGui, QtWidgets as W

from . import (
    __version__,
    analysis,
    annotation,
    batch,
    data,
    exclude,
    explain,
    figures,
    gamma2,
    gsea,
    heatmap,
    limma,
    network,
    normalize,
    parallel,
    plots,
    project,
    qc,
    runtime,
    versions,
)
from .session import COLUMNS, DEFAULT_SEED, HEADERS, Session, set_seed

logging.getLogger('matplotlib').setLevel(logging.ERROR)
STYLE = """
* { color:#1f2933; } QMainWindow, QWidget#page { background:#f4f6f8; } QComboBox, QSpinBox, QDoubleSpinBox { min-height:28px; } QWidget#side { background:#243b53; }
QWidget#top { background:#1b2f45; } QPushButton#lay { background:#1b2f45; color:#d9e2ec; border:none; border-radius:0; padding:15px 40px; font-size:13.5pt; font-weight:600; } QPushButton#lay:hover { background:#2a4564; } QPushButton#lay:checked { background:#2f6db5; color:white; }
QFrame#card { background:white; border:1px solid #d5dce3; border-radius:8px; } QLabel#ct { font-size:13pt; font-weight:600; color:#334e68; } QLabel#st { color:#52606d; } QLabel#st[on="1"] { color:#1a7f37; font-weight:600; }
QListWidget#steps { background:#243b53; border:none; outline:0; font-size:12.5pt; } QListWidget#steps::item { color:#d9e2ec; padding:13px 14px; border:none; } QListWidget#steps::item:selected { background:#2f6db5; color:white; }
QLabel#brand { color:white; font-size:17pt; font-weight:600; padding:14px 12px 2px 12px; } QLabel#sub { color:#9fb3c8; padding:0 12px 12px 12px; } QLabel#head { font-size:16pt; font-weight:600; } QLabel#hint { color:#52606d; } QLabel#msg { color:#b42318; } QLabel#msg[good="true"] { color:#1a7f37; }
QGroupBox { background:white; border:1px solid #d5dce3; border-radius:6px; margin-top:22px; padding:9px 9px 7px 9px; } QGroupBox::title { subcontrol-origin:margin; left:4px; top:0; color:#334e68; font-weight:600; }
QPushButton { background:white; border:1px solid #9fb3c8; border-radius:4px; padding:6px 12px; } QPushButton:hover { background:#e6f0fa; border-color:#2f6db5; } QPushButton:disabled { color:#9aa5b1; background:#eef1f4; border-color:#d5dbe1; }
QPushButton#go { background:#2f6db5; color:white; border-color:#2f6db5; font-weight:600; padding:9px 16px; } QPushButton#go:hover { background:#255a97; } QPushButton#go:disabled { background:#a9bfd6; border-color:#a9bfd6; color:white; }
QListView, QTableView, QLineEdit { background:white; border:1px solid #bcccdc; border-radius:3px; selection-background-color:#2f6db5; selection-color:white; } QLineEdit { padding:3px 5px; }
QTabWidget::pane { border:1px solid #d5dce3; background:white; } QHeaderView::section { background:#eef2f6; border:none; border-right:1px solid #d5dce3; padding:4px; } QStatusBar { background:#e4e9ee; } QFrame#work { background:white; border-top:1px solid #d5dce3; }
QPushButton#lv { border-radius:0; padding:5px 16px; } QPushButton#lv:checked { background:#2f6db5; color:white; border-color:#2f6db5; font-weight:600; }
QPushButton#file { background:#2a4564; color:white; border:1px solid #52708f; border-radius:4px; padding:7px 14px; } QPushButton#file:hover { background:#2f6db5; } QScrollArea { border:none; background:#f4f6f8; } QWidget#left { background:#f4f6f8; } QTabBar::tab { padding:7px 14px; } QCheckBox::indicator { width:16px; height:16px; }
"""


class Cancelled(Exception):
    pass


class Task(QtCore.QThread):
    step = QtCore.Signal(float, str)

    def __init__(self, fn):
        super().__init__()
        self.fn, self.stop, self.result, self.error = fn, False, None, None

    def progress(self, v, msg=''):
        self.step.emit(float(v), msg)
        return not self.stop

    def run(self):
        try:
            self.result = self.fn(self.progress)
        except Exception as e:
            self.error = e


class Picture(FigureCanvasQTAgg):
    """Takes the space that is left; asks for little itself."""

    def sizeHint(self):
        return QtCore.QSize(160, 90)


class Canvas(Picture):
    """Fonts and lines follow the size of the picture when the window is resized."""

    def resizeEvent(self, e):
        figures.fit_screen(
            self.figure, e.size().width(), e.size().height(), self.device_pixel_ratio
        )
        super().resizeEvent(e)


class Bar(NavigationToolbar2QT):
    """The toolbar above a plot. Its save button writes a PNG file with 300 dots per inch."""

    def save_figure(self, *a):
        f = W.QFileDialog.getSaveFileName(
            self, 'Save this picture (PNG, 300 dpi)', 'picture.png', 'PNG picture (*.png)'
        )[0]
        if f:
            f = Path(f)
            f = f if f.suffix.lower() == '.png' else f.with_name(f.name + '.png')
            self.canvas.figure.savefig(f, format='png', dpi=figures.DPI)
            self.canvas.draw_idle()
        return f or None


class Work(W.QFrame):
    """What the program is doing: the step, its settings, how far it is and how long it takes.
    It stays below the page and shows the last step until the next one starts."""

    COLORS = {
        'Ready': '#52606d',
        'Running': '#b45309',
        'Finished': '#1a7f37',
        'Cancelled': '#52606d',
        'Not finished': '#b42318',
    }

    def __init__(self):
        super().__init__()
        self.setObjectName('work')
        h = W.QHBoxLayout(self)
        h.setContentsMargins(18, 6, 18, 6)
        h.setSpacing(14)
        self.state = W.QLabel()
        self.state.setFixedWidth(110)
        h.addWidget(self.state)
        v = W.QVBoxLayout()
        v.setSpacing(1)
        self.name, self.info = W.QLabel(), W.QLabel()
        self.name.setObjectName('ct')
        self.info.setObjectName('hint')
        self.info.setWordWrap(True)
        self.info.setMaximumHeight(44)
        for q in (self.name, self.info):
            q.setSizePolicy(W.QSizePolicy.Ignored, W.QSizePolicy.Preferred)
            v.addWidget(q)
        h.addLayout(v, 1)
        self.bar = W.QProgressBar()
        self.bar.setFixedWidth(230)
        self.bar.setRange(0, 1000)
        h.addWidget(self.bar)
        self.time = W.QLabel()
        self.time.setFixedWidth(120)
        h.addWidget(self.time)
        self.stop = W.QPushButton('Cancel')
        h.addWidget(self.stop)
        self.setFixedHeight(78)
        self.clock = QtCore.QTimer(self)
        self.clock.setInterval(200)
        self.clock.timeout.connect(self.tick)
        self.watch = QtCore.QElapsedTimer()
        self.set_state('Ready')
        self.name.setText('No step is running')
        self.info.setText('Press a button to start. The step and its settings are shown here.')
        self.bar.hide()
        self.stop.hide()

    def set_state(self, t):
        self.now = t
        self.state.setText(t)
        self.state.setStyleSheet(f'color:{self.COLORS[t]}; font-weight:600; font-size:13pt')

    def start(self, name, info=''):
        self.set_state('Running')
        self.name.setText(name)
        self.info.setText(info)
        self.info.setToolTip(info)
        self.bar.setRange(0, 0)
        self.bar.show()
        self.restart()

    def restart(self, more=''):
        """Count the time from here: a file was chosen, now the work begins."""
        if self.now != 'Running':
            return
        if more:
            t = self.info.text()
            self.info.setText(more + (f'; {t}' if t else ''))
            self.info.setToolTip(self.info.text())
        self.watch.start()
        self.clock.start()
        self.tick()
        W.QApplication.processEvents(QtCore.QEventLoop.ExcludeUserInputEvents)

    def tick(self):
        s = self.watch.elapsed() / 1000
        self.time.setText(f'{s:.1f} s' if s < 60 else f'{int(s // 60)} min {int(s % 60)} s')

    def step(self, v):
        self.bar.setRange(0, 1000)
        self.bar.setValue(int(1000 * v))

    def finish(self, state):
        self.clock.stop()
        self.tick()
        self.set_state(state)
        self.bar.hide()
        self.stop.hide()


class Plot(W.QWidget):
    """Matplotlib canvas with zoom/save toolbar; redraws itself when resized."""

    def __init__(self, bar=True):
        super().__init__()
        self.fig = Figure(facecolor='w', dpi=100 * figures.SCREEN)
        self.cv = (Canvas if bar else Picture)(self.fig)
        l = W.QVBoxLayout(self)
        l.setContentsMargins(4, 4, 4, 4)
        self.top = W.QHBoxLayout()
        if bar:
            self.top.addWidget(Bar(self.cv, self))
            l.addLayout(self.top)
        l.addWidget(self.cv, 1)

    def show_plot(self, fn, *a, tight=True):
        self.fig.clear()
        self.fig.set_layout_engine('constrained' if tight else 'none')
        fn(self.fig, *a)
        self.cv.draw_idle()


class Matrix(QtCore.QAbstractTableModel):
    """Read-only table over an array (fast for any size)."""

    def __init__(self, X, rows, cols):
        super().__init__()
        self.X, self.r, self.c = X, rows, cols

    def rowCount(self, p=None):
        return len(self.r)

    def columnCount(self, p=None):
        return len(self.c)

    def data(self, i, role):
        if role in (QtCore.Qt.DisplayRole, QtCore.Qt.ToolTipRole):
            v = self.X[i.row()][i.column()]
            if isinstance(v, (float, np.floating)):
                return 'NA' if v != v else f'{v:.4g}'
            return str(v)

    def headerData(self, k, o, role):
        if role == QtCore.Qt.DisplayRole:
            return str(self.c[k] if o == QtCore.Qt.Horizontal else self.r[k])


def table():
    t = W.QTableView()
    t.verticalHeader().setDefaultSectionSize(26)
    t.setSelectionBehavior(W.QAbstractItemView.SelectRows)
    return t


# columns with long texts
WIDEST = dict(Pathway_name=250, Pathway_category=140, gene_description=150, Chr=52)


def fill_table(t, head, rows):
    """A result table as in its file; long texts get a limited width and are shown in full
    under the mouse."""
    t.setModel(Matrix(rows, range(1, len(rows) + 1), head) if rows else None)
    t.verticalHeader().setFixedWidth(56)
    t.resizeColumnsToContents()
    for i, h in enumerate(head if rows else ()):
        if h in WIDEST:
            t.setColumnWidth(i, min(t.columnWidth(i), WIDEST[h]))


class List(W.QListWidget):
    """Takes the space that is left; asks for five lines itself."""

    def sizeHint(self):
        return QtCore.QSize(120, 112)


class PickList(W.QWidget):
    """List with search box, 'select all' and a count (selectpw_gui, selectsample_gui, view_pws)."""

    changed = QtCore.Signal()

    def __init__(self, multi=True, search=True):
        super().__init__()
        l = W.QVBoxLayout(self)
        l.setContentsMargins(0, 0, 0, 0)
        l.setSpacing(4)
        self.short = False
        self.box = W.QLineEdit()
        self.box.setPlaceholderText('Search')
        self.box.setClearButtonEnabled(True)
        self.box.setVisible(search)
        self.v = List()
        self.v.setUniformItemSizes(True)
        self.v.setSelectionMode(
            W.QAbstractItemView.ExtendedSelection if multi else W.QAbstractItemView.SingleSelection
        )
        self.n = W.QLabel()
        self.n.setObjectName('hint')
        l.addWidget(self.box)
        l.addWidget(self.v, 1)
        h = W.QHBoxLayout()
        h.addWidget(self.n, 1)
        l.addLayout(h)
        if multi:
            self.short = not search
            for t, f in (
                ('All' if self.short else 'All shown', self.all),
                ('None', self.v.clearSelection),
            ):
                b = W.QPushButton(t)
                b.setStyleSheet('padding:2px 8px')
                b.clicked.connect(f)
                h.addWidget(b)
        self.box.textChanged.connect(self.filter)
        self.v.itemSelectionChanged.connect(self.count)

    def set(self, items, chosen=()):
        self.v.blockSignals(True)
        self.v.clear()
        self.v.addItems([str(i) for i in items])
        self.pick(chosen)
        self.v.blockSignals(False)
        self.filter(self.box.text())
        self.count()

    def pick(self, idx):
        m = self.v.model()
        s = QtCore.QItemSelection()
        idx = sorted(i for i in idx if 0 <= i < self.v.count())
        k = 0
        while k < len(idx):
            j = k
            while j + 1 < len(idx) and idx[j + 1] == idx[j] + 1:
                j += 1
            s.select(m.index(idx[k], 0), m.index(idx[j], 0))
            k = j + 1
        self.v.selectionModel().select(s, QtCore.QItemSelectionModel.ClearAndSelect)
        if idx:
            self.v.scrollToItem(self.v.item(idx[0]))

    def filter(self, t):
        w = t.lower().split()
        for i in range(self.v.count()):
            self.v.setRowHidden(i, not all(x in self.v.item(i).text().lower() for x in w))

    def all(self):
        self.pick([i for i in range(self.v.count()) if not self.v.isRowHidden(i)])

    def chosen(self):
        return sorted(i.row() for i in self.v.selectedIndexes())

    def count(self):
        a, b = len(self.v.selectedIndexes()), self.v.count()
        self.n.setText(f'{a} of {b}' + ('' if self.short else ' selected'))
        self.changed.emit()


# ------------------------------------------------------------------- pages
class Scroll(W.QScrollArea):
    """The controls of a page; a scroll bar appears only if they do not fit."""

    def __init__(self):
        super().__init__()
        self.setWidgetResizable(True)
        self.setHorizontalScrollBarPolicy(QtCore.Qt.ScrollBarAlwaysOff)

    def resizeEvent(self, e):
        super().resizeEvent(e)
        self.fit()

    def showEvent(self, e):
        super().showEvent(e)
        self.fit()

    def setWidget(self, w):
        super().setWidget(w)
        w.installEventFilter(self)

    def eventFilter(self, w, e):
        if e.type() == QtCore.QEvent.LayoutRequest:
            QtCore.QTimer.singleShot(0, self, self.fit)
        return super().eventFilter(w, e)

    def fit(self):
        w = self.widget().minimumSizeHint().width() + self.verticalScrollBar().sizeHint().width()
        if self.minimumWidth() != w:
            self.setMinimumWidth(w)


class Page(W.QWidget):
    title = hint = section = ''
    lv = 'pathway'
    wide = False

    def __init__(self, win):
        super().__init__()
        self.setObjectName('page')
        self.win, self.s = win, win.s
        o = W.QVBoxLayout(self)
        o.setContentsMargins(18, 12, 18, 10)
        h = W.QLabel(self.title)
        h.setObjectName('head')
        o.addWidget(h)
        t = W.QLabel(self.hint)
        t.setObjectName('hint')
        t.setWordWrap(True)
        o.addWidget(t)
        self.save = None
        self.msg = W.QLabel()
        self.msg.setObjectName('msg')
        self.msg.setWordWrap(True)
        left = W.QWidget()
        left.setObjectName('left')
        self.left = W.QVBoxLayout(left)
        self.left.setContentsMargins(0, 0, 0 if self.wide else 8, 0)
        # on a small screen the controls can be scrolled
        area = Scroll()
        area.setWidget(left)
        if self.wide:
            o.addWidget(area, 1)
            self.build()
            self.left = o
            o.addWidget(self.msg)
            self.save_box(True)
            return
        sp = W.QSplitter()
        o.addWidget(sp, 1)
        self.right = W.QTabWidget()
        # the save box stays visible below the controls
        q = W.QWidget()
        side = W.QVBoxLayout(q)
        side.setContentsMargins(0, 0, 0, 0)
        side.addWidget(area, 1)
        sp.addWidget(q)
        sp.addWidget(self.right)
        sp.setSizes([500, 1060])
        sp.setStretchFactor(1, 1)
        sp.setChildrenCollapsible(False)
        self.build()
        self.left = side
        self.left.addWidget(self.msg)
        self.save_box()

    def build(self): ...

    def enter(self):
        """Called whenever the page is opened."""

    def group(self, title, stretch=0):
        g = W.QGroupBox(title)
        l = W.QVBoxLayout(g)
        l.setSpacing(6)
        self.left.addWidget(g, stretch)
        return l

    def button(self, lay, text, fn, go=False, tip='', work=None):
        """work: show the step, its settings and its time below the page."""
        b = W.QPushButton(text)
        b.setToolTip('\n'.join(filter(None, (tip, runtime.tip(text)))))
        if work is None:
            work = go or text in runtime.TIMES
        b.clicked.connect(
            lambda: self.safe(fn, f'{self.title}: {text.strip(".")}' if work else None)
        )
        if go:
            b.setObjectName('go')
        lay.addWidget(b)
        return b

    def row(self, lay, *w):
        h = W.QHBoxLayout()
        for x in w:
            h.addWidget(W.QLabel(x) if isinstance(x, str) else x, 0 if isinstance(x, str) else 1)
        lay.addLayout(h)

    def say(self, text='', good=False):
        self.msg.setText(text)
        self.msg.setProperty('good', 'true' if good else 'false')
        self.msg.style().unpolish(self.msg)
        self.msg.style().polish(self.msg)

    def settings(self):
        """The data and settings of the step in words, shown while it runs."""
        return ()

    def size(self, genes=None):
        s = self.s
        if s.Y is None and s.U is None:
            return ''
        n = len(s.rows) if genes is None else genes
        return f'{n:,} genes x {len(s.cols)} samples'

    def versus(self):
        a, b = (' + '.join(self.classes[j] for j in q.chosen()) for q in (self.g1, self.g2))
        n = lambda q: sum(c in {self.classes[j] for j in q.chosen()} for c in self.s.S['Class'])
        return f'{a or "(none)"} (n={n(self.g1)}) against {b or "(none)"} (n={n(self.g2)})'

    def safe(self, fn, work=None):
        self.say()
        w = self.win.work
        if work:
            w.start(work, '; '.join(filter(None, self.settings() or ())))
        state = 'Not finished'
        try:
            fn()
            state = 'Finished'
        except Cancelled:
            state = 'Cancelled'
            self.say('Cancelled.')
        except (ValueError, OSError, KeyError) as e:
            self.say(str(e).strip("'"))
        except Exception as e:
            traceback.print_exc()
            self.say(f'{type(e).__name__}: {e}')
        finally:
            if work:
                w.finish(state)

    def ask_file(self, title, filt='Text files (*.txt *.tsv);;All files (*)'):
        f = W.QFileDialog.getOpenFileName(self, title, '', filt)[0]
        if not f:
            raise Cancelled
        self.win.work.restart(f'File: {Path(f).name}')
        return f

    def spin(self, v, lo, hi, step=1, dec=0, tip=''):
        q = W.QDoubleSpinBox() if dec else W.QSpinBox()
        if dec:
            q.setDecimals(dec)
        q.setRange(lo, hi)
        q.setSingleStep(step)
        q.setValue(v)
        q.setToolTip(tip)
        return q

    def save_box(self, flat=False):
        """ "Save" group of this section: only its own results, only what is ticked."""
        if not self.section:
            return
        self.save = W.QGroupBox('Save the results of this section')
        l = (W.QHBoxLayout if flat else W.QVBoxLayout)(self.save)
        l.setSpacing(6)
        self.sl = W.QTableWidget(0, 2)
        self.sl.setHorizontalHeaderLabels(['Result', 'File name'])
        self.sl.verticalHeader().hide()
        self.sl.verticalHeader().setDefaultSectionSize(26)
        self.sl.horizontalHeader().setSectionResizeMode(W.QHeaderView.Stretch)
        self.sl.setSelectionMode(W.QAbstractItemView.SingleSelection)
        self.sl.setEditTriggers(W.QAbstractItemView.AllEditTriggers)
        self.sl.setFixedHeight(112)
        self.sl.itemChanged.connect(self.renamed)
        self.typed = {}
        l.addWidget(self.sl, 1)
        if flat:
            q = W.QVBoxLayout()
            l.addLayout(q, 1)
            l = q
        q = W.QHBoxLayout()
        q.addWidget(W.QLabel('Folder'))
        self.fd = W.QLineEdit()
        self.fd.setPlaceholderText('where the files are written')
        q.addWidget(self.fd, 1)
        b = W.QPushButton('Choose...')
        b.clicked.connect(lambda: self.safe(self.choose_folder))
        q.addWidget(b)
        l.addLayout(q)
        self.pic_width = W.QDoubleSpinBox()
        self.pic_width.setRange(0, 40)
        self.pic_width.setDecimals(1)
        self.pic_width.setSpecialValueText('usual size')
        self.pic_width.setSuffix(' inch wide')
        self.pic_width.setToolTip(
            'Size of the saved pictures (PNG, 300 dpi). Fonts and lines are scaled with the'
            ' picture.\nUsual size: 8 to 13 inches. One journal page: about 7 inches.'
        )
        self.pic_width.valueChanged.connect(lambda v: setattr(self.s, 'figure_width', v or None))
        self.pic_label = W.QLabel('Pictures')
        self.sb = W.QPushButton('Save ticked results')
        self.sb.setToolTip(
            'Tables are tab-delimited text files (.txt), pictures are PNG files with 300 dpi.'
        )
        self.sb.clicked.connect(lambda: self.safe(self.write, f'{self.title}: Save results'))
        q = W.QHBoxLayout()
        for x, n in ((self.sb, 1), (self.pic_label, 0), (self.pic_width, 1)):
            q.addWidget(x, n)
        l.addLayout(q)
        self.left.addWidget(self.save)
        self.shown = None
        self.fill_save()

    def fill_save(self):
        if self.save is None:
            return
        s = self.s
        have = s.section(self.section)
        now = [(k, t, k in s.unsaved | s.quiet, s.file_name(k)) for k, t in have.items()]
        if now != self.shown:
            off = {k for i, k in enumerate(self.keys) if not self.ticked(i)} if self.shown else set()
            self.shown, self.keys = now, list(have)
            self.sl.blockSignals(True)
            self.sl.setRowCount(len(now))
            for i, (k, t, new, usual) in enumerate(now):
                q = W.QTableWidgetItem(t + ('' if new else '   (saved)'))
                q.setFlags(QtCore.Qt.ItemIsEnabled | QtCore.Qt.ItemIsUserCheckable)
                q.setCheckState(QtCore.Qt.Unchecked if k in off else QtCore.Qt.Checked)
                q.setToolTip(t)
                self.sl.setItem(i, 0, q)
                old, name = self.typed.get(k, (usual, usual))
                q = W.QTableWidgetItem((name if old == usual else usual).split('/')[-1])
                q.setToolTip(
                    'Click to enter another name. Tables end in .txt, pictures in .png.'
                    if '/' not in usual
                    else 'Name of the folder and its files, in the folder single_pathways.'
                )
                self.sl.setItem(i, 1, q)
            self.sl.blockSignals(False)
        self.fd.setText(self.win.folder)
        self.sb.setEnabled(bool(now))
        self.pic_width.blockSignals(True)
        self.pic_width.setValue(s.figure_width or 0)
        self.pic_width.blockSignals(False)
        for x in (self.pic_width, self.pic_label):
            x.setVisible(any(s.has_picture(k) for k in have))

    def ticked(self, i):
        return self.sl.item(i, 0).checkState() == QtCore.Qt.Checked

    def renamed(self, q):
        """A file name was typed: complete it, or go back to the former one."""
        if q.column() != 1:
            return
        k = self.keys[q.row()]
        usual = self.s.file_name(k)
        try:
            n = self.s.target(k, q.text())
            self.typed[k] = usual, n
            self.say()
        except ValueError as e:
            n = self.typed.get(k, (usual, usual))[1]
            self.say(str(e))
        self.sl.blockSignals(True)
        q.setText(n.split('/')[-1])
        self.sl.blockSignals(False)

    def choose_folder(self):
        d = W.QFileDialog.getExistingDirectory(
            self, 'Folder for the saved results', self.fd.text() or self.win.folder
        )
        if not d:
            raise Cancelled
        self.win.folder = d
        self.fd.setText(d)

    def write(self):
        k = [x for i, x in enumerate(self.keys) if self.ticked(i)]
        if not k:
            raise ValueError('Tick at least one result.')
        names = {x: self.sl.item(i, 1).text() for i, x in enumerate(self.keys) if x in k}
        to = self.s.targets(k, names)
        if not self.fd.text().strip():
            self.choose_folder()
        d = Path(self.fd.text().strip()).expanduser()
        there = [n for n in to.values() if (d / n).exists()]
        if there and (
            W.QMessageBox.question(
                self,
                'Replace files?',
                f'{len(there)} file(s) are already in {d}:\n'
                + '\n'.join(there[:10])
                + ('\n...' if len(there) > 10 else '')
                + '\n\nReplace them?',
                W.QMessageBox.Yes | W.QMessageBox.Cancel,
                W.QMessageBox.Cancel,
            )
            != W.QMessageBox.Yes
        ):
            raise Cancelled
        self.win.folder = str(d)
        self.win.work.restart(f'{len(k)} result(s) to {d}')
        f = self.s.save(k, d, names)
        self.win.refresh()
        self.say(f'{len(f)} files saved in {d}: ' + ', '.join(x.name for x in f) + '.', True)

    def rows_of(self, names):
        """List entries: pathway names, or 'SYMBOL (row name)' for genes."""
        return (
            names
            if self.lv == 'pathway'
            else [self.s.gene_label(i) for i in self.s.gene_rows()]
        )


class Card(W.QFrame):
    """One kind of input: title, what it is, buttons, state and a small picture."""

    def __init__(self, title, text):
        super().__init__()
        self.setObjectName('card')
        o = W.QHBoxLayout(self)
        o.setContentsMargins(14, 10, 10, 10)
        self.l = W.QVBoxLayout()
        self.l.setSpacing(5)
        o.addLayout(self.l, 11)
        t = W.QLabel(title)
        t.setObjectName('ct')
        self.l.addWidget(t)
        q = W.QLabel(text)
        q.setObjectName('hint')
        q.setWordWrap(True)
        self.l.addWidget(q)
        self.st = W.QLabel('Not loaded')
        self.st.setObjectName('st')
        self.st.setWordWrap(True)
        self.p = Plot(False)
        self.p.setMinimumWidth(180)
        o.addWidget(self.p, 10)

    def end(self):
        self.l.addStretch(1)
        self.l.addWidget(self.st)

    def show_state(self, text, on, fn=None, *a):
        self.st.setText(text)
        self.st.setProperty('on', '1' if on else '0')
        self.st.style().unpolish(self.st)
        self.st.style().polish(self.st)
        if fn:
            self.p.show_plot(fn, *a)
        else:
            self.p.fig.clear()
            self.p.cv.draw_idle()


class InputPage(Page):
    """Input layout. Replaces start_gui and the load buttons and chipMenu of loaddata_gui."""

    title = 'Data files'
    section = 'files'
    wide = True
    hint = (
        'Start with a raw count matrix and the metadata of the samples (in any order). The other'
        ' files are optional: saved up/down values or pathway scores let you continue an earlier'
        ' analysis; your own annotation replaces or extends the built-in one.'
    )

    def build(self):
        g = W.QGridLayout()
        g.setSpacing(10)
        self.left.addLayout(g, 1)
        self.c = {}
        for i, (k, t, x) in enumerate((
            (
                'raw',
                'Raw gene expression',
                (
                    'Raw counts, genes in rows, samples in columns, tab or comma separated'
                    ' (featureCounts, HTSeq, tximport, nf-core/rnaseq). Not TPM, FPKM or CPM.'
                ),
            ),
            (
                'meta',
                'Sample metadata',
                'Table with a header: sample names, condition, and any other columns.',
            ),
            (
                'udp',
                'Up/down normalized data',
                'Saved UDP.txt: probability of the "up" state, 0 to 1, genes x samples.',
            ),
            ('act', 'Pathway activity', 'Saved pathway_activity.txt: 0 to 1, pathways x samples.'),
            (
                'con',
                'Pathway consistency',
                'Saved pathway_consistency.txt: same pathways and samples as the activity.',
            ),
            (
                'gene',
                'Gene annotation',
                (
                    'Built-in: human, mouse, rat (NCBI Entrez Gene IDs). Custom file: GTF or'
                    ' table, see examples.'
                ),
            ),
            (
                'path',
                'Pathway annotation',
                (
                    'Built-in database, own files (BioPAX Level 3, KEGG KGML, 12-column table), or'
                    ' both.'
                ),
            ),
        )):
            self.c[k] = Card(t, x)
            g.addWidget(
                self.c[k],
                *(
                    (0, 0, 1, 3),
                    (0, 3, 1, 3),
                    (1, 0, 1, 2),
                    (1, 2, 1, 2),
                    (1, 4, 1, 2),
                    (2, 0, 1, 3),
                    (2, 3, 1, 3),
                )[i],
            )
        for j in range(6):
            g.setColumnStretch(j, 1)
        [self.c[k].p.setMinimumWidth(120) for k in ('udp', 'act', 'con')]
        self.button(self.c['raw'].l, 'Load raw counts...', self.counts, True)
        self.button(
            self.c['meta'].l,
            'Load sample metadata...',
            self.metadata,
            True,
            'Text or CSV file. The samples can be in any order; they are matched by name.',
        )
        self.cond = W.QComboBox()
        self.cond.setToolTip(
            'Metadata column with the condition or group of every sample. It is used for sample QC,'
            ' the differential expression test, pathway tests, GSEA and heatmaps.'
        )
        self.cond.activated.connect(lambda: self.safe(self.condition))
        self.row(self.c['meta'].l, 'Condition column', self.cond)
        h = W.QHBoxLayout()
        h.setSpacing(5)
        self.c['meta'].l.addLayout(h)
        self.button(
            h,
            'Edit table...',
            lambda: self.win.open(self.win.page(SamplePage)),
            tip='All columns; name conditions by hand.',
        )
        self.button(
            h,
            'Batch effect...',
            self.open_batch,
            tip='Optional: correct the counts for a known batch.',
        )
        self.button(self.c['udp'].l, 'Load up/down values...', self.load_udp, work=True)
        self.button(self.c['act'].l, 'Load activity...', lambda: self.score('activity'), work=True)
        self.button(self.c['con'].l, 'Load consistency...', lambda: self.score('consistency'), work=True)
        self.ids = W.QComboBox()
        self.ids.addItems(data.ID_TYPES)
        self.ids.activated.connect(lambda: self.safe(self.set_ids))
        self.sp = W.QComboBox()
        self.sp.addItems(['Detect species', *(x.capitalize() for x in data.SPECIES)])
        self.sp.setToolTip('Species of the gene IDs and of the built-in pathways.')
        self.sp.activated.connect(lambda: self.safe(self.species))
        h = W.QHBoxLayout()
        h.setSpacing(5)
        self.c['gene'].l.addLayout(h)
        h.addWidget(self.ids, 3)
        h.addWidget(self.sp, 2)
        self.button(
            self.c['gene'].l,
            'Load custom annotation file...',
            self.own_genes,
            work=True,
            tip=(
                'GTF/GFF file, table with a header (gene ID, symbol, entrez, chr, description), or'
                ' two columns (row name, Entrez ID); human, mouse or rat. What is missing is taken'
                ' from the built-in table. See examples/gene_annotation_*.txt.'
            ),
        )
        self.ez = W.QCheckBox('Entrez Gene IDs in all steps')
        self.ez.setChecked(True)
        self.ez.setToolTip(
            'One row per NCBI Entrez Gene ID in the gene and the pathway analysis. Without it, the'
            ' gene analysis keeps the rows of the file.'
        )
        self.ez.clicked.connect(lambda: self.safe(self.set_ids))
        self.c['gene'].l.addWidget(self.ez)
        self.dbs = W.QComboBox()
        self.dbs.addItems([data.database_name(k) for k in data.DATABASES])
        self.dbs.setToolTip('Database that comes with the program.')
        self.dbs.activated.connect(lambda: self.safe(self.database))
        self.c['path'].l.addWidget(self.dbs)
        h = W.QHBoxLayout()
        h.setSpacing(5)
        self.c['path'].l.addLayout(h)
        self.button(h, 'Load own files...', self.own_paths, work=True)
        self.button(
            h,
            'Databases...',
            lambda: self.win.open(self.win.page(DatabasePage)),
            tip='All options, where to get pathway files, and the check that they are complete.',
        )
        for c in self.c.values():
            c.end()
        h = W.QHBoxLayout()
        self.left.addLayout(h)
        self.button(h, 'Clear all data', self.wipe)
        h.addStretch(1)
        self.file = None
        s = self.s
        # after a project was loaded: the choices with which it was made
        self.ez.setChecked(s.use_entrez)
        if s.species:
            self.sp.setCurrentIndex(1 + list(data.SPECIES).index(s.species))
        if s.kind and s.kind not in data.ID_TYPES:
            self.file = s.kind
            self.ids.addItem(s.kind)
            self.ids.setCurrentText(s.kind)

    def settings(self):
        s = self.s
        c = self.cond.currentText() if s.S['Class'] else ''
        return (
            f'Gene IDs: {self.ids.currentText()}',
            f'species: {self.sp.currentText()}',
            'one row per Entrez Gene ID' if self.ez.isChecked() else 'rows as in the file',
            f'condition: {c}' if c else '',
            self.size() and f'{self.size()} in memory',
        )

    def enter(self):
        s = self.s
        c = self.c
        n, m = len(s.rows), len(s.cols)
        k, a = len(s.links), len(s.given[1]) if s.given else 0
        found = sum(1 for e in s.file_ids[0] if e)
        (
            c['raw'].show_state(
                f'{n:,} genes, {m} samples; library size {s.Y.sum(0).min():,.0f} to'
                f' {s.Y.sum(0).max():,.0f}; {100 * (s.Y == 0).mean():.1f}% zero counts'
                + ('\nNote: ' + ' '.join(s.remarks) if s.remarks else ''),
                True,
                plots.card_bars,
                s.Y.sum(0) / 1e6,
                'library size (million)',
            )
            if s.Y is not None
            else c['raw'].show_state('Not loaded', False)
        )
        self.show_metadata()
        (
            c['udp'].show_state(
                f'{s.U.shape[0]:,} genes, {s.U.shape[1]} samples'
                + (' (from file)' if s.udp_file else ' (calculated here)'),
                True,
                plots.card_hist,
                s.U[s.U > 0],
                'up/down probability, non-zero',
            )
            if s.U is not None
            else c['udp'].show_state('Not loaded. It can be calculated from the counts.', False)
        )
        for q, X, t in (('act', s.A, 'activity'), ('con', s.C, 'consistency')):
            (
                c[q].show_state(
                    f'{X.shape[0]:,} pathways, {X.shape[1]} samples ('
                    + ('from file)' if s.from_file else 'calculated here)'),
                    True,
                    plots.card_hist,
                    X,
                    t,
                )
                if X is not None
                else c[q].show_state(
                    'Not loaded. It can be calculated from the up/down values.', False
                )
            )
        (
            c['gene'].show_state(
                f'{s.kind if s.kind in data.ID_TYPES else "Own file"}: {s.db.species}; {found:,} of'
                f' {a:,} rows have an Entrez ID; {k:,} genes'
                + ('. Check the choice above.' if found < 0.3 * a else ''),
                a and found >= 0.3 * a,
                plots.card_share,
                found,
                a,
            )
            if n
            else c['gene'].show_state('Built-in: human, mouse and rat genes (Ensembl)', True)
        )
        d = s.db
        self.dbs.setCurrentIndex(list(data.DATABASES).index(d.source))
        own = f'{len(d.files)} own file{"s" * (len(d.files) != 1)}'
        c['path'].show_state(
            (d.label if not d.files else 'Built-in + ' + own if d.built_in else own)
            + f': {len(d.names):,} pathways, {len(d.by_intxn):,} interactions',
            True,
            plots.card_sources,
            d,
        )

    def open_batch(self):
        self.win.open(self.win.page(BatchPage))

    def show_metadata(self):
        s = self.s
        w = s.meta_wait
        cols = w['columns'] if w else list(s.meta)
        now = w['condition'] if w else s.role.get('Class')
        q = self.cond
        q.clear()
        q.addItems(['(choose a column)', *cols])
        v = s.S['Class']
        if v and not now:
            q.addItem('(typed in the table)')
            q.setCurrentIndex(q.count() - 1)
        else:
            q.setCurrentIndex(cols.index(now) + 1 if now in cols else 0)
        q.setEnabled(bool(cols))
        show = self.c['meta'].show_state
        if w:
            show(
                f'{w["rows"]} lines, {len(cols)} columns read. The samples are matched when the'
                ' counts are loaded.',
                True,
            )
        elif v:
            u = sorted(set(v))
            show(
                f'{len(v)} samples, {len(s.meta)} metadata columns, {len(u)} conditions: '
                + ', '.join(u[:4])
                + (' ...' if len(u) > 4 else ''),
                True,
                plots.card_groups,
                v,
            )
        elif s.meta or any(s.S.values()):
            show(
                f'{len(s.samples)} samples, {len(s.meta)} metadata columns. Now choose the'
                ' condition column.',
                False,
            )
        else:
            show(
                next((r for r in s.remarks if r.startswith('The metadata file')), 'Not loaded'),
                False,
            )

    def metadata(self):
        s = self.s
        s.set_samples(
            self.ask_file('Sample metadata', 'Tables (*.txt *.tsv *.csv *.tab);;All files (*)')
        )
        self.show_metadata()
        self.win.refresh()
        w = s.meta_wait
        self.say(
            (
                'Metadata read. The samples are matched when the counts are loaded.'
                if w
                else f'{len(s.meta)} metadata columns for {len(s.samples)} samples. '
                + (
                    f'Condition: {", ".join(sorted(set(s.S["Class"]))[:6])}.'
                    if s.S['Class']
                    else 'Now choose the condition column.'
                )
            ),
            True,
        )

    def condition(self):
        s = self.s
        i = self.cond.currentIndex()
        cols = s.meta_wait['columns'] if s.meta_wait else list(s.meta)
        if i > len(cols):
            return
        try:
            s.designate('Class', cols[i - 1] if i else None)
        finally:
            self.show_metadata()
        self.win.refresh()
        v = s.S['Class']
        self.say(
            (
                f'Condition: column "{cols[i - 1]}"'
                + (f', {len(set(v))} conditions: ' + ', '.join(sorted(set(v))[:8]) if v else '')
                + '.'
                if i
                else 'No condition column chosen.'
            ),
            True,
        )

    def counts(self):
        f = self.ask_file('Raw count matrix', 'Tables (*.txt *.tsv *.csv *.tab);;All files (*)')
        s = self.s
        self.choices()
        s.load_counts(f, self.kind())
        self.enter()
        self.win.refresh()
        self.say(
            f'Loaded {len(s.rows):,} genes x {len(s.cols)} samples. '
            + (
                'Next: Gene analysis.'
                if s.S['Class']
                else 'Next: load the sample metadata and choose the condition column.'
            ),
            True,
        )

    def kind(self):
        t = self.ids.currentText()
        return None if self.ids.currentIndex() == 0 else self.file if t == self.file else t

    def choices(self):
        k = self.sp.currentIndex()
        self.s.species = list(data.SPECIES)[k - 1] if k else None
        self.s.use_entrez = self.ez.isChecked()

    def species(self):
        """Another species: its genes and its pathways."""
        s = self.s
        if s.rows:
            self.set_ids()
        else:
            self.choices()
            if s.species and s.species != s.db.species:
                s._species(s.species)
            self.enter()
            self.win.refresh()

    def set_ids(self):
        self.choices()
        if self.s.rows:
            self.s.set_ids(self.kind())
            self.enter()
            self.win.refresh()
            self.say('Gene annotation changed. Results that depended on it were dropped.', True)

    def own_genes(self):
        f = self.ask_file(
            'Gene annotation',
            'Annotation (*.gtf *.gtf.gz *.gff *.gff3 *.txt *.tsv *.csv);;All files (*)',
        )
        n, kind = data.annotation.read_genes(f)
        self.choices()
        if self.s.rows:
            self.s.set_ids(f)
        self.file = f
        if self.ids.findText(f) < 0:
            self.ids.addItem(f)
        self.ids.setCurrentText(f)
        self.enter()
        self.win.refresh()
        self.say(
            f'{len(n):,} genes in the file ({kind}).'
            + ('' if self.s.rows else ' It is used for the next count matrix.'),
            True,
        )

    def load_udp(self):
        s = self.s
        had = s.Y is not None
        f = self.ask_file('Up/down values')
        self.choices()
        s.load_udp(f, self.kind())
        self.enter()
        self.win.refresh()
        self.say(
            f'Up/down values loaded: {len(s.rows):,} genes x {len(s.cols)} samples.'
            + (' The counts did not fit and were removed.' if had and s.Y is None else ''),
            True,
        )

    def score(self, w):
        self.s.load_score(w, self.ask_file(f'Pathway {w}'))
        self.enter()
        self.win.refresh()
        self.say(
            f'Pathway {w} loaded: {len(self.s.names):,} pathways, {len(self.s.mcols)} samples.',
            True,
        )

    def own_paths(self):
        p = self.win.page(DatabasePage)
        t = p.read_files()
        self.enter()
        self.say(t, True)

    def database(self):
        p = self.win.page(DatabasePage)
        p.db.setCurrentIndex(self.dbs.currentIndex())
        p.keep.setChecked(True)
        try:
            t = p.use(self.s.db.files)
        finally:
            self.enter()
        self.say(t, True)

    def wipe(self):
        if self.win.may_discard():
            self.s.clear()
            self.win.project = ''
            self.enter()
            self.win.refresh()
            self.say('All data cleared.', True)


class DatabasePage(Page):
    """Input layout. Pathway databases and own pathway files (new in 2026.7)."""

    section = 'databases'
    title = 'Pathway databases'
    hint = (
        'Choose the database that comes with the program, or load pathway files. Every interaction'
        ' needs its inputs, its enzymes or regulators (activating or inhibiting) and its outputs'
        ' with their genes; the tab "Completeness" shows whether a file provides them.'
    )

    def build(self):
        g = self.group('Built-in database')
        self.db = W.QComboBox()
        self.db.addItems([data.database_name(k) for k in data.DATABASES])
        self.db.activated.connect(lambda: self.safe(self.change))
        g.addWidget(self.db)
        self.repair = W.QCheckBox('Repair typing errors (original database)')
        self.repair.setToolTip(
            '90 rows of the original database: 15 misspelled roles and 75 malformed gene links. Off ='
            ' database exactly as supplied.'
        )
        self.repair.toggled.connect(lambda on: self.safe(self.change))
        g.addWidget(self.repair)
        self.map = W.QLabel()
        self.map.setWordWrap(True)
        self.map.setObjectName('hint')
        g.addWidget(self.map)
        g = self.group('Own files')
        self.button(
            g,
            'Load pathway files...',
            lambda: self.say(self.read_files(), True),
            True,
            'BioPAX Level 3 (.owl, .owl.gz, Reactome biopax.zip), KEGG KGML (.xml), 12-column table'
            ' (.txt).',
        )
        self.keep = W.QCheckBox('Use them together with the built-in database')
        self.keep.setChecked(True)
        self.keep.toggled.connect(lambda on: self.safe(self.change))
        g.addWidget(self.keep)
        self.rule = W.QCheckBox('Reactome: only pathways with own reactions')
        self.rule.setChecked(True)
        self.rule.setToolTip(
            'A pathway is used if it has biochemical reactions of its own and at most this many'
            ' pathways inside (counted at all levels).\nOff: also those that only group other'
            ' pathways.\nPathways of diseases and drugs are never used (tab "Left out").'
        )
        self.rule.toggled.connect(lambda on: self.safe(self.change))
        self.sub = self.spin(annotation.MAX_SUB, 0, 99)
        self.sub.editingFinished.connect(lambda: self.safe(self.change))
        self.rule.toggled.connect(self.sub.setEnabled)
        g.addWidget(self.rule)
        self.row(g, 'Pathways inside, at most', self.sub)
        self.button(g, 'Remove own files', self.remove)
        g = self.group('Update the built-in databases')
        h = W.QHBoxLayout()
        h.setSpacing(5)
        g.addLayout(h)
        self.button(
            h,
            'Open web address',
            self.web,
            tip=(
                'Select a source in the table "Sources" first. Its address opens in your'
                ' web browser; then load the downloaded file above.'
            ),
        )
        self.button(
            h,
            'Check for newer versions',
            self.look,
            work=True,
            tip='Asks reactome.org and rest.ensembl.org for their present release.',
        )
        self.button(
            g,
            'Update from the web (Reactome)',
            lambda: self.renew(None),
            tip=(
                'Downloads biopax.zip of the present release (several minutes) and makes the'
                ' built-in pathways of human, mouse and rat again.'
            ),
        )
        self.button(
            g,
            'Update from files (Reactome, KEGG)...',
            self.update_file,
            tip=(
                'Reactome: biopax.zip or Homo_sapiens.owl of a newer release.\nKEGG: KGML files of'
                ' human (hsa*.xml), one or several.\nThe built-in tables are changed; the former'
                ' file is kept in data/previous. See the tab "Accepted files".'
            ),
        )
        self.left.addStretch(1)
        self.t1, self.t2, self.t3, self.t4, self.t5, self.t6 = (table() for _ in range(6))
        for t, n in (
            (self.t5, 'Accepted files'),
            (self.t1, 'Sources'),
            (self.t4, 'Versions'),
            (self.t2, 'In use'),
            (self.t3, 'Completeness'),
            (self.t6, 'Left out'),
        ):
            self.right.addTab(t, n)
        h, r = data.sources()
        self.src = r
        self.t1.setModel(Matrix([x[1:] for x in r], [x[0] for x in r], h[1:]))
        self.t1.setWordWrap(True)
        for i, w in enumerate((165, 255, 100, 140, 230, 230)):
            self.t1.setColumnWidth(i, w)
        self.t3.verticalHeader().setMaximumWidth(430)
        self.t1.resizeRowsToContents()
        h, r = versions.formats(self.s.db.folder)
        self.t5.setModel(
            Matrix([x[1:] for x in r], [x[0] for x in r], [x.replace('_', ' ') for x in h[1:]])
        )
        self.t5.setWordWrap(True)
        for i, w in enumerate((290, 135, 185, 420, 260)):
            self.t5.setColumnWidth(i, w)
        self.t5.resizeRowsToContents()
        h, r = exclude.table(self.s.db.folder)
        self.t6.setModel(Matrix([[x[0], *x[2:]] for x in r], [x[1] for x in r], [h[0], *h[2:]]))
        self.t6.verticalHeader().setMaximumWidth(560)
        for i, w in enumerate((170, 110, 230)):
            self.t6.setColumnWidth(i, w)
        self.show_versions()
        self.key = None

    def show_versions(self):
        h, r = versions.table(self.s.db.folder)
        order = (2, 4, 7, 3, 5, 6, 8, 9)
        self.t4.setModel(
            Matrix(
                [[x[i] for i in order] for x in r],
                [x[1] for x in r],
                [h[i].replace('_', ' ') for i in order],
            )
        )
        self.t4.setWordWrap(True)
        for i, w in enumerate((105, 105, 150, 95, 135, 85, 330, 330)):
            self.t4.setColumnWidth(i, w)
        self.t4.resizeRowsToContents()

    def look(self):
        t = self.win.run(
            'Asking for the present versions...', lambda p: versions.check(self.s.db.folder)
        )
        self.show_versions()
        self.right.setCurrentWidget(self.t4)
        self.say('; '.join(t) + '.', True)

    def update_file(self):
        f = W.QFileDialog.getOpenFileNames(
            self,
            'Files of Reactome (biopax.zip, .owl) or KEGG (hsa*.xml)',
            '',
            'Pathway files (*.zip *.owl *.owl.gz *.xml);;All files (*)',
        )[0]
        if not f:
            raise Cancelled
        self.win.work.restart('Files: ' + ', '.join(Path(x).name for x in f))
        self.renew(f)

    def renew(self, f):
        d = self.s.db
        t = self.win.run('Updating the pathways...', lambda p: versions.update(f, d.folder, p))
        self.show_versions()
        p = self.win.page(InputPage)
        for i, k in enumerate(data.DATABASES):
            self.db.setItemText(i, data.database_name(k))
            p.dbs.setItemText(i, self.db.itemText(i))
        if d.source != 'original' and d.built_in:
            self.use(d.files)
        self.right.setCurrentWidget(self.t4)
        self.say(t, True)

    def settings(self):
        d = self.s.db
        return (
            f'{len(d.names):,} pathways in use',
            'own files are used together with the built-in database'
            if self.keep.isChecked()
            else 'own files replace the built-in database',
            f'Reactome: pathways with own reactions, at most {self.sub.value()} pathways inside'
            if self.rule.isChecked()
            else 'Reactome: all pathways',
            'without disease and drug pathways',
        )

    def enter(self):
        d = self.s.db
        w = [x.blockSignals(True) for x in (self.db, self.repair, self.keep, self.rule, self.sub)]
        self.db.setCurrentIndex(list(data.DATABASES).index(d.source))
        self.repair.setChecked(self.s.repair)
        self.repair.setEnabled(d.source == 'original')
        self.keep.setChecked(d.built_in)
        self.keep.setEnabled(bool(d.files))
        for x in (self.db, self.repair, self.keep, self.rule, self.sub):
            x.blockSignals(False)
        self.map.setText(self.s.mapping())
        if self.key is not d:
            self.key = d
            C = d.check()
            S = data.check_sources(C)
            H = data.CHECK_HEAD
            self.t2.setModel(
                Matrix(
                    [r[1:] for r in S],
                    [r[0] for r in S],
                    ['Pathways', *(x.replace('_', ' ') for x in H[2:7])],
                )
            )
            self.t3.setModel(
                Matrix([c[1:] for c in C], [c[0] for c in C], [x.replace('_', ' ') for x in H[1:]])
            )
            for t in (self.t2, self.t3):
                t.resizeColumnsToContents()

    def use(self, files):
        s = self.s
        name = list(data.DATABASES)[self.db.currentIndex()]
        keep = self.keep.isChecked() or not files
        sub = self.sub.value() if self.rule.isChecked() else None
        try:
            self.win.run(
                'Reading pathways...',
                lambda p: s.set_pathways(
                    files, keep, self.repair.isChecked() and name == 'original', name, sub
                ),
            )
        finally:
            self.enter()
        self.win.refresh()
        d = s.db
        t = '; '.join(f'{n} ({k}): {p:,} pathways, {i:,} interactions' for n, k, p, i in d.formats)
        x = [sum(v[i] for v in d.skipped.values()) for i in range(3)]
        return (
            (f'Read: {t}. ' if t else '')
            + (
                f'Left out: {x[0]:,} pathway entries without own reactions, {x[1]:,} with more'
                f' pathways inside, {x[2]:,} of diseases or drugs. '
                if any(x)
                else ''
            )
            + f'In use: {len(d.names):,} pathways'
            + (f', {d.repaired} rows repaired' if d.repaired else '')
            + (
                f'; {d.no_id:,} molecules of your files have no Entrez Gene ID or known gene'
                ' symbol and are skipped (tab Completeness)'
                if d.no_id
                else ''
            )
            + '. Pathway scores have to be calculated again.'
        )

    def change(self):
        self.say(self.use(self.s.db.files), True)

    def read_files(self):
        f = W.QFileDialog.getOpenFileNames(
            self,
            'Pathway files (one or more)',
            '',
            'Pathways (*.xml *.kgml *.owl *.owl.gz *.zip *.txt *.tsv);;All files (*)',
        )[0]
        if not f:
            raise Cancelled
        self.win.work.restart('Files: ' + ', '.join(Path(x).name for x in f))
        return self.use(f)

    def remove(self):
        self.say(self.use(None), True)

    def web(self):
        i = self.t1.currentIndex().row()
        u = self.src[i][5] if i >= 0 else ''
        if not u:
            raise ValueError('Select a source with a web address in the table "Files you can use".')
        QtGui.QDesktopServices.openUrl(QtCore.QUrl(u))
        self.say(f'Opened in the web browser: {u}', True)


class ProjectPage(Page):
    """Input layout. One file with all inputs and results (new in 2026.13)."""

    title = 'Project file'
    wide = True
    hint = (
        'Saves everything of this analysis in one file: the loaded inputs, all processed data and'
        ' results that are in memory, the settings and the random seed. Load the file later, also'
        ' on another computer or in the MATLAB version, and continue where you stopped.'
    )

    def build(self):
        h = W.QHBoxLayout()
        self.left.addLayout(h)
        self.button(h, 'Save project...', self.win.save_project, True)
        self.button(h, 'Load project...', self.win.load_project, True)
        h.addStretch(1)
        self.now = W.QLabel()
        self.now.setObjectName('hint')
        self.now.setWordWrap(True)
        self.left.addWidget(self.now)
        self.t = W.QTableWidget(0, 4)
        self.t.setHorizontalHeaderLabels(['Layout', 'Data', 'State', 'Contents'])
        self.t.verticalHeader().hide()
        self.t.verticalHeader().setDefaultSectionSize(30)
        self.t.setEditTriggers(W.QAbstractItemView.NoEditTriggers)
        self.t.setSelectionMode(W.QAbstractItemView.NoSelection)
        self.t.horizontalHeader().setStretchLastSection(True)
        self.left.addWidget(self.t, 1)

    def settings(self):
        s = self.s
        return (
            self.size() or 'no expression data in memory',
            f'{len(s.available())} results in memory',
            f'seed {s.seed}',
        )

    def enter(self):
        T = project.contents(self.s)
        self.t.setRowCount(len(T))
        for i, x in enumerate(T):
            for j, v in enumerate(x):
                q = W.QTableWidgetItem(('✓  ' if j == 2 and v == 'in memory' else '') + v)
                if j >= 2:
                    q.setForeground(
                        QtGui.QColor('#1a7f37' if x[2] == 'in memory' else '#7b8794')
                    )
                self.t.setItem(i, j, q)
        self.t.resizeColumnsToContents()
        n = len(self.s.unsaved)
        self.now.setText(
            (f'Project file: {self.win.project}. ' if self.win.project else 'No project file yet. ')
            + (f'{n} new result{"s" * (n != 1)} since the last save.' if n else '')
        )


class BatchPage(Page):
    """Input layout, optional. Correction of a known batch effect (new in 2026.6)."""

    section = 'batch'
    title = 'Batch correction (optional)'
    hint = (
        'For samples from known batches (sequencing run, plate, center, date). The raw counts are'
        ' corrected before the normalization, so sample QC, up/down states, pathway scores and'
        ' heatmaps use corrected counts. A count of 0 stays 0. Skip this page if there is no batch.'
    )
    NONE = '(choose a column)'

    def build(self):
        g = self.group('Known batch')
        self.col = W.QComboBox()
        self.col.setToolTip('Metadata column with the batch of every sample.')
        self.col.activated.connect(lambda: self.safe(self.choose))
        self.row(g, 'Batch column', self.col)
        self.keep = W.QCheckBox('Keep the differences between the conditions')
        self.keep.setChecked(True)
        self.keep.setToolTip(
            'The condition is part of the model, so only the batch effect is removed.\nOff:'
            ' differences between the conditions that coincide with the batch are removed too.'
        )
        g.addWidget(self.keep)
        self.me = W.QComboBox()
        self.me.addItems(batch.METHODS.values())
        self.me.setToolTip(
            'ComBat: mean and spread of every batch, stabilized with the information of all genes'
            ' (algorithm of sva). Zero counts are left out.\nFactor per gene: only the mean;'
            ' changes the data least when there are few samples per batch.\nComBat-seq: works on'
            ' the counts themselves, but can give extreme values for genes that are off in part of'
            ' the samples.'
        )
        self.row(g, 'Method', self.me)
        self.cg = W.QGroupBox('ComBat options')
        q = W.QVBoxLayout(self.cg)
        q.setSpacing(6)
        self.left.addWidget(self.cg)
        self.pr = W.QComboBox()
        self.pr.addItems(['Parametric', 'Non-parametric (slower)'])
        self.pr.setToolTip(
            'Parametric: normal and inverse gamma distribution of the batch effects of all'
            ' genes.\nNon-parametric: no assumption about their distribution.'
        )
        self.row(q, 'Priors', self.pr)
        self.rb = W.QComboBox()
        self.rb.addItem('(none)')
        self.rb.setToolTip('This batch stays as it is; the others are adjusted to it.')
        self.row(q, 'Reference batch', self.rb)
        self.mo = W.QCheckBox('Correct the mean only, not the spread')
        q.addWidget(self.mo)
        self.me.currentIndexChanged.connect(lambda i: self.cg.setEnabled(i == 0))
        self.go = self.button(self.left, 'Correct the batch effect', self.calc, True)
        self.un = self.button(self.left, 'Use the raw counts again', self.undo)
        g = self.group('P values')
        x = W.QLabel(
            'The differential expression test uses the raw counts with the batch in its linear'
            ' model, as limma recommends (you can change this there). The pathway tests use the'
            ' corrected values: if the conditions are unevenly spread over the batches, their p'
            ' values are too small.'
        )
        x.setObjectName('hint')
        x.setWordWrap(True)
        g.addWidget(x)
        self.left.addStretch(1)
        self.p = Plot()
        self.right.addTab(self.p, 'PCA before and after')
        sp = W.QSplitter(QtCore.Qt.Vertical)
        self.v = Plot()
        self.t = table()
        sp.addWidget(self.v)
        sp.addWidget(self.t)
        sp.setSizes([400, 260])
        self.right.addTab(sp, 'Batches and conditions')
        self.res = None

    def settings(self):
        i = self.me.currentIndex()
        return (
            self.size(),
            f'batch column: {self.col.currentText()}',
            f'method: {self.me.currentText()}',
            'differences between the conditions are kept'
            if self.keep.isChecked() and self.s.S['Class']
            else 'the condition is not in the model',
            *(
                (
                    f'priors: {self.pr.currentText().lower()}',
                    f'reference batch: {self.rb.currentText()}',
                    'mean only' if self.mo.isChecked() else 'mean and spread',
                )
                if i == 0
                else ()
            ),
        )

    def enter(self):
        s = self.s
        c = list(s.meta)
        self.col.clear()
        self.col.addItems([self.NONE, *c])
        self.col.setCurrentIndex(c.index(s.batch_col) + 1 if s.batch_col in c else 0)
        self.present()
        if s.Y is None or not c:
            self.say('Load the raw counts and the sample metadata first (Input, Data files).')
        elif s.batch_changed():
            self.say('The batch or the condition was changed after the correction. Correct again.')

    def choose(self):
        s = self.s
        i = self.col.currentIndex()
        try:
            s.set_batch(list(s.meta)[i - 1] if i else None)
        except ValueError:
            self.col.setCurrentIndex(0)
            s.batch_col = None
            self.present()
            raise
        self.present()
        self.win.refresh()
        if i:
            b, c, T = batch.cross_table(s.meta[s.batch_col], s.S['Class'])
            batch.check(s.meta[s.batch_col], s.S['Class'] if self.keep.isChecked() else [])
            if s.S['Class']:
                batch.separable(s.meta[s.batch_col], s.S['Class'], self.keep.isChecked())
            self.say(
                f'{len(b)} batches: '
                + ', '.join(f'{x} ({n})' for x, n in list(zip(b, T.sum(1)))[:6])
                + '.'
                + (
                    ''
                    if s.S['Class']
                    else (
                        ' No condition is set: choose it first, or its differences may be removed'
                        ' too.'
                    )
                ),
                bool(s.S['Class']),
            )

    def calc(self):
        s = self.s
        i = self.col.currentIndex()
        if s.Y is None or not i:
            raise ValueError('Load the raw counts and choose the batch column first.')
        b = self.win.run(
            'Correcting the batch effect...',
            lambda p: s.correct_batch(
                list(s.meta)[i - 1],
                self.keep.isChecked() and bool(s.S['Class']),
                list(batch.METHODS)[self.me.currentIndex()],
                p,
                self.pr.currentIndex() == 0,
                self.mo.isChecked(),
                self.rb.currentText() if self.rb.currentIndex() > 0 else None,
            ),
        )
        self.present()
        e = b.info['explained']
        n = b.info['genes_unchanged']
        self.say(
            f"{b.info['genes_corrected']:,} genes corrected"
            + (f', {n:,} unchanged (too few reads in a batch)' if n else '')
            + f". Variance explained by the batch: {100 * e[0]['Batch'][0]:.0f}% before,"
            f" {100 * e[1]['Batch'][0]:.0f}% after. "
            + ('' if b.condition else 'The condition was not in the model. ')
            + 'Next: Normalize.',
            True,
        )

    def undo(self):
        s = self.s
        had = s.batch is not None
        s.undo_batch()
        self.present()
        self.win.refresh()
        self.say(
            (
                'The raw counts are used again. Next: Normalize.'
                if had
                else 'The raw counts are in use.'
            ),
            True,
        )

    def present(self):
        s = self.s
        b = s.batch
        self.go.setEnabled(s.Y is not None and bool(s.meta))
        self.un.setEnabled(b is not None)
        v = b.batch if b else s.meta.get(s.batch_col)
        k = (b, s.batch_col, tuple(s.S['Class']), tuple(v or ()))
        if k == self.res:
            return
        self.res = k
        q = self.rb.currentText()
        self.rb.clear()
        self.rb.addItems(['(none)', *sorted(set(v or ()) - {''})])
        self.rb.setCurrentIndex(max(0, self.rb.findText(q)))
        if v:
            r, c, T = batch.cross_table(v, s.S['Class'])
            self.t.setModel(
                Matrix([[int(x) for x in t] + [int(t.sum())] for t in T], r, [*c, 'Samples'])
            )
        else:
            self.t.setModel(None)
        if b is None:
            [(q.fig.clear(), q.cv.draw_idle()) for q in (self.p, self.v)]
        else:
            self.p.show_plot(plots.batch_pca, b, s.S['Class'] or None)
            self.v.show_plot(plots.batch_explained, b)


class NormPage(Page):
    """Gene analysis. Replaces TMM_Voom_Normalize (UDP_gui) and RMA_gui."""

    section = 'normalize'
    title = 'Normalize and transform'
    hint = (
        'TMM normalization of the counts (as edgeR), gene filter on the normalized counts, voom log2'
        ' transformation of the genes that are left (as limma). All sections of the Gene analysis use'
        ' this result. The Pathway analysis uses all genes, without the filter. A count of 0 stays 0.'
    )

    def build(self):
        g = self.group('1. Normalize: TMM, all genes')
        t = W.QLabel(
            'Effective size = library size x TMM factor\nNormalized count = count / effective size\n'
            '    x common size (geometric mean)'
        )
        g.addWidget(t)
        g = self.group('2. Filter: no or low expression')
        old = self.s.genes
        self.lw = self.spin(
            old.low if old else 10,
            0,
            1e6,
            1,
            1,
            'A gene is low in a sample if its normalized count is below this value, or if it has no'
            ' read. This is a count, not CPM, TPM or RPKM.',
        )
        self.row(g, 'Low: normalized count below', self.lw)
        self.sz = self.spin(
            old.size if old and old.rule == 'number' else 0,
            0,
            100000,
            tip='A gene that is low in this many samples or more is left out of the gene analysis.'
            '\nSmallest value of the box: the number of samples in the smallest condition.',
        )
        self.sz.setSpecialValueText('smallest condition')
        self.row(g, 'Left out if low in', self.sz, 'samples')
        self.sx = W.QLabel()
        self.sx.setObjectName('hint')
        self.sx.setWordWrap(True)
        g.addWidget(self.sx)
        g = self.group('3. Transform: voom, genes that are left')
        g.addWidget(W.QLabel('log2((count + 0.5) / (effective size + 1) x 10\u2076)'))
        self.go = self.button(self.left, 'Normalize, filter, transform', self.calc, True)
        self.tx = W.QLabel()
        self.tx.setObjectName('hint')
        self.tx.setWordWrap(True)
        self.left.addWidget(self.tx)
        self.left.addStretch(1)
        self.p1, self.p2, self.p3 = Plot(), Plot(), Plot()
        self.tab, self.ft = table(), table()
        for w, n in (
            (self.p1, 'Before and after'),
            (self.p2, 'Normal distribution'),
            (self.p3, 'TMM factors'),
            (self.tab, 'Expression table'),
            (self.ft, 'Gene filter'),
        ):
            self.right.addTab(w, n)
        self.res = None

    def settings(self):
        s = self.s
        n = self.sz.value()
        return (
            self.size(),
            'batch-corrected counts' if s.batch is not None else 'raw counts',
            'TMM normalization',
            f'genes left out if the normalized count is below {self.lw.value():g} in '
            + (f'{n} or more samples' if n else 'as many samples as the smallest condition has'),
            'voom log2 transformation',
        )

    def enter(self):
        s = self.s
        self.go.setEnabled(s.Y is not None)
        c = s._condition()
        try:
            self.sx.setText(
                f'Smallest condition now: {s._filter_size()} samples.'
                if c
                else 'No condition is chosen yet (Input). Without one, only genes that are low in all'
                ' samples are left out; or enter a number.'
            )
        except ValueError as e:
            self.sx.setText(str(e))
        if s.genes is not None:
            if s.genes is not self.res:
                self.present()
        else:
            self.res = None
            for q in (self.p1, self.p2, self.p3):
                q.fig.clear()
                q.cv.draw_idle()
            self.tab.setModel(None)
            self.ft.setModel(None)
            self.tx.setText(
                'The batch-corrected counts are used (Input, Batch correction).'
                if s.batch is not None
                else ''
            )
        if s.Y is None:
            self.say('Load raw counts first (Input, Data files).')
        elif s.genes is not None and s.genes_missing():
            self.say(s.genes_missing())

    def calc(self):
        s = self.s
        s.normalize(self.lw.value(), self.sz.value() or None)
        self.present()
        self.win.refresh()
        g = s.genes
        self.say(
            f'{len(g.rows):,} of {len(s.rows):,} genes stay in the gene analysis;'
            f' {len(s.rows) - len(g.rows):,} are left out (normalized count below {g.low:g} in'
            f' {g.size} or more samples). Kept in memory until you save it below. Next: Sample QC.',
            True,
        )

    def present(self):
        s = self.s
        g = self.res = s.genes
        n = g.norm
        N = normalize.normalized_counts(s.counts, s.norm.effective)
        keep, off = normalize.gene_filter(N, g.size, g.low)
        fill_table(
            self.ft,
            [*data.GENE_HEAD, 'Mean_normalized_count', 'No_or_low_samples', 'Result'],
            [
                [*a, float(b), int(c), 'kept' if k else 'left out']
                for a, b, c, k in zip(s.annot, N.mean(1), off.sum(1), keep)
            ],
        )
        self.p1.show_plot(
            plots.normalized_overview,
            s.counts[g.rows],
            n,
            s.cols,
            'Raw counts' if s.batch is None else 'Batch-corrected counts',
        )
        self.p2.show_plot(plots.normal_check, n)
        self.p3.show_plot(plots.factor_overview, n, s.cols)
        self.tab.setModel(Matrix(n.expression, [s.rows[i] for i in g.rows], s.cols))
        self.tx.setText(
            f'TMM factors {n.factors.min():.3f} to'
            f' {n.factors.max():.3f}.\n{100 * n.zero.mean():.1f}% of the values of these genes are zero counts'
            f' and stay 0.\nAll other values contain one constant, {n.offset:.3f}, so that they lie'
            ' above 0. It does not change differences between samples.'
        )


class QcPage(Page):
    """Gene analysis. Sample QC: are the expression profiles of the samples as expected?"""

    section = 'qc'
    title = 'Sample QC'
    hint = (
        'Checks the samples on the normalized expression before the analysis: the profiles of all'
        ' samples against each other, principal components (PCA), and measures per sample. Samples'
        ' of one condition should lie together. A red mark means more than 3 robust standard'
        ' deviations below the median: look at this sample, it is not removed.'
    )
    HOW = ['pearson', 'spearman', 'distance']

    def build(self):
        g = self.group('Heatmap of the samples')
        self.how = W.QComboBox()
        self.how.addItems([qc.SIMILARITY[k] for k in self.HOW])
        self.how.setToolTip(
            'Calculated for every pair of samples from the genes that passed the gene filter.'
        )
        g.addWidget(self.how)
        g = self.group('Principal components')
        self.top = self.spin(
            500,
            10,
            100000,
            100,
            tip='The genes that vary most between the samples. 500 is a common choice.',
        )
        self.row(g, 'Most variable genes', self.top)
        self.sc = W.QCheckBox('Scale genes to the same variance')
        g.addWidget(self.sc)
        self.go = self.button(self.left, 'Run sample QC', self.calc, True)
        g = self.group('Look')
        self.by = W.QComboBox()
        self.by.activated.connect(lambda: self.safe(self.look))
        self.row(g, 'Color samples by', self.by)
        self.nm = W.QCheckBox('Show sample names')
        self.nm.clicked.connect(lambda: self.safe(self.look))
        g.addWidget(self.nm)
        self.tx = W.QLabel()
        self.tx.setObjectName('hint')
        self.tx.setWordWrap(True)
        self.left.addWidget(self.tx)
        self.left.addStretch(1)
        self.ph, self.p12, self.p23, self.pv, self.pb = (Plot() for _ in range(5))
        for p, t in (
            (self.ph, 'Sample heatmap'),
            (self.p12, 'PC1 vs PC2'),
            (self.p23, 'PC2 vs PC3'),
            (self.pv, 'Variance'),
        ):
            self.right.addTab(p, t)
        sp = W.QSplitter(QtCore.Qt.Vertical)
        self.t = table()
        sp.addWidget(self.pb)
        sp.addWidget(self.t)
        sp.setSizes([430, 290])
        self.right.addTab(sp, 'QC per sample')
        self.res = None
        if self.s.qc is not None:
            self.how.setCurrentIndex(self.HOW.index(self.s.qc.how))
            self.sc.setChecked(self.s.qc.scale)
        self.ph.cv.mpl_connect('resize_event', lambda e: self.heat())

    def settings(self):
        g = self.s.genes
        return (
            self.size(len(g.rows)) if g else '',
            f'similarity: {self.how.currentText()}',
            f'PCA of the {self.top.value():,} most variable genes'
            + (', scaled' if self.sc.isChecked() else ', not scaled'),
            f'colors: {self.by.currentText()}',
        )

    def enter(self):
        s = self.s
        self.go.setEnabled(not s.genes_missing())
        g = list(s.groupings())
        now = self.by.currentText() or (s.pca_view.get('by') or '(one color)' if s.qc else '')
        self.by.clear()
        self.by.addItems([*g, '(one color)'])
        self.by.setCurrentIndex(
            g.index(now) if now in g else len(g) if s.qc and now == '(one color)' else 0
        )
        self.nm.blockSignals(True)
        self.nm.setChecked(s.pca_view.get('names') is not None if s.qc else 0 < len(s.cols) <= 30)
        self.nm.blockSignals(False)
        if s.qc is not self.res:
            self.res = s.qc
            self.present()
        elif s.qc is not None and (s.pca_view.get('by') or '(one color)') != self.by.currentText():
            self.look()
        if s.genes_missing():
            self.say(s.genes_missing())
        elif not s.groupings():
            self.say(
                'Tip: enter the condition of the samples (Input, Sample metadata) to color them'
                ' here.'
            )

    def color(self):
        return None if self.by.currentText() == '(one color)' else self.by.currentText()

    def calc(self):
        s = self.s
        q = s.sample_qc(
            self.top.value(), self.HOW[self.how.currentIndex()], self.sc.isChecked(), self.color()
        )
        s.qc_view(self.color(), self.nm.isChecked())
        self.uncolor()
        self.res = q
        self.present()
        self.win.refresh()
        f = [f'{c} ({t})' for c, t in zip(q.cols, q.flags) if t]
        self.say(
            f'{len(q.cols)} samples; PC1 {100 * q.share[0]:.1f}%, PC2 {100 * q.share[1]:.1f}% of'
            ' the variance. '
            + (
                'To check: ' + ', '.join(f[:6]) + (' ...' if len(f) > 6 else '') + '. '
                if f
                else 'No unusual sample. '
            )
            + 'Kept in memory until you save it below.',
            True,
        )

    def uncolor(self):
        if self.color() is None:
            self.s.pca_view.update(groups=None, by=None)
            self.s.heat['heatmap_samples']['classes'] = None

    def look(self):
        if self.s.qc is not None:
            self.s.qc_view(self.color(), self.nm.isChecked())
            self.uncolor()
            self.present()
            self.win.refresh()

    def heat(self):
        self.ph.fig.set_layout_engine('none')
        self.ph.fig.clear()
        h = self.s.heat.get('heatmap_samples')
        if h and self.res is not None:
            heatmap.draw(self.ph.fig, **h)
        self.ph.cv.draw_idle()

    def present(self):
        q = self.res
        self.heat()
        if q is None:
            for p in (self.p12, self.p23, self.pv, self.pb):
                p.fig.clear()
                p.cv.draw_idle()
            self.t.setModel(None)
            self.tx.setText('')
            return
        v = self.s.pca_view
        self.p12.show_plot(lambda f: plots.pca_pair(f, q, 1, 2, **v))
        self.p23.show_plot(lambda f: plots.pca_pair(f, q, 2, 3, **v))
        self.pv.show_plot(plots.pca_share, q)
        self.pb.show_plot(plots.qc_bars, q)
        k = min(3, q.scores.shape[1])
        self.t.setModel(
            Matrix(
                [
                    [
                        f or 'ok',
                        *(float(c[i]) for c in q.table.values()),
                        *(float(x) for x in q.scores[i, :k]),
                    ]
                    for i, f in enumerate(q.flags)
                ],
                q.cols,
                ['Check', *q.table, *(f'PC{i + 1}' for i in range(k))],
            )
        )
        self.t.resizeColumnsToContents()
        L = [l for l in q.links if l[0] == (v.get('by') or '')]
        self.tx.setText(
            f'{L[0][0]} explains '
            + ', '.join(f'{100 * r:.0f}% of PC{i} (p {p:.2g})' for _, i, _, r, p in L)
            + '.'
            if L
            else ''
        )


class UdpPage(Page):
    """Pathway analysis. Replaces UDP_calc (loaddata_gui) and UDP_gui."""

    section = 'updown'
    title = 'Gene up/down states'
    hint = (
        'Two gamma distributions, "down" and "up", are used if they exist; otherwise one gamma'
        ' distribution stands for all samples of the gene. The up/down probability (UDP) is the'
        ' chance that a sample is in the "up" state. Zero counts get 0. The pathway scores are'
        ' calculated from these values.'
    )

    def build(self):
        g = self.group('Input: normalized expression, all genes')
        self.src = W.QLabel()
        self.src.setObjectName('hint')
        self.src.setWordWrap(True)
        g.addWidget(self.src)
        self.method = W.QComboBox()
        self.method.addItems(['Two gamma distributions, or one', 'Percentile (min-max scaling)'])
        g.addWidget(self.method)
        g = self.group('Two gamma distributions exist only if')
        d = gamma2.Settings() if self.s.U is None else self.s.cfg
        self.ov = self.spin(
            d.max_overlap,
            0.01,
            1,
            0.05,
            2,
            'Share that the "down" and the "up" distribution have in common: 0 = apart, 1 = same'
            ' mean. 0.50 needs means at least 1.35 SD apart, 0.30 at least 2.07 SD.',
        )
        self.row(g, 'Overlap at most', self.ov)
        self.unit = W.QComboBox()
        self.unit.addItems(['% of samples', 'samples'])
        self.unit.setToolTip('Percent of the samples with reads, or a number of samples.')
        self.small = self.spin(
            10,
            0.1,
            50,
            1,
            1,
            'Smallest number of samples that each of the two distributions must hold. Below 3'
            ' samples the states are not calculated.',
        )
        self.unit.currentIndexChanged.connect(self.size_unit)
        self.unit.setCurrentIndex(int(d.size_unit == 'samples'))
        self.few = W.QLabel()
        self.few.setWordWrap(True)
        self.small.setValue(d.min_size)
        self.row(g, 'Each holds at least', self.small, self.unit)
        g.addWidget(self.few)
        self.small.valueChanged.connect(self.warn)
        x = W.QLabel('and: BIC and AIC are better than with one gamma.')
        x.setWordWrap(True)
        x.setObjectName('hint')
        g.addWidget(x)
        g = self.group('Otherwise: one gamma for all samples')
        self.cut = self.spin(
            d.single_cutoff,
            -10,
            25,
            0.5,
            2,
            'Mean of the gamma (shape x scale) in log2-CPM. All non-zero samples of the gene get'
            ' the same state. 0 = 1 CPM, 1 = 2 CPM, 2 = 4 CPM.',
        )
        self.row(g, 'All "up" when its mean log2-CPM is at least', self.cut)
        x = W.QLabel(
            'Guide: overlap 0.50 is the default, 0.30 is stricter (fewer genes with two states).'
            ' Size 10% is the default; it must give at least 3 samples.'
            ' Cut-off 1.00 = 2 CPM; 0 = 1 CPM calls more genes "up", 2 = 4 CPM fewer.'
        )
        x.setWordWrap(True)
        x.setObjectName('hint')
        g.addWidget(x)
        self.nw = self.spin(
            self.s.n_jobs, 1, 512, tip='Worker processes. The result is the same for any number.'
        )
        self.row(self.left, 'CPU cores (parallel processing)', self.nw)
        self.go = self.button(self.left, 'Calculate UDP', self.calc, True)
        g = self.group('Inspect genes', 1)
        self.show = W.QComboBox()
        self.show.addItems(['All genes', *gamma2.STATUS.values()])
        self.show.activated.connect(self.fill)
        g.addWidget(self.show)
        self.lst = PickList(False)
        self.lst.changed.connect(self.draw)
        g.addWidget(self.lst)
        self.fit = Plot()
        self.right.addTab(self.fit, 'Fit of the selected gene')
        self.sum = Plot()
        self.right.addTab(self.sum, 'Summary')
        self.tab = table()
        self.right.addTab(self.tab, 'UDP table')
        self.idx, self.res = [], None
        self.method.currentIndexChanged.connect(
            lambda i: [q.setEnabled(i == 0) for q in (self.ov, self.small, self.unit, self.cut)]
        )
        self.method.currentIndexChanged.connect(self.describe)
        self.nw.valueChanged.connect(self.describe)

    def size_unit(self, i):
        """Percent or number of samples; each has its own range and starting value."""
        self.small.setDecimals(0 if i else 1)
        self.small.setRange(*((1, 100000) if i else (0.1, 50)))
        self.small.setValue(5 if i else gamma2.Settings.min_size)
        if hasattr(self, 'cut'):
            self.warn()

    def warn(self):
        """The size in samples, or in red why the states cannot be calculated."""
        n, two = len(self.s.cols), self.method.currentIndex() == 0
        c = self.criteria()
        t = c.warning(n) if n and two else ''
        self.few.setStyleSheet('color: #c0392b; font-weight: 600' if t else 'color: #5b6b7b')
        k = c.asked(n) if n else 0
        self.few.setText(t or (f'= at least {int(np.ceil(k - 1e-9))} of {n} samples' if n and two else ''))
        self.few.setVisible(bool(self.few.text()))

    def criteria(self):
        return gamma2.Settings(
            self.ov.value(),
            self.small.value(),
            ['percent', 'samples'][self.unit.currentIndex()],
            single_cutoff=self.cut.value(),
            seed=self.s.seed,
        )

    def describe(self):
        """The input and the estimated time."""
        s = self.s
        self.warn()
        if s.Y is None:
            self.src.setText('Needs the raw counts (Input, Data files).')
            return
        time = (
            runtime.updown(len(s.rows), len(s.cols), self.nw.value())
            if self.method.currentIndex() == 0
            else 'below 1 second'
        )
        self.src.setText(
            f'All {len(s.rows):,} genes x {len(s.cols)} samples, '
            + ('batch-corrected' if s.batch is not None else 'raw')
            + ' counts: TMM + voom log2-CPM'
            + (', calculated when you press the button.' if s.norm is None else '.')
            + f' The gene filter of the Gene analysis is not used here. Estimated time: {time}.'
        )

    def settings(self):
        s = self.s
        two = self.method.currentIndex() == 0
        n = self.nw.value()
        return (
            self.size(),
            'TMM + voom, no gene filter',
            self.method.currentText().lower(),
            *(
                (
                    f'overlap at most {self.ov.value():g}',
                    f'groups of at least {self.criteria().size_text()}',
                    f'one state is up from {self.cut.value():g} log2-CPM',
                    f'{n} CPU core' + ('s' if n > 1 else ''),
                    f'seed {s.seed}',
                    f'estimated time: {runtime.updown(len(s.rows), len(s.cols), n)}',
                )
                if two and s.Y is not None
                else ()
            ),
        )

    def enter(self):
        s = self.s
        self.go.setEnabled(s.Y is not None)
        self.describe()
        if s.U is not self.res:
            self.present()
        if s.Y is None:
            self.say(
                (
                    'UDP values were loaded from a file.'
                    if s.U is not None
                    else 'Load raw counts first (Input, Data files).'
                ),
                s.U is not None,
            )

    def calc(self):
        s = self.s
        s.n_jobs = self.nw.value()
        cfg = self.criteria()
        m = ['gamma', 'percentile'][self.method.currentIndex()]
        self.win.run(
            f'Fitting gamma distributions on {s.n_jobs} core(s)...', lambda p: s.updown(cfg, m, p)
        )
        self.present()
        st = None if s.fits is None else s.fits['status']
        self.win.refresh()
        self.say(
            (
                f'Done: {int((st == 0).sum()):,} of {len(st):,} genes have two gamma distributions,'
                ' the others one. '
                if s.fits is not None
                else 'Done. '
            )
            + 'Kept in memory until you save it below. Next: Activity and consistency.',
            True,
        )

    def present(self):
        s = self.s
        self.res = s.U
        if s.U is None:
            for q in (self.fit, self.sum):
                q.fig.clear()
                q.cv.draw_idle()
            self.tab.setModel(None)
            self.fill()
            return
        st = None if s.fits is None else s.fits['status']
        self.sum.show_plot(plots.udp_overview, s.U, st, gamma2.STATUS)
        self.tab.setModel(Matrix(s.U, s.rows, s.cols))
        self.show.setCurrentIndex(1 if st is not None and (st == 0).any() else 0)
        self.fill()

    def fill(self):
        f = self.s.fits
        k = self.show.currentIndex() - 1
        self.idx = (
            []
            if f is None
            else (
                list(range(len(self.s.rows)))
                if k < 0
                else np.where(f['status'] == list(gamma2.STATUS)[k])[0].tolist()
            )
        )
        self.lst.set([self.s.gene_label(i) for i in self.idx], [0])

    def draw(self):
        k = self.lst.chosen()
        if k and self.s.fits is not None and self.s.X is not None and k[0] < len(self.idx):
            i = self.idx[k[0]]
            self.fit.show_plot(plots.gene_fit, self.s, i)


class SamplePage(Page):
    """Input layout. Sample metadata and the condition of every sample; replaces
    sampledata_gui and entersampledata_gui."""

    section = 'samples'
    title = 'Sample metadata'
    hint = (
        'Load the metadata of your samples and choose which column is the condition, or select'
        ' samples in the table and type a condition name. The condition is used in all later steps:'
        ' sample QC, the differential expression test, pathway tests, enrichment and heatmaps.'
    )
    ROLES = ['Class', 'Label', 'Value', 'Survival', 'Censor']
    TIPS = [
        (
            'Name of the condition or group of every sample. Needed for group tests and'
            ' the differential expression test.'
        ),
        'Name shown in the pictures instead of the sample name.',
        'A number per sample, for the correlation test.',
        'Time, for the survival tests.',
        '1 = censored, 0 = event.',
    ]

    def build(self):
        g = self.group('Metadata table')
        self.button(
            g,
            'Load sample metadata...',
            self.load_all,
            True,
            'A table with a header line. One column holds the sample names of the count matrix'
            ' (samples in any order); all other columns are kept.',
        )
        g = self.group('Which column is what?')
        f = W.QGridLayout()
        f.setVerticalSpacing(4)
        g.addLayout(f)
        self.des = {}
        for i, (r, t) in enumerate(zip(self.ROLES, self.TIPS)):
            q = W.QComboBox()
            q.setToolTip(t)
            q.setMinimumWidth(120)
            n = W.QLabel(HEADERS[r])
            n.setToolTip(t)
            f.addWidget(n, i, 0)
            f.addWidget(q, i, 1)
            f.setColumnStretch(1, 1)
            q.activated.connect(lambda _, r=r: self.safe(lambda: self.designate(r)))
            self.des[r] = q
        g = self.group('Name conditions by hand')
        x = W.QLabel('Select samples in the table (Shift or Ctrl for several), type a name:')
        x.setObjectName('hint')
        x.setWordWrap(True)
        g.addWidget(x)
        self.name = W.QLineEdit()
        self.name.setPlaceholderText('Condition name, e.g. treated')
        self.nb = W.QPushButton('Name selected')
        self.nb.clicked.connect(lambda: self.safe(self.name_selected))
        h = W.QHBoxLayout()
        h.addWidget(self.name, 1)
        h.addWidget(self.nb)
        g.addLayout(h)
        g = self.group('Fill one column')
        self.col = W.QComboBox()
        self.col.addItems([HEADERS[r] for r in self.ROLES])
        g.addWidget(self.col)
        h = W.QHBoxLayout()
        g.addLayout(h)
        self.button(
            h,
            'From file...',
            self.load,
            tip='Two columns: sample name and value, in any order; or one value per line.',
        )
        self.button(
            h,
            'Paste',
            self.paste,
            tip='One value per sample from the clipboard, in the order of the table.',
        )
        self.button(h, 'Clear', self.clear)
        self.button(self.left, 'Use the table as edited', self.apply)
        self.left.addStretch(1)
        self.t = W.QTableWidget(0, 6)
        self.t.verticalHeader().setDefaultSectionSize(21)
        self.t.setSelectionBehavior(W.QAbstractItemView.SelectItems)
        sp = W.QSplitter(QtCore.Qt.Vertical)
        sp.addWidget(self.t)
        self.plot = Plot(False)
        sp.addWidget(self.plot)
        sp.setSizes([440, 280])
        self.right.addTab(sp, 'Samples')
        k = QtGui.QShortcut(QtGui.QKeySequence.Paste, self.t)
        k.activated.connect(lambda: self.safe(self.paste_at))
        self.names = self.shape = None

    def enter(self):
        s = self.s
        k = (tuple(s.samples), tuple(s.meta))
        if self.shape != k or not any(s.S.values()):
            self.fill()
        self.combos()
        if not self.names:
            self.say(
                (
                    'The metadata file is read; the samples are matched when the counts are loaded'
                    ' (Input, Data files).'
                    if s.meta_wait
                    else 'Load data first (Input, Data files).'
                ),
                bool(s.meta_wait),
            )

    def fill(self):
        """Show the designated columns first, then all other metadata."""
        s = self.s
        self.names = list(s.samples)
        self.shape = (tuple(s.samples), tuple(s.meta))
        self.extra = list(s.meta)
        self.t.setColumnCount(6 + len(self.extra))
        self.t.setHorizontalHeaderLabels(['Sample', *(HEADERS[r] for r in self.ROLES), *self.extra])
        self.t.setRowCount(len(self.names))
        show = lambda v: '' if v == '' or v != v else '%g' % v if isinstance(v, float) else str(v)
        for i, n in enumerate(self.names):
            q = W.QTableWidgetItem(n)
            q.setFlags(QtCore.Qt.ItemIsEnabled | QtCore.Qt.ItemIsSelectable)
            self.t.setItem(i, 0, q)
            for j, v in enumerate(
                [*(s.S[r] for r in self.ROLES), *(s.meta[c] for c in self.extra)], 1
            ):
                q = W.QTableWidgetItem(show(v[i]) if v else '')
                if j == 1:
                    q.setBackground(QtGui.QColor('#eaf2fb'))
                self.t.setItem(i, j, q)
        self.plot.show_plot(plots.sample_overview, [s.S[c] for c in COLUMNS[1:]])

    def combos(self):
        s = self.s
        for r, q in self.des.items():
            q.clear()
            q.addItems(['(none)', *s.meta])
            c = s.role.get(r)
            if s.S[r] and not c:
                q.addItem('(typed in the table)')
                q.setCurrentIndex(q.count() - 1)
            else:
                q.setCurrentIndex([None, *s.meta].index(c))

    def designate(self, r):
        q = self.des[r]
        i = q.currentIndex()
        if q.currentText() == '(typed in the table)' and i > len(self.s.meta):
            return
        try:
            self.s.designate(r, list(self.s.meta)[i - 1] if i else None)
        finally:
            self.combos()
        self.fill()
        self.win.refresh()
        v = self.s.S[r]
        self.say(
            f'{HEADERS[r]}: '
            + (
                f'column "{q.currentText()}"'
                + (
                    f', {len(set(v))} conditions: ' + ', '.join(sorted(set(v))[:8])
                    if r == 'Class'
                    else ''
                )
                if i
                else 'none'
            )
            + '.',
            True,
        )

    def name_selected(self):
        rows = sorted({i.row() for i in self.t.selectedIndexes()})
        n = self.name.text().strip()
        if not rows or not n:
            raise ValueError('Select samples in the table and type a condition name.')
        for i in rows:
            self.t.item(i, 1).setText(n)
        miss = sum(not self.cell(i, 1) for i in range(len(self.names)))
        if miss:
            self.say(
                f'{len(rows)} samples named "{n}". {miss} samples still have no condition.', True
            )
            return
        self.apply()
        self.say(f'{len(rows)} samples named "{n}". Every sample has a condition now.', True)

    def cell(self, i, j):
        q = self.t.item(i, j)
        return q.text().strip() if q else ''

    def put(self, j, vals):
        if len(vals) != len(self.names):
            raise ValueError(
                f'{len(vals)} values for {len(self.names)} samples: enter one value per sample.'
            )
        for i, v in enumerate(vals):
            self.t.item(i, j).setText(v)

    def clip(self):
        L = QtGui.QGuiApplication.clipboard().text().replace('\r', '').split('\n')
        while L and not L[-1].strip():
            L.pop()
        return L

    def paste(self):
        self.put(self.col.currentIndex() + 1, [x.strip() for x in self.clip()])
        self.apply()

    def paste_at(self):
        r, c = max(0, self.t.currentRow()), max(1, self.t.currentColumn())
        for i, l in enumerate(self.clip()):
            for j, v in enumerate(l.split('\t')):
                if r + i < len(self.names) and c + j < self.t.columnCount():
                    self.t.item(r + i, c + j).setText(v.strip())

    def load(self):
        self.put(
            self.col.currentIndex() + 1,
            data.match_samples(self.ask_file('Sample file'), self.names),
        )
        self.apply()

    def clear(self):
        self.put(self.col.currentIndex() + 1, [''] * len(self.names))
        self.apply()

    def apply(self):
        """Store the table. A designated column that was edited counts as typed in."""
        s = self.s
        col = lambda j: [self.cell(i, j) for i in range(len(self.names))]
        n = len(self.ROLES)
        shown = lambda v: [
            '' if x == '' or x != x else '%g' % x if isinstance(x, float) else str(x) for x in v
        ] or [''] * len(self.names)
        T = {c: col(j) for j, c in enumerate(self.extra, n + 1)}
        T.update(
            {HEADERS[r]: col(j) for j, r in enumerate(self.ROLES, 1) if col(j) != shown(s.S[r])}
        )
        changed = {r for r in self.ROLES if HEADERS[r] in T}
        linked = {r: c for r, c in s.role.items() if r not in changed and T.get(c) != s.meta.get(c)}
        s.set_samples(T)
        for r, c in linked.items():
            if c in s.meta:
                s.designate(r, c)
        bad = [
            f'{HEADERS[c]}: {sum(x != x for x in s.S[c])} not numeric, ignored in tests'
            for c in ('Value', 'Survival', 'Censor')
            if any(x != x for x in s.S[c])
        ]
        self.fill()
        self.combos()
        self.win.refresh()
        self.say('Sample metadata stored. ' + '; '.join(bad), True)

    def load_all(self):
        s = self.s
        s.set_samples(
            self.ask_file('Sample metadata', 'Tables (*.txt *.tsv *.csv *.tab);;All files (*)')
        )
        self.fill()
        self.combos()
        self.win.refresh()
        if s.meta_wait:
            self.say(
                'Metadata read. The samples are matched when the counts are loaded (Input, Data'
                ' files).',
                True,
            )
            return
        d = [
            f'{HEADERS[r]} = {c}' if HEADERS[r].lower() != c.lower() else HEADERS[r]
            for r, c in s.role.items()
        ]
        self.say(
            f'{len(s.meta)} metadata columns for {len(s.samples)} samples. '
            + (f'Recognized: {", ".join(d)}. ' if d else '')
            + ('' if s.S['Class'] else 'Now choose which column is the condition.'),
            True,
        )


class MetricPage(Page):
    """Pathway analysis. Replaces calcpw_gui, selectpw_gui and selectsample_gui."""

    section = 'scores'
    title = 'Activity and consistency'
    hint = (
        'Activity: how likely the interactions of a pathway are to occur. Consistency: whether the'
        ' outputs agree with that activity. Both are averaged over all interactions that can be'
        ' scored.'
    )

    def build(self):
        g = self.group('Pathways', 3)
        self.src = W.QComboBox()
        self.src.addItems(['All sources', 'NCI/NATURE', 'BIOCARTA', 'KEGG', 'REACTOME'])
        self.src.activated.connect(self.by_source)
        g.addWidget(self.src)
        self.pw = PickList()
        g.addWidget(self.pw)
        g = self.group('Samples', 2)
        self.sm = PickList()
        g.addWidget(self.sm)
        self.go = self.button(self.left, 'Calculate metrics', self.calc, True)
        g = self.group('Check the calculation')
        self.one = self.button(
            g,
            'Selected pathway, step by step',
            self.steps,
            work=True,
            tip=(
                'The first chosen pathway in the first chosen sample: genes used, activity and'
                ' consistency of every interaction side by side.'
            ),
        )
        self.button(
            g,
            'Worked examples',
            self.cases,
            tip=(
                'Single protein, complex, gene family, activation, inhibition, genes without data:'
                ' result by hand and result of the program.'
            ),
        )
        self.plot = Plot()
        self.right.addTab(self.plot, 'Overview')
        self.ta, self.tc, self.tv, self.tx = table(), table(), table(), table()
        self.right.addTab(self.ta, 'Activity')
        self.right.addTab(self.tc, 'Consistency')
        self.right.addTab(self.tv, 'Coverage')
        self.right.addTab(self.tx, 'Calculation')
        self.key = None
        self.res = None, None

    def settings(self):
        p, k = self.pw.chosen(), self.sm.chosen()
        return (
            f'{len(p):,} pathways x {len(k)} samples',
            f'source: {self.src.currentText()}',
            'activity and consistency from the up/down probabilities',
            'genes without data are skipped',
        )

    def enter(self):
        s = self.s
        if self.key != (id(s.db), tuple(s.cols)):
            self.key = (id(s.db), tuple(s.cols))
            self.pw.set(s.db.names, range(len(s.db.names)))
            self.sm.set(s.cols, range(len(s.cols)))
        ok = s.U is not None and bool(s.links)
        self.go.setEnabled(ok)
        self.one.setEnabled(ok)
        if s.A is not self.res[0] or s.C is not self.res[1]:
            self.present()
        if not ok:
            self.say(
                'Calculate the gene up/down states first, or load them (Input).'
                if s.U is None
                else 'No gene could be linked to the pathways: check the gene annotation (Input).'
            )

    def by_source(self):
        t = self.src.currentText().lower()
        self.pw.pick(
            [i for i, n in enumerate(self.s.db.names) if t == 'all sources' or n.endswith(f'({t})')]
        )

    def calc(self):
        s = self.s
        p, k = self.pw.chosen(), self.sm.chosen()
        if not p or not k:
            raise ValueError('Choose at least one pathway and one sample.')
        self.win.run('Calculating pathway metrics...', lambda pr: s.pathways(p, k, pr))
        self.present()
        self.win.refresh()
        self.say(
            f'{len(p)} pathways, {len(k)} samples. Kept in memory until you save it below.', True
        )

    def present(self):
        s = self.s
        self.res = s.A, s.C
        r, cols = s.R, s.mcols
        for q, X in ((self.ta, s.A), (self.tc, s.C)):
            q.setModel(Matrix(X, s.names, cols) if X is not None else None)
        if r is None:
            self.plot.fig.clear()
            self.plot.cv.draw_idle()
            self.tv.setModel(None)
            return
        self.plot.show_plot(plots.metrics_overview, r)
        self.tv.setModel(
            Matrix(
                r['coverage'],
                s.names,
                [
                    'Interactions',
                    'Scored (activity)',
                    'Scored (consistency)',
                    'Scored, genes skipped',
                ],
            )
        )

    def show_calculation(self, head, rows, width):
        text = lambda v: v if isinstance(v, str) else 'NA' if v != v else '%.6g' % v
        self.tx.setModel(
            Matrix(
                [[text(v) for v in r[1:]] for r in rows],
                [r[0] for r in rows],
                [x.replace('_', ' ') for x in head[1:]],
            )
        )
        self.tx.setWordWrap(True)
        for i, w in enumerate(width):
            self.tx.setColumnWidth(i, int(1.2 * w))
        self.tx.resizeRowsToContents()
        self.right.setCurrentWidget(self.tx)
        self.win.refresh()

    def steps(self):
        s = self.s
        p, k = self.pw.chosen(), self.sm.chosen()
        if not p or not k:
            raise ValueError('Choose at least one pathway and one sample.')
        r, d = s.explain(p[0], k[0])
        self.show_calculation(explain.HEAD, r, (230, 80, 300, 90, 230, 230, 200, 230))
        self.say(
            f'{s.db.names[p[0]]}, sample {s.cols[k[0]]}: {len(r) - 1} interactions. Largest'
            f' difference between these steps and the program: {d:.1g}.',
            True,
        )

    def cases(self):
        r, bad = self.s.examples()
        self.show_calculation(
            explain.EXAMPLE_HEAD,
            r,
            (130, 75, 75, 220, 75, 75, 60, 110, 90, 90, 100, 240),
        )
        self.say(
            f'{len(r)} examples: '
            + ('all equal to the results by hand.' if not bad else f'{bad} are different.'),
            not bad,
        )


class GenePage(Page):
    """Gene analysis: one gene over all samples, its fit and its pathways."""

    section = 'gene'
    lv = 'gene'
    title = 'Single gene'
    hint = (
        'Expression, up/down probability and fitted distributions of one gene, and the pathways it'
        ' belongs to.'
    )

    def build(self):
        g = self.group('Choose one', 1)
        self.pw = PickList(False)
        g.addWidget(self.pw)
        self.pw.changed.connect(self.gene)
        self.kb = self.button(self.left, 'Keep this gene for saving', self.keep, True)
        self.gp = Plot()
        self.right.addTab(self.gp, 'Profile')
        self.gt = table()
        self.right.addTab(self.gt, 'Pathways with this gene')
        self.key = None

    def enter(self):
        s = self.s
        self.at = s.gene_rows()
        on = bool(self.at)
        k = (id(s.rows), id(s.symbols), id(s.U), id(s.genes), on)
        self.kb.setEnabled(on)
        if self.key != k:
            now = (
                self.pw.chosen()
                if self.key and (self.key[:2], self.key[3:]) == (k[:2], k[3:])
                else []
            )
            self.key = k
            self.pw.set(self.rows_of(None) if on else [], now or [0])
        if not on:
            self.say(s.genes_missing())
        elif s.U is None:
            self.say(
                'The up/down probability is added when it has been calculated (Pathway analysis,'
                ' Gene up/down states).',
                True,
            )

    def gene(self):
        k = self.pw.chosen()
        s = self.s
        if not k or not self.at:
            return
        i = self.at[k[0]]
        self.gp.show_plot(plots.gene_profile, s, i)
        e = s.entrez[i]
        n = [
            [
                p,
                s.db.category(p),
                f'{s.A[j].mean():.3f}' if s.A is not None and j >= 0 else '',
            ]
            for j, p in (
                (s.names.index(q.lower()) if q.lower() in s.names else -1, q)
                for q, g in zip(*s.db.gene_sets())
                if e.isdigit() and int(e) in g
            )
        ]
        fill_table(self.gt, ['Pathway_name', 'Pathway_category', 'Mean_activity'], n)
        self.right.setTabText(1, f'Pathways with this gene ({len(n)})')

    def keep(self):
        k = self.pw.chosen()
        if not k:
            raise ValueError('Choose one gene.')
        self.s.keep_gene(self.at[k[0]])
        self.win.refresh()
        self.say('Picture and values kept in memory until you save them below.', True)


class DrawPage(Page):
    """Pathway analysis. Replaces drawpw_gui (pw_draw, make_BG, nodeclick, text output) and create_pw."""

    section = 'network'
    title = 'Pathway network'
    hint = (
        'Boxes are molecules (white = down, turquoise = up, grey = unknown). Circles are'
        ' interactions (larger = more active). Arrows to outputs: blue = consistent, dark green ='
        ' inconsistent, yellow = unknown. Hover for values; double-click a molecule for its genes.'
    )

    def build(self):
        g = self.group('Choose one', 1)
        self.pw = PickList(False)
        g.addWidget(self.pw)
        g = self.group('Network')
        self.ac = W.QCheckBox('Activity and consistency')
        self.fr = W.QCheckBox('Add pathway friends')
        self.fr.setToolTip(
            'Adds every interaction, from any pathway, that shares a molecule. Can be very large.'
        )
        for q in (self.ac, self.fr):
            g.addWidget(q)
        self.button(self.left, 'Draw pathway', self.draw, True)
        self.button(
            self.left,
            'Keep text files for saving',
            self.text,
            tip='Molecule probabilities, interaction scores and network structure.',
        )
        self.button(self.left, 'Graph from a gene list...', self.genes)
        self.net = None
        self.p = Plot()
        self.pick = W.QComboBox()
        self.pick.setMinimumWidth(160)
        self.pick.activated.connect(self.redraw)
        self.p.top.addWidget(W.QLabel('Sample'))
        self.p.top.addWidget(self.pick)
        b = W.QPushButton('Compare in new window')
        b.clicked.connect(self.second)
        self.p.top.addWidget(b)
        self.right.addTab(self.p, 'Network')
        self.hook(self.p, lambda: (self.net, self.si()))
        self.wins = []
        self.key = self.was = None

    def settings(self):
        p = self.pw.chosen()
        return (
            f'pathway: {self.s.db.names[p[0]]}' if p else '',
            'with activity and consistency' if self.ac.isChecked() else '',
            'with pathway friends' if self.fr.isChecked() else '',
        )

    def enter(self):
        s = self.s
        if self.key != id(s.db):
            self.key = id(s.db)
            self.pw.set(s.db.names, [0])
        on = s.U is not None and bool(s.links)
        if on != self.was:
            self.was = on
            self.ac.setEnabled(on)
            self.ac.setChecked(on)

    def si(self):
        return (
            self.pick.currentIndex()
            if self.net is not None and self.net.score is not None
            else None
        )

    def draw(self):
        s = self.s
        i = self.pw.chosen()
        if not i:
            raise ValueError('Choose one pathway.')
        rows = network.add_levels(s.db, s.db.nums[i[0]], 2 if self.fr.isChecked() else 1)
        n = len({r.intxn for r in rows})
        if n > 1500:
            raise (
                ValueError(
                    f'{n:,} interactions are too many to draw clearly. Switch off "Add pathway'
                    ' friends" or use "Keep text files for saving".'
                )
                if not getattr(self, 'force', False)
                else None
            )
        self.name = s.db.names[i[0]]
        self.net = self.make(rows)
        self.fill()

    def make(self, rows):
        s = self.s
        return network.Network(
            rows,
            self.name + (' + friends' if self.fr.isChecked() else ''),
            s.model() if self.ac.isChecked() else None,
            s.cols if self.ac.isChecked() else [],
        )

    def fill(self):
        k = max(0, self.pick.currentIndex())
        self.pick.clear()
        self.pick.addItems(self.net.samples or ['structure only'])
        self.pick.setCurrentIndex(min(k, self.pick.count() - 1))
        self.redraw()

    def paint(self, p, net, s):
        p.fig.clear()
        p.fig.set_layout_engine('none')
        p.ax = p.fig.add_axes([0.01, 0.01, 0.98, 0.91])
        net.draw(p.ax, s)
        p.ax.callbacks.connect('ylim_changed', net.rescale)
        p.cv.draw_idle()

    def redraw(self, *_):
        if self.net is not None:
            self.paint(self.p, self.net, self.si())

    def second(self):
        if self.net is None:
            return
        net, k = self.net, self.si()
        d = W.QDialog(self.win)
        d.setWindowTitle(net.title)
        p = Plot()
        W.QVBoxLayout(d).addWidget(p)
        q = W.QComboBox()
        q.addItems(net.samples or ['structure only'])
        q.setCurrentIndex(k or 0)
        p.top.addWidget(q)
        get = lambda: q.currentIndex() if k is not None else None
        q.activated.connect(lambda *_: self.paint(p, net, get()))
        self.hook(p, lambda: (net, get()))
        d.resize(1200, 840)
        d.show()
        self.paint(p, net, get())
        self.wins.append(d)

    def hook(self, p, get):
        def at(e):
            net, s = get()
            if net is None or e.inaxes is None or net.pos is None:
                return None
            P = net.pos
            k = int(np.argmin(np.hypot((P[:, 0] - e.xdata) / 3, P[:, 1] - e.ydata)))
            ax = p.ax
            i = ax.transData.inverted()
            r = net.sizes[k]
            return (
                k
                if abs(P[k, 0] - e.xdata) <= r[0] / 2 + 3 and abs(P[k, 1] - e.ydata) <= r[1] / 2
                else None
            )

        def move(e):
            k = at(e)
            net, s = get()
            (
                W.QToolTip.showText(QtGui.QCursor.pos(), net.describe(k, s), p.cv)
                if k is not None
                else W.QToolTip.hideText()
            )

        def click(e):
            k = at(e) if e.dblclick else None
            net, s = get()
            if k is not None and k < net.n_mol:
                self.open_node(net, k, s)

        p.cv.mpl_connect('motion_notify_event', move)
        p.cv.mpl_connect('button_press_event', click)

    def open_node(self, net, k, s):
        c = net.components(k, s)
        if len(c) < 2:
            net.open_gene(k, lambda u: QtGui.QDesktopServices.openUrl(QtCore.QUrl(u)))
            return
        d = W.QDialog(self.win)
        d.setWindowTitle(net.nodes[k])
        t = table()
        t.setModel(
            Matrix(
                [[g or 'not mapped', 'unknown' if np.isnan(p) else f'{p:.3f}'] for _, g, p in c],
                [a for a, _, _ in c],
                ['Entrez gene', 'Probability'],
            )
        )
        d.m = t.model()
        t.doubleClicked.connect(
            lambda i: c[i.row()][1]
            and QtGui.QDesktopServices.openUrl(QtCore.QUrl(network.GENE_URL.format(c[i.row()][1])))
        )
        l = W.QVBoxLayout(d)
        l.addWidget(
            W.QLabel(
                'Members of this complex or gene family.\nDouble-click a row for its NCBI Gene'
                ' page.'
            )
        )
        l.addWidget(t)
        d.resize(520, 460)
        d.show()
        self.wins.append(d)

    def text(self):
        self.force = True
        try:
            i = self.pw.chosen()
            s = self.s
            self.name = s.db.names[i[0]]
            net = self.make(
                network.add_levels(s.db, s.db.nums[i[0]], 2 if self.fr.isChecked() else 1)
            )
        finally:
            self.force = False
        n = network.safe_name(self.name, self.fr.isChecked())
        s.keep_network(n, net, self.si() or 0)
        s.note('network text', pathway=self.name)
        self.win.refresh()
        self.say('Kept in memory until you save them below.', True)

    def genes(self):
        t, ok = W.QInputDialog.getMultiLineText(
            self,
            'Graph from a gene list',
            'Molecule names as in the database, one per line.\nOptional second column (tab): a'
            ' value to shade by.',
        )
        r = [l.split('\t') for l in t.splitlines() if l.strip()]
        if ok and r:
            v = {x[0].strip(): float(x[1]) for x in r if len(x) > 1 and x[1].strip()}
            self.net, _, _ = network.create_pw(self.s.db, [x[0].strip() for x in r], v or None)
            self.fill()


class HeatPage(Page):
    """Pathway analysis (and, as GeneHeatPage, gene analysis). Replaces view_heatmaps and view_pws."""

    section = 'pathway_heatmap'
    title = 'Pathway heatmap'
    hint = (
        'Rows and samples are clustered by similarity (average linkage, Euclidean distance). Colors'
        ' run from blue (low) to red (high) in 255 levels.'
    )

    def build(self):
        g = self.group('Rows', 1)
        self.mode = W.QComboBox()
        self.mode.addItems(['Most variable', 'Selected in the list', 'All'])
        self.pct = self.spin(5, 0.1, 100, 1, 1)
        self.row(g, self.mode, 'top %', self.pct)
        self.pw = PickList()
        g.addWidget(self.pw)
        self.pw.v.itemClicked.connect(lambda *_: self.mode.setCurrentIndex(1))
        h = W.QHBoxLayout()
        self.a, self.c = W.QCheckBox('Activity'), W.QCheckBox('Consistency')
        h.addWidget(self.a)
        h.addWidget(self.c)
        g.addLayout(h)
        g = self.group('Samples', 1)
        self.by = W.QComboBox()
        self.by.addItems(['All samples', 'By condition', 'Selected in the list'])
        self.by.activated.connect(self.fill)
        g.addWidget(self.by)
        self.sm = PickList(search=False)
        g.addWidget(self.sm)
        g = self.group('Look')
        self.cl = W.QCheckBox('Cluster rows and columns')
        self.cl.setChecked(True)
        self.z = W.QCheckBox('Standardize rows (z-score)')
        for q in (self.cl, self.z):
            g.addWidget(q)
        self.button(self.left, 'Draw heatmap', self.draw, True)
        self.p = Plot()
        self.right.addTab(self.p, 'Heatmap')
        self.arg = {}
        self.key = None
        self.view = []
        self.p.cv.mpl_connect('resize_event', lambda e: self.paint())

    def settings(self):
        i = self.mode.currentIndex()
        n = len(self.pw.chosen())
        what = [
            f'the most variable {self.pct.value():g}% of the rows',
            f'{n:,} selected rows',
            'all rows',
        ][i]
        return (
            'normalized expression'
            if self.lv == 'gene'
            else ' and '.join(q.text().lower() for q in (self.a, self.c) if q.isChecked()),
            what,
            self.by.currentText().lower()
            if self.by.currentIndex() == 0
            else f'{len(self.sm.chosen())} chosen in the list of samples',
            'clustered' if self.cl.isChecked() else 'not clustered',
            'z-score per row' if self.z.isChecked() else '',
        )

    def enter(self):
        s = self.s
        gene = self.lv == 'gene'
        names, mats, cols = s.level(self.lv)
        k = (self.lv, id(s.genes if gene else names), tuple(cols), len(mats))
        has = [p for p, _ in mats]
        for b, p in ((self.a, 'act:'), (self.c, 'con:')):
            b.setVisible(not gene)
            b.setEnabled(p in has)
            if self.key != k:
                b.setChecked(p in has)
        if self.key != k:
            self.key = k
            self.view = []
            self.pct.setValue(1 if gene else 5)
            self.pw.set(self.rows_of(names) if mats else [])
            self.fill()
            self.arg = s.heat.get(f'heatmap_{self.lv}s', {})
            self.paint()
        if self.view:
            self.pw.pick(self.view)
            self.mode.setCurrentIndex(1)
        if not mats:
            self.say(
                s.genes_missing()
                if gene
                else 'Calculate activity and consistency first, or load them (Input).'
            )

    def fill(self, *_):
        s = self.s
        i = self.by.currentIndex()
        v = sorted(set(s.S['Class'])) if i == 1 else s.samples
        self.sm.set(v, range(len(v)))
        self.sm.setEnabled(i > 0)

    def draw(self):
        s = self.s
        cl = s.S['Class']
        i = self.by.currentIndex()
        q = self.sm.chosen()
        mode = ['variable', 'selected', 'all'][self.mode.currentIndex()]
        sel = self.pw.chosen()
        if i == 1 and not cl:
            raise ValueError('Enter the condition first (Input, Sample metadata).')
        k = (
            None
            if i == 0
            else (
                [j for j, c in enumerate(cl) if c in {sorted(set(cl))[x] for x in q}]
                if i == 1
                else q
            )
        )
        if mode == 'selected' and not sel:
            raise ValueError('Choose rows in the list.')
        self.arg = s.heatmap(
            self.lv,
            (self.a.isChecked(), self.c.isChecked()) if self.lv == 'pathway' else (False, True),
            mode,
            self.pct.value(),
            sel,
            k,
            self.z.isChecked(),
            self.cl.isChecked(),
        )
        self.paint()
        self.win.refresh()
        n, m = self.arg['X'].shape
        self.say(
            f'{n} rows x {m} samples. Kept in memory until you save it below.',
            True,
        )

    def paint(self):
        self.p.fig.set_layout_engine('none')
        self.p.fig.clear()
        if self.arg:
            heatmap.draw(self.p.fig, **self.arg)
        self.p.cv.draw_idle()


class GeneHeatPage(HeatPage):
    section = 'gene_heatmap'
    lv = 'gene'
    title = 'Gene heatmap'
    hint = 'Normalized expression of the genes. ' + HeatPage.hint


class TestPage(Page):
    """Pathway analysis. Replaces analyzepws_gui (its tests, plot, write, send to heatmap) and kmplot."""

    section = 'pathway_tests'
    title = 'Pathway tests'
    hint = (
        'Two conditions, correlation, survival (Kaplan-Meier, Cox): ranks the pathways'
        ' by their relation to the sample data. P values are adjusted (Benjamini-Hochberg)'
        ' separately for each metric. State: active or consistent in significantly more (or fewer)'
        ' samples of group 1 than of group 2.'
    )
    KINDS = ['Two conditions', 'Correlation with Value', 'Survival']
    CODE = ['class', 'value', 'survival']
    KEYS = ['binary', 'correlation', 'survival']

    def build(self):
        g = self.group('Test')
        self.kind = W.QComboBox()
        self.kind.addItems(self.KINDS)
        self.kind.currentIndexChanged.connect(self.switch)
        g.addWidget(self.kind)
        self.st = W.QStackedWidget()
        g.addWidget(self.st)
        a = W.QWidget()
        l = W.QGridLayout(a)
        l.setContentsMargins(0, 0, 0, 0)
        self.g1, self.g2 = PickList(search=False), PickList(search=False)
        self.tt = W.QComboBox()
        self.tt.addItems(['t-test (script)', 'rank-sum (paper)'])
        l.addWidget(W.QLabel('Group 1'), 0, 0)
        l.addWidget(W.QLabel('Group 2'), 0, 1)
        l.addWidget(self.g1, 1, 0)
        l.addWidget(self.g2, 1, 1)
        l.addWidget(self.tt, 2, 0, 1, 2)
        tip = (
            'Contingency test (Fisher\'s exact test): a sample counts as active or consistent'
            ' if its score is at or above this value.'
        )
        self.cut = [self.spin(0.5, 0, 1, 0.05, 2, tip) for _ in range(2)]
        for i, t in enumerate(('Active from', 'Consistent from')):
            l.addWidget(W.QLabel(t), 3, i)
            l.addWidget(self.cut[i], 4, i)
        self.own = W.QCheckBox('Own cut-off for every pathway')
        self.own.setToolTip(
            'The scores of a pathway over both conditions are divided into a low and a high'
            ' group (two-means); the cut-off is the middle of the gap between them. "Active"'
            ' then means: high for this pathway.'
        )
        self.own.toggled.connect(lambda on: [q.setEnabled(not on) for q in self.cut])
        l.addWidget(self.own, 5, 0, 1, 2)
        self.st.addWidget(a)
        self.st.addWidget(W.QLabel('Pearson correlation of each score\nwith the sample Value.'))
        b = W.QWidget()
        l = W.QVBoxLayout(b)
        l.setContentsMargins(0, 0, 0, 0)
        x = W.QLabel(
            'Samples are split into a high- and a low-scoring group (2-means). Log-rank test'
            ' between the groups, Cox model on the score. Very small groups give unreliable p'
            ' values.'
        )
        x.setWordWrap(True)
        l.addWidget(x)
        self.mn = self.spin(5, 2, 1000)
        self.row(l, 'Smallest group', self.mn)
        self.rd = W.QCheckBox('Random k-means start (uses the seed)')
        l.addWidget(self.rd)
        self.st.addWidget(b)
        g = self.group('Conditions to include')
        self.inc = PickList(search=False)
        self.inc.setMaximumHeight(150)
        g.addWidget(self.inc)
        self.go = self.button(self.left, 'Run test', self.run_test, True)
        g = self.group('Send to heatmap')
        self.n = self.spin(20, 1, 2000)
        self.row(g, 'Top', self.n, 'rows')
        self.send = self.button(g, 'Show in heatmap', self.to_heat)
        self.left.addStretch(1)
        sp = W.QSplitter(QtCore.Qt.Vertical)
        self.t = table()
        self.p = Plot()
        sp.addWidget(self.t)
        sp.addWidget(self.p)
        sp.setSizes([300, 420])
        self.right.addTab(sp, 'Ranking')
        self.ts = {}
        for m, n in (('act:', 'Activity'), ('con:', 'Consistency')):
            self.ts[m] = table()
            self.right.addTab(self.ts[m], n)
        self.res = None
        self.key = None
        self.classes = None

    def settings(self):
        i = self.kind.currentIndex()
        c = (
            'cut-off of its own for every pathway'
            if self.own.isChecked()
            else f'active from {self.cut[0].value():g}, consistent from {self.cut[1].value():g}'
        )
        return (
            f'{len(self.s.names or []):,} pathways x {len(self.s.mcols or [])} samples',
            self.kind.currentText().lower(),
            *(
                (self.versus(), self.tt.currentText(), c, "Fisher's exact test for the states")
                if i == 0
                else ('Pearson correlation',)
                if i == 1
                else ('log-rank test and Cox model', f'smallest group {self.mn.value()}')
            ),
            'adjustment: Benjamini-Hochberg',
        )

    def enter(self):
        s = self.s
        c = sorted(set(s.S['Class']))
        ok = bool(s.level('pathway')[1])
        self.on = [
            ok and len(c) > 1,
            ok and bool(s.S['Value']),
            ok and bool(s.S['Survival'] and s.S['Censor']),
        ]
        for i, on in enumerate(self.on):
            self.kind.model().item(i).setEnabled(on)
        if self.classes != c:
            self.classes = c
            self.g1.set(c, [0])
            self.g2.set(c, [1])
            self.inc.set(c, range(len(c)))
        done = [f'top_pathways_{k}' in s.results for k in self.KEYS]
        if self.res is None and any(done) and not done[self.kind.currentIndex()]:
            self.kind.setCurrentIndex(done.index(True))
        if any(self.on) and not self.on[self.kind.currentIndex()]:
            self.kind.setCurrentIndex(self.on.index(True))
        self.switch()
        if not ok:
            self.say('Calculate activity and consistency first, or load them (Input).')
        elif not any(self.on):
            self.say(
                'Enter sample data (Input, Sample metadata).'
            )

    def switch(self, *_):
        i = self.kind.currentIndex()
        self.st.setCurrentIndex(i)
        self.go.setEnabled(getattr(self, 'on', [False] * 3)[i])
        self.inc.parentWidget().setVisible(i > 0 and bool(self.s.S['Class']))
        r = self.s.results.get(f'top_pathways_{self.KEYS[i]}')
        if r is not self.res:
            self.present(r)
        self.send.setEnabled(r is not None and bool(self.s.level('pathway')[1]))

    def run_test(self):
        s = self.s
        i = self.kind.currentIndex()
        a, b = ([self.classes[j] for j in q.chosen()] for q in (self.g1, self.g2))
        inc = {self.classes[j] for j in self.inc.chosen()} if self.classes else None
        if i == 0 and (not a or not b):
            raise ValueError('Choose at least one condition for each group.')
        self.win.run(
            'Testing...',
            lambda p: s.test(
                self.CODE[i],
                a,
                b,
                'ranksum' if self.tt.currentIndex() else 'ttest',
                inc,
                self.mn.value(),
                self.rd.isChecked(),
                p,
                None if self.own.isChecked() else tuple(q.value() for q in self.cut),
            ),
        )
        r = s.results[f'top_pathways_{self.KEYS[i]}']
        self.present(r)
        self.send.setEnabled(True)
        p = r.columns[next(c for c in r.columns if c.startswith('Adj_P'))]
        c = r.columns.get('State_adj_P_BH')
        self.win.refresh()
        self.say(
            f'{int((p < .05).sum()):,} of {int((~np.isnan(p)).sum()):,} rows have an adjusted p'
            ' value (BH) below 0.05'
            + (f', {int((c < .05).sum()):,} in the contingency test' if c is not None else '')
            + '. Kept in memory until you save it below.',
            True,
        )

    def present(self, r):
        self.res = r
        for m, t in self.ts.items():
            ok = r is not None and 'states' in r.extra
            fill_table(t, *(analysis.result_table(r, m, self.s.db.category) if ok else ([], [])))
        if r is None:
            self.t.setModel(None)
            self.p.fig.clear()
            self.p.cv.draw_idle()
            return
        fill_table(self.t, *analysis.result_table(r, None, self.s.db.category))
        self.t.selectionModel().currentRowChanged.connect(lambda q, _: self.plot(q.row()))
        self.t.selectRow(0)

    def plot(self, k):
        self.p.show_plot(plots.plot_result, self.res, k)

    def to_heat(self):
        s = self.s
        names = s.level('pathway')[0]
        pos = {n: i for i, n in enumerate(names)}
        t = [n[4:] for n in self.res.names[: self.n.value()]]
        v = sorted({pos[x] for x in t if x in pos})
        if not v:
            raise ValueError('None of these rows has scores.')
        h = self.win.page(HeatPage)
        h.view = v
        self.win.open(h)
        h.view = []
        h.safe(h.draw, f'{h.title}: Draw heatmap')


class DegPage(Page):
    """Gene analysis. Differential expression test (new in 2026.4; the original program has no
    such step)."""

    BATCH = ['not used', 'in the model (raw counts)', 'batch-corrected counts']
    section = 'deg'
    title = 'Differential expression test'
    hint = (
        'Differential gene expression between two groups with the limma-voom algorithm, for the genes'
        ' that passed the gene filter (Normalize and transform): voom weights, linear model per gene,'
        ' empirical Bayes moderated t test. Click a gene in the table to see its scatter plot.'
    )

    def build(self):
        g = self.group('Compare', 1)
        a = W.QWidget()
        l = W.QGridLayout(a)
        l.setContentsMargins(0, 0, 0, 0)
        self.g1, self.g2 = PickList(search=False), PickList(search=False)
        l.addWidget(W.QLabel('This group'), 0, 0)
        l.addWidget(W.QLabel('against (reference)'), 0, 1)
        l.addWidget(self.g1, 1, 0)
        l.addWidget(self.g2, 1, 1)
        g.addWidget(a)
        self.zr = W.QCheckBox('Keep zero counts at 0 in this test')
        self.zr.setToolTip(
            'Off: limma-voom adds 0.5 to every count, so a zero count becomes a low log2'
            ' value.\nOn: zero counts enter the test as 0 of the normalized matrix. This departs'
            ' from limma.'
        )
        g.addWidget(self.zr)
        self.bt = W.QComboBox()
        self.bt.addItems(self.BATCH)
        self.bt.setToolTip(
            'Known batch (Input, Batch correction).\nIn the model: the groups are compared within'
            ' the batches, on the raw counts. This is what limma recommends.\nCorrected counts: p'
            ' values can be too small if the groups are unevenly spread over the batches.'
        )
        self.row(g, 'Batch', self.bt)
        self.was = None
        g = self.group('Selected genes (colors, heatmap)')
        self.fdr = self.spin(0.05, 0.0001, 1, 0.01, 4)
        self.lfc = self.spin(1, 0, 20, 0.25, 2)
        self.row(g, 'Adjusted p below', self.fdr)
        self.row(g, '|log2 fold change| at least', self.lfc)
        for q in (self.fdr, self.lfc):
            q.valueChanged.connect(self.cut)
        self.go = self.button(self.left, 'Run differential expression test', self.calc, True)
        g = self.group('Heatmap')
        self.n = self.spin(50, 2, 5000, 10)
        self.cl = W.QCheckBox('Cluster rows and columns')
        self.cl.setChecked(True)
        self.row(g, 'Best', self.n, 'genes')
        g.addWidget(self.cl)
        self.hb = self.button(g, 'Draw heatmap', self.heat)
        self.left.addStretch(1)
        self.vo = Plot()
        self.right.addTab(self.vo, 'Volcano plot')
        sp = W.QSplitter(QtCore.Qt.Vertical)
        a = W.QWidget()
        l = W.QVBoxLayout(a)
        l.setContentsMargins(4, 4, 4, 0)
        q = W.QHBoxLayout()
        q.addWidget(W.QLabel('Gene'))
        self.find = W.QLineEdit()
        self.find.setPlaceholderText('symbol or gene ID, then Enter')
        self.find.setFixedWidth(280)
        self.find.returnPressed.connect(lambda: self.safe(self.search))
        q.addWidget(self.find)
        x = W.QLabel('or click a line of the table; its scatter plot is shown below')
        x.setObjectName('hint')
        q.addWidget(x, 1)
        l.addLayout(q)
        self.t = table()
        l.addWidget(self.t, 1)
        self.p = Plot()
        sp.addWidget(a)
        sp.addWidget(self.p)
        sp.setSizes([330, 390])
        self.right.addTab(sp, 'Table and scatter plot')
        self.hp = Plot()
        self.right.addTab(self.hp, 'Heatmap')
        self.tr = Plot()
        self.right.addTab(self.tr, 'Mean-variance trend')
        self.classes = self.res = None
        self.hp.cv.mpl_connect('resize_event', lambda e: self.paint())
        self.vo.cv.mpl_connect('button_press_event', self.click)

    def settings(self):
        g = self.s.genes
        return (
            self.size(len(g.rows)) if g else '',
            self.versus() if self.classes else '',
            'limma-voom, moderated t test',
            f'batch: {self.bt.currentText()}',
            'zero counts stay at 0' if self.zr.isChecked() else '',
            f'selected: adjusted p below {self.fdr.value():g} and |log2FC| at least'
            f' {self.lfc.value():g}',
        )

    def enter(self):
        s = self.s
        m = self.bt.model()
        m.item(1).setEnabled(bool(s.batch_col))
        m.item(2).setEnabled(s.batch is not None)
        now = (s.batch_col, s.batch is not None)
        if now != self.was:
            self.was = now
            self.bt.setCurrentIndex(1 if s.batch_col else 0)
        c = sorted(set(s.S['Class']))
        ok = s.Y is not None and len(c) > 1 and not s.genes_missing()
        self.go.setEnabled(ok)
        self.hb.setEnabled(s.deg is not None)
        if self.classes != c:
            self.classes = c
            self.g1.set(c, [1])
            self.g2.set(c, [0])
        if s.deg is not self.res:
            self.present()
        if not ok:
            self.say(
                'Load raw counts first (Input); saved up/down values are not enough.'
                if s.Y is None
                else 'Enter a condition with at least two groups first (Input, Sample metadata).'
                if len(c) < 2
                else s.genes_missing()
            )

    def calc(self):
        a, b = ([self.classes[j] for j in q.chosen()] for q in (self.g1, self.g2))
        s = self.s
        if not a or not b:
            raise ValueError('Choose at least one condition on each side.')
        self.win.run(
            'Differential expression test...',
            lambda p: s.differential(
                a,
                b,
                None,
                self.zr.isChecked(),
                self.lfc.value(),
                self.fdr.value(),
                ('no', 'model', 'corrected')[self.bt.currentIndex()],
            ),
        )
        self.present()
        self.win.refresh()
        u = s.deg.direction()
        self.say(
            f'{len(u):,} genes tested ({s.deg.info["genes_filtered"]:,} left out by the gene filter).'
            ' Selected:'
            f' {int((u == "up").sum()):,} higher and {int((u == "down").sum()):,} lower in'
            f' {s.deg.group_names[0]}. Batch: {s.deg.info["batch"]}. Kept in memory until you save'
            ' it below.',
            True,
        )

    def cut(self, *_):
        d = self.s.deg
        if d is not None and d is self.res:
            d.lfc, d.fdr = self.lfc.value(), self.fdr.value()
            self.s.unsaved |= {'deg', 'volcano_deg'}
            self.vo.show_plot(plots.volcano, d)
            self.fill()
            self.win.refresh()

    def fill(self):
        d = self.res
        fill_table(self.t, *limma.deg_table(d))
        self.t.selectionModel().currentRowChanged.connect(
            lambda q, _: self.scatter(q.row()) if q.isValid() else None
        )
        self.t.selectRow(self.s.deg_shown)

    def scatter(self, k):
        """Expression of the chosen gene in every sample."""
        self.s.show_gene(k)
        self.p.show_plot(plots.deg_scatter, self.res, k)
        self.fill_save()

    def search(self):
        k = self.s.show_gene(self.find.text())
        self.t.selectRow(k)
        self.t.scrollTo(self.t.model().index(k, 0), W.QAbstractItemView.PositionAtCenter)

    def present(self):
        d = self.res = self.s.deg
        if d is None:
            self.t.setModel(None)
            for q in (self.vo, self.p, self.tr):
                q.fig.clear()
                q.cv.draw_idle()
        else:
            for q, v in ((self.fdr, d.fdr), (self.lfc, d.lfc)):
                q.blockSignals(True)
                q.setValue(v)
                q.blockSignals(False)
            self.vo.show_plot(plots.volcano, d)
            self.tr.show_plot(plots.voom_trend, d)
            self.fill()
        self.hb.setEnabled(d is not None)
        self.paint()

    def click(self, e):
        """A click in the volcano plot opens the nearest gene in the table."""
        d = self.res
        if d is None or e.inaxes is None or e.xdata is None or not e.dblclick:
            return
        a = e.inaxes
        x, y = np.ptp(a.get_xlim()), np.ptp(a.get_ylim())
        k = int(
            np.argmin(
                ((d.columns['logFC'] - e.xdata) / x) ** 2
                + ((-np.log10(np.maximum(d.columns['P.Value'], 1e-300)) - e.ydata) / y) ** 2
            )
        )
        self.t.selectRow(k)
        self.right.setCurrentIndex(1)

    def heat(self):
        h = self.s.deg_heatmap(self.n.value(), self.cl.isChecked())
        self.right.setCurrentIndex(2)
        self.paint()
        self.win.refresh()
        some = 'none passes' not in h['title']
        self.say(
            f'{len(h["rows"])} genes x {len(h["cols"])} samples. Kept in memory until you save it'
            ' below.'
            + (
                ''
                if some
                else (
                    ' No gene passes the cut-offs, so the genes with the smallest p values are'
                    ' shown.'
                )
            ),
            some,
        )

    def paint(self):
        self.hp.fig.set_layout_engine('none')
        self.hp.fig.clear()
        h = self.s.heat.get('heatmap_deg')
        if h:
            heatmap.draw(self.hp.fig, **h)
        self.hp.cv.draw_idle()


class GseaPage(Page):
    """Gene analysis. Gene set enrichment and its two dot plots (new in 2026.4)."""

    section = 'gsea'
    title = 'Enrichment (GSEA)'
    hint = (
        'All genes of the differential expression test, ranked from highest to lowest, are compared'
        ' with gene sets: the pathways of the pathway annotation or your own .gmt file. Positive'
        ' scores: activated in the first group; negative scores: suppressed.'
    )

    def build(self):
        g = self.group('Gene sets')
        self.src = W.QComboBox()
        self.src.addItems(['Pathway annotation in use', 'Own .gmt file...'])
        self.src.activated.connect(lambda: self.safe(self.pick))
        g.addWidget(self.src)
        self.lo = self.spin(10, 2, 5000)
        self.hi = self.spin(500, 5, 20000, 50)
        tip = 'Genes of the pathway that are in the ranked list. Usual limits: 10 to 500.'
        for q in (self.lo, self.hi):
            q.setToolTip(tip)
        self.row(g, 'Pathway size: min', self.lo, 'max', self.hi)
        x = W.QLabel('Pathways with fewer or more measured genes are not tested.')
        x.setObjectName('hint')
        x.setWordWrap(True)
        g.addWidget(x)
        g = self.group('Rank genes by')
        self.rk = W.QComboBox()
        self.rk.addItems(list(gsea.RANKINGS.values()))
        g.addWidget(self.rk)
        self.go = self.button(self.left, 'Run GSEA', self.calc, True)
        g = self.group('Dot plots (no significance limit)')
        self.n = self.spin(20, 1, 60)
        self.row(g, 'Top', self.n, 'gene sets of each')
        self.by = W.QComboBox()
        self.by.addItems(['Strongest |NES| first', 'Smallest p value first'])
        g.addWidget(self.by)
        self.bs = [
            self.button(g, 'Dot plot: activated', lambda: self.dots('activated'), work=True),
            self.button(g, 'Dot plot: suppressed', lambda: self.dots('suppressed'), work=True),
        ]
        self.left.addStretch(1)
        self.pl = {'activated': Plot(), 'suppressed': Plot()}
        self.right.addTab(self.pl['activated'], 'Activated')
        self.right.addTab(self.pl['suppressed'], 'Suppressed')
        sp = W.QSplitter(QtCore.Qt.Vertical)
        self.t = table()
        self.p = Plot()
        sp.addWidget(self.t)
        sp.addWidget(self.p)
        sp.setSizes([330, 390])
        self.right.addTab(sp, 'All gene sets')
        self.path = self.res = None
        for w, q in self.pl.items():
            q.cv.mpl_connect('resize_event', lambda e, w=w: self.paint(w))

    def settings(self):
        d = self.s.deg
        n = parallel.workers(self.s.n_jobs)
        return (
            f'{len(d.names):,} ranked genes, {d.group_names[0]} against {d.group_names[1]}'
            if d
            else '',
            f'gene sets: {self.src.currentText()}',
            f'size {self.lo.value()} to {self.hi.value()}',
            f'ranked by {self.rk.currentText()}',
            f'top {self.n.value()} in the dot plots',
            f'{n} CPU core' + ('s' if n > 1 else ''),
            f'seed {self.s.seed}',
        )

    def enter(self):
        s = self.s
        self.go.setEnabled(s.deg is not None)
        for b in self.bs:
            b.setEnabled(s.gsea is not None)
        if s.gsea is not self.res:
            self.present()
        if s.deg is None:
            self.say('Run the differential expression test first.')

    def pick(self):
        i = self.src.currentIndex()
        if i == self.src.count() - 1:
            self.src.setCurrentIndex(0)
            f = self.ask_file('Gene sets (.gmt)', 'Gene sets (*.gmt *.txt);;All files (*)')
            n = len(gsea.read_gmt(f)[0])
            self.src.insertItem(self.src.count() - 1, f)
            self.src.setCurrentIndex(self.src.count() - 2)
            self.say(f'{n:,} gene sets in the file.', True)

    def calc(self):
        s = self.s
        f = self.src.currentText() if self.src.currentIndex() else None
        if self.lo.value() > self.hi.value():
            raise ValueError('The smallest set size must not be larger than the largest.')
        self.win.run(
            'Running GSEA...',
            lambda p: s.enrichment(
                f, list(gsea.RANKINGS)[self.rk.currentIndex()], self.lo.value(), self.hi.value(), p
            ),
        )
        s.dotplots(top=self.n.value(), by=self.order())
        self.present()
        self.win.refresh()
        c = s.gsea.columns
        self.say(
            f'{len(s.gsea.names):,} gene sets tested: {int((c["NES"] > 0).sum()):,} activated,'
            f' {int((c["NES"] < 0).sum()):,} suppressed in {s.gsea.info["compared"]};'
            f' {int((c["p.adjust"] < .05).sum()):,} with adjusted p below 0.05. Kept in memory'
            ' until you save it below.',
            True,
        )

    def order(self):
        return ['NES', 'pvalue'][self.by.currentIndex()]

    def dots(self, w):
        self.s.dotplots(w, self.n.value(), self.order())
        self.right.setCurrentIndex(int(w == 'suppressed'))
        self.paint(w)
        self.win.refresh()
        k = len(self.s.gsea.top(1 if w == 'activated' else -1, self.n.value()))
        self.say(f'{k} {w} gene sets shown. Kept in memory until you save it below.', True)

    def paint(self, w):
        q = self.pl[w]
        q.fig.set_layout_engine('none')
        q.fig.clear()
        a = self.s.dots.get(w)
        if self.s.gsea is not None and a:
            plots.gsea_dotplot(q.fig, self.s.gsea, **a)
        q.cv.draw_idle()

    def present(self):
        g = self.res = self.s.gsea
        for w in self.pl:
            self.paint(w)
        for b in self.bs:
            b.setEnabled(g is not None)
        if g is None:
            self.t.setModel(None)
            self.p.fig.clear()
            self.p.cv.draw_idle()
            return
        c = [
            'NES',
            'pvalue',
            'p.adjust',
            'qvalue',
            'setSize',
            'Count',
            'GeneRatio',
            'enrichmentScore',
        ]
        V = [g.columns[k] for k in c]
        self.t.setModel(
            Matrix(
                [
                    [*(v[i] for v in V), '/'.join(g.symbols[j] for j in g.core[i])]
                    for i in range(len(g.names))
                ],
                g.names,
                [*c, 'Core genes'],
            )
        )
        self.t.verticalHeader().setFixedWidth(480)
        self.t.selectionModel().currentRowChanged.connect(
            lambda q, _: (
                self.p.show_plot(plots.gsea_curve, self.res, q.row()) if q.isValid() else None
            )
        )
        self.t.selectRow(0)


LAYOUTS = (
    ('Input', (InputPage, SamplePage, BatchPage, DatabasePage, ProjectPage)),
    (
        'Gene analysis',
        (NormPage, QcPage, GenePage, GeneHeatPage, DegPage, GseaPage),
    ),
    ('Pathway analysis', (UdpPage, MetricPage, DrawPage, HeatPage, TestPage)),
)


class Main(W.QMainWindow):
    """PathOlogist.m: holds the session, the three layouts, their sections and the seed."""

    def __init__(self):
        super().__init__()
        self.s = Session()
        self.folder = ''
        self.setWindowTitle('PathOlogist')
        self.setStyleSheet(STYLE)
        c = W.QWidget()
        self.setCentralWidget(c)
        v = W.QVBoxLayout(c)
        v.setContentsMargins(0, 0, 0, 0)
        v.setSpacing(0)
        top = W.QWidget()
        top.setObjectName('top')
        t = W.QHBoxLayout(top)
        t.setContentsMargins(0, 0, 0, 0)
        t.setSpacing(0)
        q = W.QLabel('PathOlogist')
        q.setObjectName('brand')
        q.setFixedWidth(290)
        q.setStyleSheet('padding:10px 14px')
        t.addWidget(q)
        self.tabs = W.QButtonGroup(self)
        for i, (n, _) in enumerate(LAYOUTS):
            b = W.QPushButton(n)
            b.setObjectName('lay')
            b.setCheckable(True)
            self.tabs.addButton(b, i)
            t.addWidget(b)
        t.addStretch(1)
        self.files = []
        for n, f, tip in (
            ('Save project...', self.save_project, 'All inputs and results in one file (Ctrl+S)'),
            ('Load project...', self.load_project, 'Continue a saved analysis (Ctrl+O)'),
        ):
            b = W.QPushButton(n)
            b.setObjectName('file')
            b.setToolTip(tip)
            b.clicked.connect(
                lambda _=False, f=f, n=n: self.stack.currentWidget().safe(f, n.strip('.'))
            )
            self.files.append(b)
            t.addWidget(b)
            t.addSpacing(8)
        q = W.QLabel(f'version {__version__}')
        q.setObjectName('sub')
        q.setStyleSheet('padding:0 16px')
        t.addWidget(q)
        v.addWidget(top)
        h = W.QHBoxLayout()
        h.setSpacing(0)
        v.addLayout(h, 1)
        side = W.QWidget()
        side.setObjectName('side')
        side.setFixedWidth(290)
        l = W.QVBoxLayout(side)
        l.setContentsMargins(0, 10, 0, 10)
        l.setSpacing(0)
        self.steps = W.QListWidget()
        self.steps.setObjectName('steps')
        self.steps.setHorizontalScrollBarPolicy(QtCore.Qt.ScrollBarAlwaysOff)
        l.addWidget(self.steps, 1)
        f = W.QFormLayout()
        f.setContentsMargins(12, 6, 12, 0)
        self.seed = W.QSpinBox()
        self.seed.setRange(0, 2**31 - 1)
        self.seed.setValue(self.s.seed)
        self.seed.setToolTip(
            'Set when the program starts and again before every calculation, so a run can be'
            ' repeated exactly.'
        )
        self.seed.valueChanged.connect(self.set_seed)
        q = W.QLabel('Random seed ')
        q.setToolTip(f'Default: {DEFAULT_SEED}')
        q.setStyleSheet('color:#d9e2ec')
        f.addRow(q, self.seed)
        l.addLayout(f)
        self.ol = W.QLabel()
        self.ol.setStyleSheet('color:#9fb3c8; padding:6px 12px')
        self.ol.setWordWrap(True)
        l.addWidget(self.ol)
        h.addWidget(side)
        self.stack = W.QStackedWidget()
        q = W.QVBoxLayout()
        q.setSpacing(0)
        q.addWidget(self.stack, 1)
        self.work = Work()
        q.addWidget(self.work)
        h.addLayout(q, 1)
        self.project = ''
        self.pages = []
        self.make_pages()
        self.at = [0, 0, 0]
        self.lay = 0
        self.tabs.idClicked.connect(self.layout_to)
        self.steps.currentRowChanged.connect(self.go)
        for k, b in zip((QtGui.QKeySequence.Save, QtGui.QKeySequence.Open), self.files):
            QtGui.QShortcut(k, self).activated.connect(b.click)
        a = QtGui.QGuiApplication.primaryScreen().availableGeometry()
        w, h = min(1840, int(0.97 * a.width())), min(1120, int(0.93 * a.height()))
        self.resize(w, h)
        self.move(a.x() + (a.width() - w) // 2, a.y() + (a.height() - h) // 3)
        self.layout_to(0)
        self.refresh()

    def make_pages(self):
        """The pages of all layouts; new ones after a project was loaded, so that every page
        shows what is in memory now."""
        old = self.pages
        self.layouts = [[P(self) for P in ps] for _, ps in LAYOUTS]
        self.pages = [p for q in self.layouts for p in q]
        for p in self.pages:
            self.stack.addWidget(p)
        for p in old:
            self.stack.removeWidget(p)
            p.deleteLater()

    # ------------------------------------------------------------ project file
    def save_project(self):
        f = W.QFileDialog.getSaveFileName(
            self,
            'Save the project: all inputs and results in one file',
            self.project or str(Path(self.folder) / 'PathOlogist_project.mat'),
            'PathOlogist project (*.mat)',
        )[0]
        if not f:
            raise Cancelled
        self.work.restart(f'File: {Path(f).name}')
        f = self.run('Saving the project...', lambda p: self.s.save_project(f), False)
        self.project, self.folder = str(f), str(f.parent)
        self.refresh()
        p = self.stack.currentWidget()
        p.enter()
        p.say(f'Project saved: {f} ({f.stat().st_size / 1e6:.1f} MB).', True)

    def load_project(self):
        if not self.may_discard():
            raise Cancelled
        f = W.QFileDialog.getOpenFileName(
            self,
            'Load a project',
            self.project or self.folder,
            'PathOlogist project (*.mat);;All files (*)',
        )[0]
        if not f:
            raise Cancelled
        self.work.restart(f'File: {Path(f).name}')
        self.run('Loading the project...', lambda p: self.s.load_project(f), False)
        self.project, self.folder = str(f), str(Path(f).parent)
        self.seed.blockSignals(True)
        self.seed.setValue(self.s.seed)
        self.seed.blockSignals(False)
        self.make_pages()
        self.at = [0] * len(LAYOUTS)
        p = self.page(ProjectPage)
        self.open(p)
        self.refresh()
        n = sum(x[2] == 'in memory' for x in project.contents(self.s))
        p.say(
            f'Project loaded: {f}. {n} kinds of data are in memory (list above). '
            + next(
                (r for r in self.s.remarks if r.startswith(project.OLDER)),
                'Continue with any section.',
            ),
            True,
        )

    def set_seed(self, v):
        self.s.seed = set_seed(v)
        self.s.note('seed changed', seed=v)

    def page(self, cls):
        return next(p for p in self.pages if type(p) is cls)

    def open(self, p):
        """Show a page, whatever layout it is in."""
        i = next(i for i, q in enumerate(self.layouts) if p in q)
        self.at[i] = self.layouts[i].index(p)
        self.layout_to(i)

    def layout_to(self, i):
        self.lay = i
        self.tabs.button(i).setChecked(True)
        self.steps.blockSignals(True)
        self.steps.clear()
        self.steps.addItems([p.title for p in self.layouts[i]])
        self.steps.blockSignals(False)
        self.label()
        self.go(self.at[i])

    def go(self, i):
        if i < 0:
            return
        self.at[self.lay] = i
        self.steps.blockSignals(True)
        self.steps.setCurrentRow(i)
        self.steps.blockSignals(False)
        p = self.layouts[self.lay][i]
        self.stack.setCurrentWidget(p)
        p.say()
        p.enter()
        p.fill_save()

    def label(self):
        """Check marks in front of the sections that are done."""
        s = self.s
        done = {
            InputPage: s.Y is not None or s.U is not None or bool(s.names),
            SamplePage: any(s.S.values()) or bool(s.meta),
            BatchPage: s.batch is not None,
            DatabasePage: bool(s.db.files) or s.db.source != 'all',
            ProjectPage: bool(self.project),
            NormPage: not s.genes_missing(),
            QcPage: s.qc is not None,
            UdpPage: s.U is not None,
            GenePage: bool(s.genes_kept),
            GeneHeatPage: 'heatmap_genes' in s.heat,
            DegPage: s.deg is not None,
            GseaPage: s.gsea is not None,
            MetricPage: bool(s.names),
            DrawPage: bool(s.texts),
            HeatPage: 'heatmap_pathways' in s.heat,
            TestPage: bool(s.results),
        }
        for i, p in enumerate(self.layouts[self.lay]):
            self.steps.item(i).setText(f"{'✓' if done[type(p)] else i + 1}   {p.title}")

    def refresh(self):
        s = self.s
        self.label()
        n = len(s.unsaved)
        self.ol.setText(
            f'{n} result{"s" * (n != 1)} in memory, not saved'
            if n
            else 'All results saved' if s.available() else ''
        )
        self.stack.currentWidget().fill_save()
        self.statusBar().showMessage(
            '   |   '.join(
                filter(
                    None,
                    [
                        f'{len(s.rows):,} genes, {len(s.cols)} samples' if s.rows else 'No data',
                        (
                            s.kind
                            if s.kind in data.ID_TYPES
                            else 'own gene annotation' if s.kind else ''
                        ),
                        s.db.species,
                        'batch-corrected' if s.batch is not None else '',
                        f'{len(s.genes.rows):,} in the gene analysis' if s.genes else '',
                        'UDP ready' if s.U is not None else '',
                        f'{len(s.names)} pathway scores' if s.names else '',
                        f'{len(s.deg.names):,} genes tested' if s.deg else '',
                        f'{len(s.gsea.names)} gene sets' if s.gsea else '',
                        (
                            f'{len(s.db.names)} pathways'
                            f' ({"built-in" if not s.db.files else "own annotation"})'
                        ),
                    ],
                )
            )
        )

    def may_discard(self):
        """Ask before results that exist only in memory are lost."""
        n = len(self.s.unsaved)
        return (
            not n
            or W.QMessageBox.question(
                self,
                'Results not saved',
                f'{n} result(s) are in memory only and will be lost. Continue without saving?',
                W.QMessageBox.Yes | W.QMessageBox.Cancel,
                W.QMessageBox.Cancel,
            )
            == W.QMessageBox.Yes
        )

    def closeEvent(self, e):
        if self.may_discard():
            parallel.close()
            e.accept()
        else:
            e.ignore()

    def run(self, title, fn, cancel=True):
        """Run fn(progress) in a thread; the window stays responsive and Cancel works."""
        t = Task(fn)
        loop = QtCore.QEventLoop()
        t.step.connect(
            lambda v, m: (self.work.step(v), self.statusBar().showMessage(m or title))
        )
        t.finished.connect(loop.quit)
        own = self.work.now != 'Running'
        if own:
            self.work.start(title.strip('.'))
        con = self.work.stop.clicked.connect(lambda: setattr(t, 'stop', True))
        self.statusBar().showMessage(title)
        self.work.stop.setVisible(cancel)
        self.stack.setEnabled(False)
        self.steps.setEnabled(False)
        for b in [*self.tabs.buttons(), *self.files]:
            b.setEnabled(False)
        t.start()
        loop.exec()
        t.wait()
        self.work.stop.clicked.disconnect(con)
        self.work.stop.hide()
        if own:
            self.work.finish(
                'Not finished' if t.error else 'Cancelled' if t.stop else 'Finished'
            )
        self.stack.setEnabled(True)
        self.steps.setEnabled(True)
        [b.setEnabled(True) for b in [*self.tabs.buttons(), *self.files]]
        self.refresh()
        if t.error:
            raise t.error
        if t.stop or t.result is None:
            raise Cancelled
        return t.result


def main():
    app = W.QApplication.instance() or W.QApplication(sys.argv[:1])
    app.setStyle('Fusion')
    f = app.font()
    f.setPointSize(11)
    app.setFont(f)
    w = Main()
    w.show()
    return app.exec()
