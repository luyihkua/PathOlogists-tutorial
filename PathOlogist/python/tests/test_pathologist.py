"""Regression tests.  Run from the python folder:  python -m unittest -v tests.test_pathologist"""

import os
import re
import shutil
import sys
import tempfile
import unittest
from collections import Counter
from pathlib import Path
from unittest import mock

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
# noqa: E402
from pathologist import (
    analysis,
    categories,
    data,
    exclude,
    explain,
    gamma2,
    gsea,
    heatmap,
    limma,
    metrics,
    network,
    normalize,
    parallel,
    pathdb,
    pathfiles,
    project,
    plots,
    qc,
    runtime,
    udp,
    versions,
)
from pathologist.session import DEFAULT_SEED, Session  # noqa: E402

EX = next(
    p for p in (os.path.join(HERE, *up, 'examples') for up in (['..'], ['..', '..'])) if os.path.isdir(p)
)
COUNTS = os.path.join(EX, 'simulated_counts.txt')


def gammas(rng, mean, sd, n):
    return rng.gamma((mean / sd) ** 2, sd * sd / mean, n)


class Normalization(unittest.TestCase):
    def test_small_example(self):
        """Values from R 4.3: edgeR 4.0.16 calcNormFactors + limma 3.58.1 voom."""
        Y = np.loadtxt(os.path.join(HERE, 'counts_small.txt'))
        R = np.loadtxt(os.path.join(HERE, 'edger_limma_small.txt'))
        n = normalize.normalize_counts(Y)
        np.testing.assert_allclose(n.factors, R[0], rtol=1e-12)
        np.testing.assert_allclose(n.logcpm, R[1:], atol=1e-12)

    def test_zero_rule(self):
        Y, *_ = data.read_counts(COUNTS)
        n = normalize.normalize_counts(Y)
        self.assertTrue((Y == 0).any())
        self.assertTrue((n.expression[Y == 0] == 0).all())
        self.assertGreater(n.expression[Y > 0].min(), 1.5)
        np.testing.assert_allclose((n.expression - n.logcpm)[Y > 0], n.offset)

    def test_input_that_is_not_raw_counts(self):
        rng = np.random.default_rng(0)
        Y = rng.poisson(100, (50, 4)).astype(float)
        c = list('abcd')
        for bad in (
            np.log2(Y + 1),
            Y / Y.sum(0) * 1e6,
            -Y,
            np.where(Y > 120, np.nan, Y),
            Y * [1, 1, 1, 0],
        ):
            self.assertRaises(ValueError, normalize.check_counts, bad, c)
        self.assertRaises(ValueError, normalize.check_counts, Y, list('aabc'))
        normalize.check_counts(Y, c)


class TwoGammas(unittest.TestCase):
    def setUp(self):
        self.rng = np.random.default_rng(1)

    def test_separated_states_are_found(self):
        up = np.repeat([False, True], 30)
        X = np.array([
            np.where(up, gammas(self.rng, 11, 0.6, 60), gammas(self.rng, 7, 0.6, 60))
            for _ in range(50)
        ])
        U, t = gamma2.udp_block(X)
        self.assertTrue((t['status'] == 0).all())
        self.assertGreater(((U > 0.5) == up).mean(), 0.98)
        self.assertLessEqual(t['overlap'].max(), 0.50)

    def test_same_center_is_one_state(self):
        X = np.array(
            [np.r_[gammas(self.rng, 8, 0.3, 30), gammas(self.rng, 8, 1.2, 30)] for _ in range(100)]
        )
        self.assertLess((gamma2.udp_block(X)[1]['status'] == 0).mean(), 0.10)

    def test_higher_expression_never_lowers_udp(self):
        X = np.sort(
            np.array([
                np.r_[gammas(self.rng, 7, 0.5, 20), gammas(self.rng, 10, 1.5, 28)]
                for _ in range(80)
            ]),
            1,
        )
        self.assertGreater(np.diff(gamma2.udp_block(X)[0], axis=1).min(), -1e-12)

    def test_zeros_do_not_change_the_other_samples(self):
        """Adding samples with a zero count leaves the UDP of all others as it was."""
        X = np.array(
            [np.r_[gammas(self.rng, 7, 0.6, 25), gammas(self.rng, 11, 0.6, 25)] for _ in range(20)]
        )
        Z = np.hstack([np.zeros((20, 15)), X])
        U, _ = udp.udp_calc(X, n_jobs=1)
        V, t = udp.udp_calc(Z, n_jobs=1)
        self.assertTrue((V[:, :15] == 0).all())
        np.testing.assert_allclose(V[:, 15:], U, atol=1e-12)
        self.assertTrue((t['zeros'] == 15).all())

    def test_one_state_and_empty_genes(self):
        X = np.vstack([
            gammas(self.rng, 9, 0.3, 40),
            gammas(self.rng, 4, 0.3, 40),
            np.zeros(40),
            np.r_[np.zeros(38), 9, 9.5],
        ])
        U, t = udp.udp_calc(X, offset=5.0, n_jobs=1)
        self.assertTrue((U[0] == 1).all() and (U[1] == 0).all() and (U[2] == 0).all())
        self.assertEqual(t['status'][2], 5)
        self.assertEqual(list(U[3, 36:]), [0, 0, 1, 1])

    def test_one_or_two_gammas(self):
        """The call follows from the three criteria, recalculated here with scipy."""
        from scipy import stats

        rng = self.rng
        X = np.array([
            np.r_[gammas(rng, 8, 0.6, 30), gammas(rng, 8 + d, 0.6, 30)]
            for d in np.repeat([0, 0.8, 1.2, 1.6, 2, 4], 15)
        ])
        U, t = gamma2.udp_block(X)
        n, two = 60, t['status'] == 0
        self.assertTrue(10 < two.sum() < 80)
        for i, x in enumerate(X):
            a, _, b = stats.gamma.fit(x, floc=0)  # the single gamma
            np.testing.assert_allclose([t['shape1'][i], t['scale1'][i]], [a, b], rtol=1e-4)
            l1 = stats.gamma.logpdf(x, a, scale=b).sum()
            s, c, w = t['shape'][i], t['scale'][i], t['weight'][i]
            if np.isnan(s).any():
                self.assertEqual(t['status'][i], 1)
                continue
            f = [w[k] * stats.gamma.pdf(x, s[k], scale=c[k]) for k in (0, 1)]
            l2 = np.log(f[0] + f[1]).sum()
            sd = np.sqrt(s) * c
            better = l2 - 2.5 * np.log(n) > l1 - np.log(n) and l2 - 5 > l1 - 2
            d = abs(s[1] * c[1] - s[0] * c[0]) / np.sqrt((sd**2).mean())
            overlap = 2 * stats.norm.cdf(-d / 2)
            self.assertAlmostEqual(t['overlap'][i], overlap, places=12)
            large = w.min() * n >= 6 - 1e-3
            self.assertEqual(two[i], better and large and overlap <= 0.5)

    def test_default_criteria(self):
        """Overlap at most 0.50; one gamma is up from 1.00 log2-CPM, and exactly there."""
        d = gamma2.Settings()
        self.assertEqual((d.max_overlap, d.single_cutoff), (0.50, 1.00))
        self.assertEqual((d.min_size, d.size_unit), (10, 'percent'))
        X = np.array([np.full(12, v) for v in (6.0, 5.99, 6.01)])
        U, _ = udp.udp_calc(X, offset=5.0, n_jobs=1)
        self.assertEqual(U[:, 0].tolist(), [1, 0, 1])
        # a stricter limit only takes genes with two states away
        X = np.array([
            np.r_[gammas(self.rng, 8, 0.6, 500), gammas(self.rng, 8 + d, 0.6, 150)]
            for d in np.repeat([0.9, 1.1, 1.3, 2.4], 20)
        ])
        a, b = (gamma2.udp_block(X, gamma2.Settings(max_overlap=v))[1] for v in (0.3, 0.5))
        self.assertTrue(((a['status'] == 0) <= (b['status'] == 0)).all())
        self.assertGreater((b['status'] == 0).sum(), (a['status'] == 0).sum())
        q = (a['status'] != 0) & (b['status'] == 0)
        self.assertTrue(((b['overlap'][q] > 0.3) & (b['overlap'][q] <= 0.5)).all())

    def test_size_of_the_groups(self):
        """The smallest group in percent or in samples; never fewer than 3."""
        S = gamma2.Settings
        self.assertEqual([S().smallest(n) for n in (10, 30, 50, 200)], [3, 3, 5, 20])
        self.assertEqual(S(min_size=4, size_unit='samples').smallest(200), 4)
        self.assertEqual(S().size_text(), '10% of the samples')
        self.assertEqual(S(min_size=5, size_unit='samples').size_text(), '5 samples')
        with self.assertRaises(ValueError):
            S(size_unit='share').smallest(10)
        # 4 of 50 samples are high: 8 %
        X = np.array([
            np.r_[gammas(self.rng, 6, 0.4, 46), gammas(self.rng, 12, 0.4, 4)] for _ in range(12)
        ])
        for v, u, all_ in (
            (7, 'percent', True), (10, 'percent', False), (4, 'samples', True), (6, 'samples', False)
        ):
            c = S(min_size=v, size_unit=u)
            t = gamma2.udp_block(X, c)[1]
            r = t['status'] == 0
            self.assertTrue((t['weight'][r].min(1) * 50 >= c.smallest(50) - 1e-3).all())
            self.assertEqual(r.all(), all_)
        # never two states from fewer than 6 samples
        t = gamma2.udp_block(np.array([[5, 5.1, 5.2, 11, 11.2]]))[1]
        self.assertEqual(t['status'][0], 6)
        from pathologist.__main__ import group_size

        self.assertEqual(group_size('5%'), (5, 'percent'))
        self.assertEqual(group_size('3'), (3, 'samples'))

    def test_too_few_samples_for_the_states(self):
        """A size below 3 samples: a warning, and nothing is calculated."""
        S = gamma2.Settings
        for v, u, n, ok in (
            (10, 'percent', 30, True), (10, 'percent', 29, False), (0.1, 'percent', 46, False),
            (0.1, 'percent', 3000, True), (5, 'percent', 60, True), (3, 'samples', 12, True),
            (2, 'samples', 100, False), (3, 'samples', 5, False), (8, 'samples', 12, False),
        ):
            self.assertEqual(S(min_size=v, size_unit=u).warning(n) == '', ok, (v, u, n))
        s = Session(n_jobs=1)
        s.rows, s.cols = ['1'], [f'S{i}' for i in range(20)]
        with self.assertRaisesRegex(ValueError, 'too few samples .* 15%, or 3 samples'):
            s.updown()
        self.assertIsNone(s.U)

    def test_one_gamma_stands_for_all_samples(self):
        X = np.array([gammas(self.rng, m, 0.7, 40) for m in (3, 9) for _ in range(30)])
        U, t = gamma2.udp_block(X, gamma2.Settings(single_cutoff=6))
        one = np.isin(t['status'], gamma2.ONE)
        self.assertGreater(one.sum(), 50)
        self.assertTrue((np.ptp(U[one], 1) == 0).all())  # the same state in all samples
        mean = t['shape1'] * t['scale1']
        np.testing.assert_allclose(mean, X.mean(1), rtol=1e-9)
        np.testing.assert_array_equal(U[one, 0], mean[one] >= 6)

    def test_overlap(self):
        """Shared area of two normal curves with the two means and the pooled SD."""
        a, b = np.array([[20.0, 40.0], [100.0, 25.0]]), np.array([[0.4, 0.3], [0.1, 0.4]])
        x = np.linspace(-40, 60, 1000001)
        m, sd = a[0] * b[0], np.sqrt((a[0] * b[0] ** 2).mean())
        f = [np.exp(-(((x - v) / sd) ** 2) / 2) / (sd * np.sqrt(2 * np.pi)) for v in m]
        got = gamma2.overlap(a, b)
        self.assertAlmostEqual(got[0], np.minimum(*f).sum() * (x[1] - x[0]), places=6)
        self.assertAlmostEqual(got[1], 1, places=12)  # the same mean, other widths


class Parallel(unittest.TestCase):
    def test_same_result_for_any_number_of_workers(self):
        Y, *_ = data.read_counts(COUNTS)
        n = normalize.normalize_counts(Y[:900])
        R = [udp.udp_calc(n.expression, offset=n.offset, n_jobs=j) for j in (1, 2, 3)]
        for U, t in R[1:]:
            np.testing.assert_array_equal(U, R[0][0])
            for k in t:
                np.testing.assert_array_equal(t[k], R[0][1][k])

    def test_number_of_workers(self):
        none = {k: '' for k in parallel.CPUS}
        for k in parallel.CPUS:
            with mock.patch.dict(os.environ, {**none, k: '7'}):
                self.assertEqual((parallel.workers(), parallel.workers(3)), (7, 3), k)
        with mock.patch.dict(os.environ, none):
            self.assertGreaterEqual(parallel.workers(), 1)

    def test_estimated_times(self):
        self.assertEqual(runtime.updown(12000, 46, 2), 'about 40 seconds')
        self.assertEqual(runtime.updown(20000, 200, 2), 'about 5 minutes')
        self.assertEqual(runtime.updown(500, 10), 'a few seconds')
        self.assertIn('Estimated time', runtime.tip('Run GSEA'))
        self.assertEqual(runtime.tip('Clear'), '')

    def test_cancel(self):
        n = normalize.normalize_counts(data.read_counts(COUNTS)[0][:600])
        self.assertIsNone(udp.udp_calc(n.expression, n_jobs=2, progress=lambda f: False))

    @classmethod
    def tearDownClass(cls):
        parallel.close()


class Pathways(unittest.TestCase):
    UP = dict(zip('123456789', (0.9, 0.2, 0.6, 0.8, 0.5, 0.7, 0.3, 0.0, 1.0)))

    def score(self, molecules, level=None, **up):
        """Activity and consistency of one interaction. molecules: (role, type, genes);
        level: normalized expression per gene (default: 5). Gene 99 is not in the data."""
        rows = [
            data.Row(['demo', '1', t, g or 'none', str(n), g, '', '', '', role, '10', 'reaction'])
            for n, (role, t, g) in enumerate(molecules, 1)
        ]
        p = self.UP | {k[1:]: v for k, v in up.items()}
        g = list(p)
        m = metrics.MoleculeModel(
            data.PathwayDB(files=[], source='original'),
            np.array([[p[x]] for x in g]),
            g,
            [(x, x) for x in g],
            np.array([[(level or {}).get(x, 5.0)] for x in g]),
        )
        r = metrics.score_rows(rows, m)
        return float(r['activity'][0, 0]), float(r['consistency'][0, 0])

    def check(self, molecules, activity, consistency, **k):
        a, c = self.score(molecules, **k)
        np.testing.assert_allclose((a, c), (activity, consistency), atol=1e-12)

    IN, OUT = ('input', 'protein', 'LL:1'), ('output', 'protein', 'LL:3')

    def test_single_protein(self):
        """Input 0.9, output 0.6: consistency = 0.9 * 0.6 + 0.1 * 0.4."""
        self.check([self.IN, self.OUT], 0.9, 0.58)

    def test_catalyst_and_inhibitor(self):
        """An enzyme or activator is needed, an inhibitor must be absent."""
        i, o = self.IN, self.OUT
        a = ('agent', 'protein', 'LL:4')
        b = ('inhibitor', 'protein', 'LL:2')
        self.check([i, a, o], 0.72, 0.72 * 0.6 + 0.28 * 0.4)
        self.check([i, b, o], 0.72, 0.72 * 0.6 + 0.28 * 0.4)
        x = 0.9 * 0.8 * (1 - 0.2)
        self.check([i, a, b, o], x, x * 0.6 + (1 - x) * 0.4)
        x = 0.9 * (1 - 0.2) * (1 - 0.3)
        self.check([i, b, ('inhibitor', 'protein', 'LL:7'), o], x, x * 0.6 + (1 - x) * 0.4)
        # inhibitor fully present: the interaction is off
        self.check([i, ('inhibitor', 'protein', 'LL:9'), o], 0, 0.4)
        # small molecules: present as input, not used as inhibitor
        self.check([i, ('input', 'compound', ''), o], 0.9, 0.58)
        self.check([i, ('inhibitor', 'compound', ''), o], 0.9, 0.58)
        self.check([i, ('output', 'compound', '')], 0.9, 0.9)

    def test_complex(self):
        """All parts are needed; an inhibiting complex works only when it is complete."""
        o = self.OUT
        self.check([('input', 'complex', 'LL:1,LL:4'), o], 0.72, 0.72 * 0.6 + 0.28 * 0.4)
        x = 0.9 * (1 - 0.8 * 0.5)
        self.check([self.IN, ('inhibitor', 'complex', 'LL:4,LL:5'), o], x, x * 0.6 + (1 - x) * 0.4)

    def test_family(self):
        """The member with the highest expression counts, whatever its probability."""
        o = self.OUT
        f = ('input', 'protein', '(LL:1|LL:2)')
        self.check([f, o], 0.9, 0.58, level={'1': 8.0, '2': 3.0})
        self.check([f, o], 0.2, 0.2 * 0.6 + 0.8 * 0.4, level={'1': 3.0, '2': 8.0})
        f = ('inhibitor', 'protein', '(LL:4|LL:2)')
        x = 0.9 * (1 - 0.2)
        self.check([self.IN, f, o], x, x * 0.6 + (1 - x) * 0.4, level={'2': 8.0})
        # a complex as member: the level of its least expressed part
        f = ('input', 'complex', '((LL:1,LL:4)|LL:5)')
        self.check([f, o], 0.5, 0.5, level={'1': 9.0, '4': 2.0, '5': 4.0})
        x = 0.9 * 0.8
        self.check([f, o], x, x * 0.6 + (1 - x) * 0.4, level={'1': 9.0, '4': 6.0, '5': 4.0})

    def test_gene_not_in_the_data(self):
        """It is skipped, not counted as 0. A measured count of 0 counts as 0."""
        i, o, none = self.IN, self.OUT, 'LL:99'
        self.check([i, ('agent', 'protein', none), o], 0.9, 0.58)
        self.check([i, ('inhibitor', 'protein', none), o], 0.9, 0.58)
        self.check([('input', 'complex', 'LL:1,' + none), o], 0.9, 0.58)
        self.check([('input', 'protein', f'(LL:2|{none})'), o], 0.2, 0.44)
        self.check([i, o, ('output', 'protein', none)], 0.9, 0.58)
        self.check([i, ('output', 'protein', none)], 0.9, np.nan)
        # nothing on the input side was measured: no score
        self.check([('input', 'protein', none), o], np.nan, np.nan)
        self.check([('input', 'compound', ''), ('agent', 'protein', none), o], np.nan, np.nan)
        # measured, count 0
        self.check([i, ('agent', 'protein', 'LL:8'), o], 0, 0.4, level={'8': 0.0})
        self.check([i, ('agent', 'complex', 'HUMAN:5,LL:4'), o], 0.72, 0.544)
        self.check([i, ('agent', 'complex', 'NOID:gag,LL:4'), o], 0.72, 0.544)
        self.check([i, ('agent', 'protein', 'NOID:gag'), o], 0.9, 0.58)

    def test_gene_in_two_molecules(self):
        """An enzyme that is also an input, or part of an input, is counted once."""
        i, o = self.IN, self.OUT
        self.check([i, ('agent', 'protein', 'LL:1'), o], 0.9, 0.58)
        self.check([i, ('agent', 'complex', 'LL:1,LL:4'), o], 0.72, 0.544)

    def test_gene_ids(self):
        for r, k in (
            (['ENSG00000141510.18', 'ENSG00000012048'], 1),
            (['TP53', 'BRCA1'], 2),
            (['7157', '672'], 3),
        ):
            z, _, kind, sp = data.map_rows(None, r)
            self.assertEqual((z, kind, sp), (['7157', '672'], data.ID_TYPES[k], 'human'))
        for r, z, sp in (
            (['ENSMUSG00000059552', 'ENSMUSG00000017146'], ['22059', '12189'], 'mouse'),
            (['ENSRNOG00000010756', 'ENSRNOG00000020701'], ['24842', '497672'], 'rat'),
            (['22059', '12189'], ['22059', '12189'], 'mouse'),
        ):
            self.assertEqual(data.map_rows(None, r)[0::3], (z, sp))
        self.assertEqual(data.map_rows(None, ['Trp53'], species='mouse')[0], ['22059'])
        self.assertRaises(
            ValueError, data.map_rows, None, ['ENSMUSG00000059552'], None, None, 'human'
        )
        self.assertEqual(
            data.links_for(['1', '1', '2', ''], list('abcd'), [0, 9, 1, 5]),
            [('b', '1'), ('c', '2')],
        )

    def test_entrez_in_all_steps(self):
        """One row per Entrez Gene ID; rows without one are left out; the seed has a default."""
        with tempfile.TemporaryDirectory() as d:
            f = Path(d) / 'c.txt'
            f.write_text(
                'gene\ta\tb\tc\td\n'
                'ENSG00000141510\t10\t20\t30\t40\n'
                'ENSG00000012048\t5\t50\t5\t50\n'
                'NOVEL1\t9\t9\t9\t9\n'
                'ENSG00000157764\t100\t120\t90\t80\n'
            )
            s = Session(n_jobs=1)
            self.assertEqual(s.seed, DEFAULT_SEED)
            s.load_counts(f)
            self.assertEqual(s.rows, ['7157', '672', '673'])
            self.assertEqual(s.symbols, ['TP53', 'BRCA1', 'BRAF'])
            self.assertEqual(s.Y[2].tolist(), [100, 120, 90, 80])
            self.assertIn('1 rows have none', ' '.join(s.remarks))
            s.normalize_all()
            s.save(['expression', 'gene_annotation'], d)
            self.assertEqual(
                [l.split('\t')[0] for l in open(Path(d) / 'expression_pathway_analysis.txt')],
                ['Entrez_ID', '7157', '672', '673'],
            )
            self.assertIn('NOVEL1\tNA\tNA\tNA\tNOVEL1\tNA\tno', (Path(d) / 'gene_annotation_used.txt').read_text())
            s.set_ids(use_entrez=False)
            self.assertEqual((len(s.rows), s.rows[2], len(s.links)), (4, 'NOVEL1', 3))
            self.assertIsNone(s.norm)

    def test_mouse_and_rat(self):
        """Same pathways as human, with orthologs; the species comes from the gene IDs."""
        n = None
        for k in data.SPECIES:
            db = data.PathwayDB(species=k)
            n = n or (len(db.names), len(db.by_intxn))
            self.assertEqual((len(db.names), len(db.by_intxn)), n)
            self.assertEqual(sum('-inferred' in x for x in db.names), 0 if k == 'human' else n[0])
        self.assertRaises(ValueError, data.PathwayDB, source='original', species='rat')
        from pathologist import pathfiles

        row = ['x(REACTOME)', '1', 'complex', 'c', '1', '', '', '', '', 'input', '1', '']
        T = [row[:5] + [g] + row[6:] for g in ('LL:7157,LL:672', 'NOID:gag', 'LL:999999999')]
        X = pathfiles.convert(T, 'mouse')
        self.assertEqual([x[5] for x in X], ['LL:22059,LL:12189', 'NOID:gag', 'HUMAN:999999999'])
        self.assertEqual(X[0][0], 'x(REACTOME-INFERRED)')

    def test_biocarta_corrections(self):
        from pathologist.pathfiles import fix_biocarta

        s = {'4790': 'NFKB1', '5970': 'RELA', '801': 'CALM1', '805': 'CALM2', '814': 'CAMK4'}
        self.assertEqual(fix_biocarta('NFkB', '(LL:4790|LL:5970)', s), 'LL:4790,LL:5970')
        self.assertEqual(
            fix_biocarta('CamKIV/CaM', 'LL:801,LL:805,LL:814', s), 'LL:814,(LL:801|LL:805)'
        )


class Memory(unittest.TestCase):
    """Nothing is written before save(); save() writes only what is named."""

    def tables_and_pictures(self, files):
        """Every table: tab-delimited, one line of column names, NA for missing numbers.
        Every picture: PNG, 300 dots per inch, the chosen width."""
        import struct

        for f in files:
            if f.suffix == '.txt':
                T = [l.split('\t') for l in f.read_text(encoding='utf-8').split('\n')[:-1]]
                self.assertGreater(len(T), 1, f)
                self.assertEqual({len(r) for r in T}, {len(T[0])}, f)
                self.assertTrue(
                    all(c and ' ' not in c for c in T[0]) and len(set(T[0])) == len(T[0]), f
                )
                self.assertFalse(any(c in ('nan', 'NaN') for r in T for c in r), f)
            else:
                b = f.read_bytes()
                self.assertEqual(b[1:4], b'PNG')
                i = b.index(b'pHYs')
                self.assertEqual(struct.unpack('>IIB', b[i + 4 : i + 13]), (11811, 11811, 1))
                self.assertEqual(struct.unpack('>I', b[16:20])[0], 2100, f)
        self.assertEqual(sum(f.suffix == ".png" for f in files), 16)

    def test_session(self):
        with tempfile.TemporaryDirectory() as d:
            here = os.getcwd()
            os.chdir(d)
            try:
                s = Session(seed=0, n_jobs=2)
                s.load_counts(
                    os.path.abspath(COUNTS) if os.path.isabs(COUNTS) else os.path.join(here, COUNTS)
                )
                s.updown().pathways(range(200))
                s.set_samples(os.path.join(here, EX, 'simulated_samples.txt'))
                s.normalize()
                for kind in ('class', 'value', 'survival'):
                    self.assertGreater(len(s.test(kind).names), 100)
                for level in ('pathway', 'gene'):
                    s.heatmap(level, percent=2)
                self.assertEqual(os.listdir(d), [])
                self.assertEqual(s.unsaved, set(s.available()) - {'pathway_check'})
                s.save(['udp', 'top_pathways_binary'], 'out')
                self.assertEqual(
                    sorted(os.listdir('out')),
                    [
                        'UDP.txt',
                        'run_info.txt',
                        'top_pathways_binary.txt',
                        'top_pathways_binary_first.png',
                        'top_pathways_binary_samples.txt',
                    ],
                )
                s.differential('B', 'A')
                s.deg_heatmap()
                s.keep_gene(0)
                n = s.names[0]
                s.keep_network(
                    network.safe_name(n),
                    network.Network(
                        network.add_levels(s.db, s.db.nums[s.db.names.index(n)]),
                        n,
                        s.model(),
                        s.cols,
                    ),
                )
                s.figure_width = 7
                f = s.save('all', 'all')
                self.tables_and_pictures(f)
                U, rows, cols = data.read_matrix('out/UDP.txt')
                np.testing.assert_allclose(U, s.U, atol=6e-7)
                self.assertTrue((U[s.Y == 0] == 0).all())
                self.assertRaises(ValueError, s.save, ['nonsense'], 'out')
                # other genes in the gene analysis: only its results are dropped
                s.normalize(low=50)
                have = set(s.available())
                self.assertFalse(have & {'deg', 'scatter_deg', 'heatmap_genes', 'qc_table'})
                self.assertLessEqual({'udp', 'activity', 'top_pathways_binary'}, have)
            finally:
                os.chdir(here)
                parallel.close()


class Heatmaps(unittest.TestCase):
    def test_blue_to_red_in_255_levels(self):
        c = (heatmap.color_scale()(np.arange(255))[:, :3] * 255).round().astype(int)
        self.assertEqual((heatmap.color_scale().N, len(np.unique(c, axis=0))), (255, 255))
        self.assertEqual(
            [list(c[i]) for i in (0, 127, 254)], [[0, 0, 255], [255, 255, 255], [255, 0, 0]]
        )
        self.assertTrue((np.diff(c[:, 0]) >= 0).all() and (np.diff(c[:, 2]) <= 0).all())

    def test_every_heatmap_uses_the_scale(self):
        from matplotlib.figure import Figure

        X = np.random.default_rng(0).random((12, 9))
        for k in (dict(), dict(standardize=True), dict(cluster=False)):
            fig = Figure()
            ax, *_ = heatmap.draw(fig, X, list('abcdefghijkl'), list('123456789'), **k)
            m = ax.collections[0].get_cmap()
            self.assertEqual((m.name, m.N), ('blue_white_red_255', 255))


class DifferentialGenes(unittest.TestCase):
    """deg_reference.txt: every 100th gene of the example data, B against A, as calculated once
    with the original edgeR and limma code: TMM factors of all genes, genes with a normalized
    count below 10 in 30 or more samples left out, voom, lmFit, eBayes."""

    def setUp(self):
        self.s = Session(seed=0, n_jobs=1)
        self.s.load_counts(os.path.join(EX, 'simulated_counts.txt'))
        self.s.set_samples(os.path.join(EX, 'simulated_samples.txt'))

    def test_equals_limma(self):
        d = self.s.differential('B', 'A')
        at = {n: i for i, n in enumerate(d.third)}
        L = [
            l.split('\t') for l in open(os.path.join(HERE, 'deg_reference.txt')).read().splitlines()
        ]
        self.assertEqual(L[0][1:], list(d.columns)[:6])
        for r in L[1:]:
            np.testing.assert_allclose(
                [d.columns[c][at[r[0]]] for c in L[0][1:]],
                [float(x) for x in r[1:]],
                rtol=1e-7,
                atol=1e-9,
            )
        self.assertEqual((d.info['genes_tested'], d.info['genes_filtered']), (3756, 244))

    def test_same_values_as_the_other_steps(self):
        """The test starts from the matrix of the sample QC and the gene heatmap."""
        d = self.s.differential('B', 'A')
        g = self.s.genes
        self.assertEqual(set(d.rows), set(g.rows))
        o = [self.s.cols.index(x) for x in d.samples]
        np.testing.assert_allclose(d.E, self.s.norm.logcpm[np.ix_(d.rows, o)], atol=1e-12)

    def test_direction_and_reverse(self):
        a = self.s.differential('B', 'A')
        b = self.s.differential('A', 'B')
        np.testing.assert_allclose(a.columns['logFC'], -b.columns['logFC'], atol=1e-9)
        self.assertEqual((a.direction() == 'up').sum(), (b.direction() == 'down').sum())
        X = self.s.deg_heatmap(30)['X']
        self.assertEqual(X.shape, (30, 60))

    def test_refused(self):
        self.assertRaises(ValueError, self.s.differential, 'B', 'B')
        self.assertRaises(ValueError, self.s.differential, 'B', 'C')
        self.assertRaises(ValueError, self.s.enrichment)


class Enrichment(unittest.TestCase):
    def setUp(self):
        r = np.random.default_rng(5)
        self.v = np.sort(r.normal(size=600))[::-1]
        self.g = [f'g{i}' for i in range(600)]
        self.sets = [
            set(self.g[i] for i in r.choice(150, 15, False)),
            set(self.g[600 - 1 - i] for i in r.choice(200, 25, False)),
        ] + [set(self.g[i] for i in r.choice(600, k, False)) for k in (10, 15, 15, 25, 40, 60)]
        self.n = [f's{i}' for i in range(len(self.sets))]

    def run_it(self, **k):
        return gsea.run(self.v, self.g, self.g, self.n, self.sets, **{'n_jobs': 1, **k})

    def test_scores_and_leading_edge(self):
        g = self.run_it()
        for i, n in enumerate(g.names):
            hit = np.array([x in self.sets[int(n[1:])] for x in self.g])
            w = abs(self.v) * hit
            c = np.cumsum(w) / w.sum() - np.cumsum(~hit) / (~hit).sum()
            k = np.argmax(abs(c))
            self.assertAlmostEqual(g.columns['enrichmentScore'][i], c[k], places=6)
            core = [self.g[j] for j in range(600) if hit[j] and (j <= k if c[k] > 0 else j >= k)]
            self.assertEqual(core, [g.genes[j] for j in g.core[i]])
            self.assertEqual(g.columns['Count'][i], len(core))
        self.assertGreater(g.columns['NES'][g.names.index('s0')], 1.5)
        self.assertLess(g.columns['NES'][g.names.index('s1')], -1.5)

    def test_p_values_against_plain_permutation(self):
        r = np.random.default_rng(1)
        a = np.round(abs(self.v) * 1e6)
        g = self.run_it()
        for i, n in enumerate(g.names):
            k = g.columns['setSize'][i]
            null = gsea._es(np.sort(np.argsort(r.random((40000, 600)), 1)[:, :k], 1), a, 600)
            e = g.columns['enrichmentScore'][i]
            s = null[null * e > 0]
            p = ((abs(s) >= abs(e)).sum() + 1) / (len(s) + 1)
            if p > 5e-4:
                self.assertLess(abs(np.log10(p / g.columns['pvalue'][i])), 0.45, n)
            else:
                self.assertLess(g.columns['pvalue'][i], 2e-3)

    def test_same_for_seed_and_workers(self):
        a, b, c = self.run_it(seed=3), self.run_it(seed=3, n_jobs=2), self.run_it(seed=4)
        parallel.close()
        np.testing.assert_array_equal(a.columns['pvalue'], b.columns['pvalue'])
        self.assertFalse((a.columns['pvalue'] == c.columns['pvalue']).all())

    def test_dot_plots(self):
        """Top sets without a significance limit; activated from bottom left to
        top right, suppressed from top left to bottom right; blue to red."""
        from matplotlib.figure import Figure

        g = self.run_it()
        for sign, w in ((1, 1), (-1, -1)):
            f = Figure(figsize=(9, 7))
            i = plots.gsea_dotplot(f, g, sign, 20)
            self.assertEqual(sorted(i), sorted(np.where(g.columns['NES'] * sign > 0)[0]))
            q = f.axes[0].collections[0]
            x = q.get_offsets()
            self.assertTrue((np.diff(x[:, 1]) > 0).all())
            self.assertTrue((np.diff(x[:, 0]) * w >= 0).all())
            self.assertEqual((q.get_cmap().name, q.get_cmap().N), ('blue_white_red_255', 255))
        self.assertEqual(len(g.top(1, 2)), 2)


class Tests(unittest.TestCase):
    def test_bonferroni_counts_tested_rows_only(self):
        np.testing.assert_allclose(
            analysis.bonferroni(np.array([0.01, np.nan, 0.5, 0.02]), np.array([1, 1, 1, 2])),
            [0.02, np.nan, 1, 0.02],
        )

    def test_survival_rows_equal_single_tests(self):
        rng = np.random.default_rng(3)
        X = rng.normal(size=(40, 50))
        t = np.round(rng.exponential(20, 50)) + 1
        c = rng.binomial(1, 0.3, 50)
        r = analysis.survival(
            X,
            ['g%d' % i for i in range(40)],
            np.ones(40),
            t,
            c,
            np.ones(50, bool),
            range(50),
            n_jobs=1,
        )
        for k, i in enumerate(r.order):
            g = r.extra['groups'][i]
            if g[0]:
                h = g == 1
                b, se, p = analysis.coxph(X[i], t, c)
                self.assertAlmostEqual(
                    analysis.logrank(t[h], c[h], t[~h], c[~h])[0],
                    r.columns['P_logrank'][k],
                    places=12,
                )
                self.assertAlmostEqual(np.exp(b), r.columns['Hazard_ratio'][k], places=8)
                self.assertAlmostEqual(p, r.columns['P_Cox'][k], places=10)


class Annotation(unittest.TestCase):
    """Own pathway and gene annotation files (small files written here)."""

    KGML = """<?xml version="1.0"?><!DOCTYPE pathway SYSTEM "x.dtd"><pathway name="path:hsa1" title="Toy">
<entry id="1" name="hsa:7157" type="gene"><graphics name="TP53, P53"/></entry><entry id="2" name="hsa:4193 hsa:4194" type="gene" reaction="rn:R1"><graphics name="MDM2..."/></entry>
<entry id="3" name="hsa:595" type="gene" reaction="rn:R1"><graphics name="CCND1"/></entry><entry id="4" name="cpd:C1" type="compound"><graphics name="C1"/></entry><entry id="5" name="cpd:C2" type="compound"><graphics name="C2"/></entry>
<relation entry1="2" entry2="1" type="PPrel"><subtype name="inhibition" value="--|"/><subtype name="ubiquitination" value="+u"/></relation><relation entry1="1" entry2="2" type="GErel"><subtype name="expression" value="-->"/></relation>
<reaction id="9" name="rn:R1" type="irreversible"><substrate id="4" name="cpd:C1"/><product id="5" name="cpd:C2"/></reaction></pathway>"""
    BIOPAX = (
        """<?xml version="1.0"?><rdf:RDF xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#" xmlns:bp="http://www.biopax.org/release/biopax-level3.owl#" xml:base="http://t">
<bp:Pathway rdf:ID="P"><bp:displayName>Toy path</bp:displayName><bp:pathwayComponent rdf:resource="#R"/></bp:Pathway>
<bp:BiochemicalReaction rdf:ID="R"><bp:left rdf:resource="#A"/><bp:right rdf:resource="#B"/></bp:BiochemicalReaction>
<bp:Catalysis rdf:ID="C1"><bp:controller rdf:resource="#E1"/><bp:controlled rdf:resource="#R"/><bp:controlType>ACTIVATION</bp:controlType></bp:Catalysis><bp:Catalysis rdf:ID="C2"><bp:controller rdf:resource="#E2"/><bp:controlled rdf:resource="#R"/><bp:controlType>ACTIVATION</bp:controlType></bp:Catalysis>
<bp:Control rdf:ID="C3"><bp:controller rdf:resource="#I"/><bp:controlled rdf:resource="#R"/><bp:controlType>INHIBITION</bp:controlType></bp:Control>
<bp:SmallMolecule rdf:ID="A"><bp:displayName>a</bp:displayName></bp:SmallMolecule><bp:SmallMolecule rdf:ID="B"><bp:displayName>b</bp:displayName></bp:SmallMolecule>
"""
        + ''.join(
            '<bp:Protein'
            f' rdf:ID="{i}"><bp:displayName>{i}</bp:displayName><bp:entityReference><bp:ProteinReference'
            f' rdf:ID="{i}r"><bp:xref><bp:UnificationXref'
            f' rdf:ID="{i}x"><bp:db>uniprot</bp:db><bp:id>{u}</bp:id></bp:UnificationXref></bp:xref></bp:ProteinReference></bp:entityReference></bp:Protein>'
            for i, u in (('E1', 'P04637'), ('E2', 'Q00987'), ('I', 'P24385'))
        )
        + '</rdf:RDF>'
    )

    def rows(self, text, name, **k):
        from pathologist import annotation

        with tempfile.TemporaryDirectory() as d:
            f = Path(d) / name
            f.write_text(text)
            return annotation.read_pathways(
                f, {'7157': 'TP53', '4193': 'MDM2', '4194': 'MDM4', '595': 'CCND1'}, **k
            )[: 2 if len(k) == 0 else 3]

    def test_kegg_roles(self):
        R, kind = self.rows(self.KGML, 'a.xml')
        self.assertEqual(kind, 'KEGG KGML')
        I = {}
        for r in R:
            I.setdefault(r[10], {}).setdefault(r[9], []).append(r[3])
        self.assertEqual(I['1'], {'input': ['C1'], 'output': ['C2'], 'agent': ['MDM2,MDM4']})
        # alternative enzymes: one interaction each
        self.assertEqual(I['2']['agent'], ['CCND1'])
        self.assertEqual(
            I['3'], {'input': ['TP53'], 'output': ['TP53'], 'inhibitor': ['MDM2,MDM4']}
        )
        self.assertEqual(I['4'], {'input': ['dna'], 'output': ['MDM2,MDM4'], 'agent': ['TP53']})

    def test_biopax_roles(self):
        R, kind = self.rows(self.BIOPAX, 'a.owl')
        self.assertEqual(kind, 'BioPAX Level 3')
        I = {}
        for r in R:
            I.setdefault(r[10], {}).setdefault(r[9], []).append((r[3], r[5]))
        self.assertEqual(
            I['1'],
            {
                'input': [('a', '')],
                'agent': [('E1', 'NOID:E1')],
                'inhibitor': [('I', 'NOID:I')],
                'output': [('b', '')],
            },
        )
        self.assertEqual(I['2']['agent'], [('E2', 'NOID:E2')])
        self.assertEqual(R[0][0], 'Toy path(BIOPAX)')

    def test_genes_by_symbol(self):
        """A UniProt number is not used; the present symbol beside it is. An old name can be
        the symbol of another gene. Identical genes of one protein are a family."""
        t = self.BIOPAX
        for i, names in (
            ('E1', ['UniProt:P04637 TP53', 'MDM4']),
            ('E2', ['UniProt:P62805 H4C1', 'H4C1', 'H4FA', 'H4C2', 'MDM2']),
            ('I', ['UniProt:X00000 OLDNAME', 'CCND1']),
        ):
            t = t.replace(
                f'<bp:ProteinReference rdf:ID="{i}r">',
                f'<bp:ProteinReference rdf:ID="{i}r">'
                + ''.join(f'<bp:name>{n}</bp:name>' for n in names),
            )
        g = {'TP53': '7157', 'MDM2': '4193', 'MDM4': '4194', 'CCND1': '595'}
        R = self.rows(t, 'a.owl', entrez_of=g | {'H4C1': '8359', 'H4C2': '8366'})[0]
        self.assertEqual(
            {r[3]: r[5] for r in R if r[5]},
            {'E1': 'LL:7157', 'E2': '(LL:8359|LL:8366)', 'I': 'NOID:OLDNAME'},
        )

    def test_used_by_all_steps(self):
        with tempfile.TemporaryDirectory() as d:
            f = Path(d) / 'a.xml'
            f.write_text(self.KGML)
            db = data.PathwayDB(files=[f], keep=False)
            self.assertEqual(db.names, ['toy(kegg)'])
            self.assertEqual(db.gene_sets()[1], [{7157, 4193, 4194, 595}])
            p = Path(d) / 'b.txt'
            data.write_database(p, db)
            self.assertEqual(len(data.PathwayDB(files=[p], keep=False).rows), len(db.rows))
            g = Path(d) / 'g.gtf'
            g.write_text(
                '1\tx\tgene\t1\t2\t.\t+\t.\tgene_id "ENSG00000141510.18"; gene_name "TP53";\n'
            )
            self.assertEqual(data.map_rows(str(g), ['ENSG00000141510'])[:2], (['7157'], ['TP53']))


class NewDatabase(unittest.TestCase):
    """Complexes and families in the gene column, Reactome rule, files made from KEGG,
    ComBat (new in 2026.7)."""

    B = Annotation.BIOPAX[: Annotation.BIOPAX.index('<bp:Pathway ')]

    def test_gene_structure(self):
        """A comma: all parts are needed. (a|b): the member with the highest level; without
        expression values the one with the highest probability."""
        ids = ['5', '7', '8']
        m = metrics.MoleculeModel(
            data.PathwayDB(files=[], source='original'),
            np.array([[0.5], [0.4], [0.2]]),
            ids,
            [(x, x) for x in ids],
        )
        p = lambda k: float(m.prob('protein', k)[0])
        self.assertAlmostEqual(p('LL:5,LL:7'), 0.2)
        self.assertAlmostEqual(p('(LL:7|LL:8)'), 0.4)
        self.assertAlmostEqual(p('LL:5,(LL:7|LL:8)'), 0.5 * 0.4)
        self.assertAlmostEqual(p('LL:5,(LL:7|(LL:5,LL:8))'), 0.5 * 0.4)
        self.assertAlmostEqual(p('(LL:7|LL:99)'), 0.4)
        self.assertTrue(np.isnan(p('(LL:98|LL:99)')))

    def pathway_file(self, source='Reactome', base='http://www.reactome.org/biopax/96/48887#'):
        R = lambda i: (
            f'<bp:BiochemicalReaction rdf:ID="R{i}"><bp:left rdf:resource="#A"/><bp:right'
            ' rdf:resource="#E1"/></bp:BiochemicalReaction>'
        )
        P = (
            lambda i, c: (
                f'<bp:Pathway rdf:ID="P{i}"><bp:displayName>path {i}</bp:displayName><bp:dataSource'
                ' rdf:resource="#S"/>'
            )
            + ''.join(f'<bp:pathwayComponent rdf:resource="#{x}"/>' for x in c)
            + '</bp:Pathway>'
        )
        M = Annotation.BIOPAX
        mol = M[M.index('<bp:SmallMolecule') : M.index('</rdf:RDF>')]
        return (
            M[: M.index('<rdf:RDF')]
            + '<rdf:RDF xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#"'
            ' xmlns:bp="http://www.biopax.org/release/biopax-level3.owl#"'
            f' xml:base="{base}"><bp:Provenance'
            f' rdf:ID="S"><bp:displayName>{source}</bp:displayName></bp:Provenance>'
            + ''.join(R(i) for i in range(1, 6))
            + P(1, ['R1'])
            + P(2, ['R2', 'P1'])
            + P(3, ['P1', 'P2'])
            + P(4, ['R4', 'P1', 'P2', 'P5'])
            + P(5, ['R5'])
            + mol
            + '</rdf:RDF>'
        )

    def test_reactome_rule(self):
        rows = Annotation.rows
        X, _, info = rows(self, self.pathway_file(), 'r.owl', max_sub=2)
        names = {r[0] for r in X}
        self.assertEqual(names, {'path 1(REACTOME)', 'path 2(REACTOME)', 'path 5(REACTOME)'})
        self.assertEqual((info['no_reaction'], info['too_many']), (1, 1))
        # its own reaction and the one of path 1
        self.assertEqual(len({r[10] for r in X if r[0][:6] == 'path 2'}), 2)
        # the sections of diseases and drugs, with everything inside
        X, _, info = rows(
            self, self.pathway_file().replace('path 2<', 'Disease<'), 'r.owl', max_sub=2
        )
        self.assertEqual({r[0] for r in X}, {'path 5(REACTOME)'})
        self.assertEqual(info['section'], 2)
        self.assertEqual(
            len({r[0] for r in rows(self, self.pathway_file(), 'r.owl', max_sub=None)[0]}), 5
        )
        self.assertEqual(
            len({r[0] for r in rows(self, self.pathway_file(), 'r.owl', max_sub=3)[0]}), 4
        )

    def test_kegg_from_pathway_commons(self):
        """All enzymes in one Catalysis without a sign: alternatives that activate."""
        t = self.pathway_file('KEGG', 'http://pathwaycommons.org/pc12/').replace(
            '</rdf:RDF>',
            '<bp:Catalysis rdf:ID="C"><bp:controller rdf:resource="#E1"/><bp:controller'
            ' rdf:resource="#E2"/><bp:controlled rdf:resource="#R1"/></bp:Catalysis></rdf:RDF>',
        )
        X = Annotation.rows(self, t, 'k.owl')[0]
        I = {}
        for r in X:
            if r[0] == 'path 1(KEGG)' and r[9] == 'agent':
                I.setdefault(r[10], []).append(r[3])
        self.assertEqual(sorted(map(tuple, I.values())), [('E1',), ('E2',)])
        self.assertEqual(len({r[0] for r in X}), 5)

    def test_biopax_copy(self):
        from pathologist import annotation, pathfiles

        T = [
            ['toy(BIOCARTA)', '1', t, n, str(i), g, '', '', 'nucleus', r, k, 'reaction']
            for i, (t, n, g, r, k) in enumerate((
                ('compound', 'ATP', '', 'input', '1'),
                ('complex', 'AB', 'LL:7157,LL:4193', 'agent', '1'),
                ('protein', 'MDM4', 'LL:4194', 'inhibitor', '1'),
                ('protein', 'F', '(LL:595|LL:4193)', 'output', '1'),
            ))
        ]
        with tempfile.TemporaryDirectory() as d:
            f = Path(d) / 'b.owl.gz'
            pathfiles.write_biopax(f, T, 'BioCarta')
            X = annotation.read_pathways(
                f, {'7157': 'TP53', '4193': 'MDM2', '4194': 'MDM4', '595': 'CCND1'}
            )[0]
        self.assertEqual(
            sorted((r[0], r[2], r[3], r[5], r[8], r[9]) for r in X),
            sorted((r[0], r[2], r[3], r[5], r[8], r[9]) for r in T),
        )

    def test_combat(self):
        """Against the formulas of the sva function, written out gene by gene."""
        from pathologist import batch

        r = np.random.default_rng(3)
        b = np.repeat([0, 1], [5, 7])
        c = np.arange(12) % 2
        X = (
            r.normal(5, 2, (80, 1))
            + r.normal(0, 1, (80, 2))[:, b]
            + r.normal(0, 1, (80, 12)) * r.uniform(0.5, 2, (80, 2))[:, b]
        )
        on = r.random(X.shape) > 0.1
        on[:, [0, 1, 5, 6]] = True
        g = np.zeros((80, 2))
        d = np.zeros((80, 2))
        Z = np.zeros(X.shape)
        M = np.zeros(X.shape)
        sd = np.zeros(80)
        D = np.column_stack([b == 0, b == 1, c]).astype(float)
        for i in range(80):
            k = on[i]
            h = np.linalg.lstsq(D[k], X[i, k], rcond=None)[0]
            e = X[i, k] - D[k] @ h
            sd[i] = e.std(ddof=1)
            M[i] = (5 * h[0] + 7 * h[1]) / 12 + c * h[2]
            Z[i] = (X[i] - M[i]) / sd[i]
            g[i] = [Z[i, k & (b == j)].mean() for j in (0, 1)]
            d[i] = [Z[i, k & (b == j)].var(ddof=1) for j in (0, 1)]
        out = np.empty(X.shape)
        for j in (0, 1):
            gb, t2, m, s2 = g[:, j].mean(), g[:, j].var(ddof=1), d[:, j].mean(), d[:, j].var(ddof=1)
            A, B = (2 * s2 + m * m) / s2, (m * s2 + m**3) / s2
            k = on & (b == j)
            n = k.sum(1)
            u, v = g[:, j], d[:, j]
            for _ in range(500):
                u = (t2 * n * g[:, j] + v * gb) / (t2 * n + v)
                v = (0.5 * (k * (Z - u[:, None]) ** 2).sum(1) + B) / (n / 2 + A - 1)
            out[:, b == j] = ((Z - u[:, None]) / np.sqrt(v)[:, None] * sd[:, None] + M)[:, b == j]
        Y, *_, keep = batch.combat_log(X, on, b, c)
        self.assertTrue(keep.all())
        self.assertLess(abs(Y - out)[on].max(), 1e-2 * sd.max())
        R = batch.combat_log(X, on, b, c, reference='1')[0]
        self.assertTrue((R[on & (b == 1)] == X[on & (b == 1)]).all())
        N = batch.combat_log(X, on, b, c, parametric=False)[0]
        self.assertGreater(np.corrcoef(N[on], Y[on])[0, 1], 0.99)
        self.assertRaises(ValueError, batch.combat_log, X, on, b, c, True, False, 'x')


class Samples(unittest.TestCase):
    """Sample metadata, designation of the condition, sample QC."""

    def session(self):
        from pathologist.session import Session

        r = np.random.default_rng(1)
        m = r.gamma(2, 200, 300)
        X = r.poisson(m[:, None] * np.ones(12))
        X[:40, 6:] *= 8
        X[250:, 3] = 0
        d = tempfile.TemporaryDirectory()
        f = Path(d.name) / 'c.txt'
        f.write_text(
            'gene\t'
            + '\t'.join(f's{i}' for i in range(12))
            + '\n'
            + ''.join(f'{i + 1}\t' + '\t'.join(map(str, v)) + '\n' for i, v in enumerate(X))
        )
        g = Path(d.name) / 'm.csv'
        g.write_text(
            'Batch,id,Arm,Age\n'
            + ''.join(
                f'b{i % 3},s{i},{"ctrl" if i < 6 else "drug"},{40 + i}\n'
                for i in reversed(range(12))
            )
        )
        s = Session(0, 1)
        s.load_counts(f, data.ID_TYPES[3])
        return d, s, g

    def test_metadata_and_condition(self):
        d, s, g = self.session()
        s.set_samples(g)
        self.assertEqual(list(s.meta), ['Batch', 'Arm', 'Age'])
        self.assertEqual(s.meta['Age'][0], '40')
        self.assertEqual(s.S['Class'], [])
        s.designate('Condition', 'Arm')
        s.designate('Value', 'Age')
        self.assertEqual(s.S['Class'], ['ctrl'] * 6 + ['drug'] * 6)
        self.assertEqual(s.S['Value'][3], 43.0)
        with self.assertRaises(ValueError):
            s.designate('Value', 'Batch')
        s.name_condition('pilot', [0, 1])
        self.assertEqual(s.S['Class'][:3], ['pilot', 'pilot', 'ctrl'])
        s.designate('Condition', 'Arm')
        s.differential('drug', 'ctrl')
        self.assertGreater((s.deg.direction() == 'up').sum(), 30)
        d.cleanup()

    def test_metadata_before_counts(self):
        d, s, g = self.session()
        c = Path(d.name) / 'c.txt'
        s.clear()
        s.set_samples(g)
        self.assertEqual(s.meta_wait['columns'], ['Batch', 'id', 'Arm', 'Age'])
        s.designate('Condition', 'Arm')
        s.load_counts(c, data.ID_TYPES[3])
        self.assertIsNone(s.meta_wait)
        self.assertEqual(s.S['Class'], ['ctrl'] * 6 + ['drug'] * 6)
        s.load_counts(c, data.ID_TYPES[3])
        # the same samples keep their metadata
        self.assertEqual((s.S['Class'][11], s.meta['Age'][11]), ('drug', '51'))
        g.write_text(g.read_text().replace(',s', ',x'))
        s.clear()
        s.set_samples(g)
        s.load_counts(c, data.ID_TYPES[3])
        self.assertEqual((s.meta, s.S['Class'], s.meta_wait), ({}, [], None))
        self.assertTrue(any('does not fit' in r for r in s.remarks))
        d.cleanup()

    def test_batch(self):
        from pathologist import batch

        r = np.random.default_rng(4)
        n, G = 24, 400
        b = np.arange(n) % 2
        c = np.arange(n) // 2 % 2
        m = np.exp(r.normal(4, 1.5, G))
        e = r.normal(0, 1, G)
        h = np.where(np.arange(G) < 60, 1.5, 0)
        mu = m[:, None] * np.exp(np.outer(e, b) + np.outer(h, c))
        Y = r.negative_binomial(8, 8 / (8 + mu)).astype(float)
        Y[0, b == 0] = 0
        k = m > 30
        k[0] = False
        for fn in (batch.combat, batch.factors, batch.combat_seq):
            Z, F, _, keep = fn(Y, b, c)[:4]
            self.assertTrue(((Z == 0) == (Y == 0)).all())
            self.assertTrue((Z == np.round(Z)).all())
            self.assertFalse(keep[0])
            self.assertTrue((Z[0] == Y[0]).all())
            self.assertGreater(np.corrcoef((F[:, 1] - F[:, 0])[k], e[k])[0, 1], 0.95)
            L = lambda X, g: (lambda v: v - np.median(v))(
                np.log2((X[k] / X.sum(0))[:, g == 1].mean(1) / (X[k] / X.sum(0))[:, g == 0].mean(1))
            )
            # library sizes stay as they are; self.assertLess(abs(np.median(L(Z, c)[:20]) - 1.5 / np.log(2)), .4)
            self.assertLess(abs(L(Z, b)).mean(), 0.25 * abs(L(Y, b)).mean())
        # no batch effect: hardly any change
        self.assertLess(
            np.nanmax(
                abs(
                    batch.factors(r.negative_binomial(8, 8 / (8 + np.outer(m, np.ones(n)))), b, c)[
                        1
                    ]
                )
            ),
            0.25,
        )
        P = np.outer(m, np.ones(n)).round() + 1
        P[5] = np.where(b == c, 50, 0)
        # batch and condition cannot be told apart in this gene
        self.assertFalse(batch.factors(P * r.integers(1, 3, P.shape), b, c)[3][5])
        for p, q in ((0.3, 40.0), (0.999, 3.0), (0.5, 2e4)):  # quantiles against scipy
            from scipy.stats import nbinom

            self.assertEqual(
                batch.nb_quantile(np.array([p]), np.array([q]), np.array([0.2]), np.array([1.0]))[
                    0
                ],
                nbinom.ppf(p, 5, 5 / (5 + q)),
            )
        with self.assertRaisesRegex(ValueError, 'No method can correct this'):
            batch.check(b, b)
        with self.assertRaisesRegex(ValueError, 'would remove the difference'):
            batch.separable(b, b, False)
        l = Y.sum(0) * normalize.tmm_factors(Y)
        u = np.where(normalize.gene_filter(normalize.normalized_counts(Y, l), 12)[0])[0]
        a = [u, list(map(str, range(G))), *([[''] * G] * 2), list(range(n))]
        Y = Y[u]
        d = limma.deg(Y, l, 2 - c, *a, batch=b)
        X = limma.batch_design(2 - c, b)
        i = int(np.argsort(d.rows)[100])
        w = limma.voom_weights(Y, l, 2 - c, None, X)
        j = 100
        A = X * np.sqrt(w[1][j])[:, None]
        q = np.linalg.lstsq(A, w[0][j] * np.sqrt(w[1][j]), rcond=None)[0]
        self.assertAlmostEqual(q[0] - q[1], d.columns['logFC'][i], places=9)
        one = limma.deg(Y, l, 2 - c, *a, batch=['x'] * n)
        non = limma.deg(Y, l, 2 - c, *a)
        self.assertTrue((one.columns['t'] == non.columns['t']).all())

    def test_batch_equal_to_condition(self):
        """Refused with and without the condition in the model; samples that link the batches
        make the correction possible."""
        from pathologist import batch

        r = np.random.default_rng(1)
        G = 600
        change = np.where(np.arange(G) < 60, np.where(np.arange(G) % 2, 1.6, -1.6), 0)
        shift, base, ref = r.normal(0, 0.8, G), r.uniform(4, 10, G), r.normal(0, 1, G)

        def counts(b, g):
            b, g = np.array(b), np.array(g)
            m = base[:, None] + np.outer(shift, b == 'b2') + np.outer(change, g == 'treated')
            m += np.outer(ref, g == 'reference') + r.normal(0, 0.25, (G, len(b)))
            return r.poisson(2**m).astype(float)

        b, g = ['b1'] * 8 + ['b2'] * 8, ['control'] * 8 + ['treated'] * 8
        s = Session(n_jobs=1)
        def load(d, Y, b, g):
            n = [f'S{i}' for i in range(len(b))]
            p, q = Path(d) / 'counts.txt', Path(d) / 'samples.csv'
            rows = ['\t'.join([str(i + 1), *(f'{v:.0f}' for v in y)]) for i, y in enumerate(Y)]
            p.write_text('\n'.join(['\t'.join(['gene', *n]), *rows]))
            q.write_text('\n'.join(['sample,Arm,Run', *map(','.join, zip(n, g, b))]))
            return Session(n_jobs=1).load_counts(p).set_samples(q).designate('Condition', 'Arm')

        with tempfile.TemporaryDirectory() as d:
            s = load(d, counts(b, g), b, g)
        for keep in (True, False):
            with self.assertRaisesRegex(ValueError, 'b1: control; b2: treated'):
                s.correct_batch('Run', keep)
        self.assertIsNone(s.batch)
        b = ['b1'] * 14 + ['b2'] * 14
        g = (['control'] * 8 + ['reference'] * 6) + (['treated'] * 8 + ['reference'] * 6)
        batch.check(b, g)
        Y = counts(b, g)
        g = np.array(g)
        err = []
        for X in (Y, batch.combat(Y, b, list(g))[0]):
            E = normalize.normalize_counts(X).logcpm
            d = E[:, g == 'treated'].mean(1) - E[:, g == 'control'].mean(1)
            err.append(np.sqrt(((d - change) ** 2).mean()))
        self.assertLess(err[1], 0.5 * err[0])
        with tempfile.TemporaryDirectory() as d:
            s = load(d, Y, b, g)
            s.normalize()
            s.correct_batch('Run')
            s.normalize()
            self.assertIn('share no batch', s.differential('treated', 'control', use_batch='corrected').info['batch'])
            with self.assertRaisesRegex(ValueError, 'share no batch'):
                s.differential('treated', 'control', use_batch='model')

    def test_batch_in_session(self):
        d, s, g = self.session()
        s.set_samples(g)
        s.designate('Condition', 'Arm')
        s.set_batch('Batch')
        y = s.Y.copy()
        s.correct_batch()
        self.assertTrue((s.Y == y).all())
        self.assertTrue(((s.counts == 0) == (y == 0)).all())
        s.normalize()
        self.assertTrue((s.norm.library == s.batch.counts.sum(0)).all())
        s.updown(gamma2.Settings(min_size=3, size_unit='samples', seed=s.seed))
        self.assertTrue((s.U[y == 0] == 0).all())
        self.assertEqual(s.differential('drug', 'ctrl').info['batch'], 'in the model')
        self.assertEqual(
            s.differential('drug', 'ctrl', use_batch='corrected').info['batch'], 'corrected counts'
        )
        self.assertEqual(s.differential('drug', 'ctrl', use_batch='no').info['batch'], 'not used')
        self.assertFalse(s.batch_changed())
        s.designate('Condition', 'Batch')
        self.assertTrue(s.batch_changed())
        s.undo_batch()
        self.assertIs(s.counts, s.Y)
        self.assertIsNone(s.norm)
        self.assertNotIn('batch_counts', s.available())
        self.assertRaises(ValueError, s.set_batch, 'nothing')
        d.cleanup()

    def test_qc(self):
        d, s, g = self.session()
        s.set_samples(g)
        s.designate('Condition', 'Arm')
        s.normalize(low=0, size=12)
        q = s.sample_qc(200)
        X = s.genes.norm.expression
        self.assertAlmostEqual(q.similarity[0, 5], np.corrcoef(X[:, 0], X[:, 5])[0, 1], places=12)
        self.assertAlmostEqual(q.share.sum(), 1, places=9)
        self.assertIn('few genes found', q.flags[3])
        self.assertEqual(q.scores.shape, (12, 11))
        M = X[q.genes] - X[q.genes].mean(1, keepdims=True)
        self.assertTrue(np.allclose(q.scores @ q.scores.T, M.T @ M))
        r = {(c, i): v for c, i, _, v, _ in q.links}
        self.assertGreater(max(r['Condition', 1], r['Condition', 2]), 0.8)
        s.normalize(low=0, size=12)
        self.assertIsNotNone(s.qc)  # the same genes
        s.normalize()
        self.assertIsNone(s.qc)
        d.cleanup()


class Calculation(unittest.TestCase):
    def test_formulas_of_the_article(self):
        """Figure 1: genes A and B make gene C. Activity = p(A) p(B),
        consistency = Activity p(C) + (1 - Activity)(1 - p(C))."""
        row = lambda g, k, role: data.Row(
            ['Figure 1', '1', 'protein', g, str(k), f'LL:{k}', '', '', '', role, '1', '']
        )
        rows = [row('A', 1, 'input'), row('B', 2, 'agent'), row('C', 3, 'output')]
        U = np.random.default_rng(6).random((3, 500))
        db = None
        links = [('A', '1'), ('B', '2'), ('C', '3')]
        s = metrics.score_rows(rows, metrics.MoleculeModel(db, U, ['A', 'B', 'C'], links, None))
        a = U[0] * U[1]
        np.testing.assert_allclose(s['activity'][0], a, rtol=1e-14)
        np.testing.assert_allclose(s['consistency'][0], a * U[2] + (1 - a) * (1 - U[2]), rtol=1e-14)

    def test_worked_examples(self):
        """Results by hand, by the steps and by the program are equal."""
        r, bad = explain.examples()
        self.assertEqual((len(r), bad), (19, 0))
        by = {x[0]: x for x in r}
        x = by['Activator and inhibitor together']
        self.assertEqual(x[1], '0.9 x 0.8 x (1 - 0.2)')
        self.assertAlmostEqual(x[3], 0.576)
        self.assertAlmostEqual(x[6], 0.5152)

    def test_steps_of_a_real_pathway(self):
        s = Session(n_jobs=1)
        s.load_counts(COUNTS).normalize().updown()
        s.pathways([5, 900, 2000])
        for k, n in enumerate(s.names):
            for j in (0, 31):
                r, d = s.explain(n, s.cols[j])
                self.assertLess(d, 1e-12)
                np.testing.assert_allclose(r[-1][2:5:2], [s.A[k, j], s.C[k, j]], atol=1e-12)
        with tempfile.TemporaryDirectory() as t:
            s.save(['calculation'], t)
            h = (Path(t) / 'pathway_calculation.txt').read_text().split('\n')[0].split('\t')
            self.assertEqual(h, ['Pathway', 'Sample', *explain.HEAD])


class GeneTable(unittest.TestCase):
    """Chromosome, Ensembl ID, Entrez ID, symbol and description of every gene."""

    def test_three_species(self):
        for sp, want in (
            ('human', ('17', 'ENSG00000141510', '7157', 'TP53', 'tumor protein p53')),
            ('mouse', ('11', 'ENSMUSG00000059552', '22059', 'Trp53')),
            ('rat', ('10', 'ENSRNOG00000010756', '24842', 'Tp53', 'tumor protein p53')),
        ):
            for name in want[1:4]:
                z, y, kind, _ = data.map_rows(None, [name], species=sp)
                g = data.describe([name], z, y, kind, sp)[0]
                self.assertEqual(g[: len(want)], want)
            T = data.gene_rows(species=sp)
            self.assertFalse([g for g in T if not g[0] or not g[1]])

    def test_unknown_rows_and_own_files(self):
        z, y, kind, sp = data.map_rows(None, ['TP53', 'my_gene'])
        self.assertEqual(data.describe(['TP53', 'my_gene'], z, y, kind, sp)[1], ('', '', '', 'my_gene', ''))
        with tempfile.TemporaryDirectory() as t:
            f = Path(t) / 'a.txt'
            f.write_text(
                'id\tentrez\tchr\tdescription\ng1\t7157\tchr9\town text\ng2\t672\t\t\n'
            )
            z, y, kind, sp = data.map_rows(str(f), ['g1', 'g2'])
            self.assertEqual(
                data.describe(['g1', 'g2'], z, y, kind, sp),
                [
                    ('9', 'ENSG00000141510', '7157', 'TP53', 'own text'),
                    ('17', 'ENSG00000012048', '672', 'BRCA1', 'BRCA1 DNA repair associated'),
                ],
            )

    def test_columns_of_the_gene_files(self):
        s = Session(n_jobs=1)
        s.load_counts(os.path.join(EX, 'simulated_counts.txt'))
        s.set_samples(os.path.join(EX, 'simulated_samples.txt'))
        d = s.differential('B', 'A')
        with tempfile.TemporaryDirectory() as t:
            s.save(['deg', 'gene_annotation', 'gene_filter'], t)
            read = lambda n: [x.split('\t') for x in (Path(t) / n).read_text().splitlines()]
            want = data.GENE_HEAD + ['AveExp', 'log2FC', 'stats', 'p_value', 'p_adj']
            T = read('deg_results.txt')
            self.assertEqual((T[0], len(T) - 1), (want, len(d.names)))
            self.assertEqual({len(q) for q in T}, {10})
            for j, c in ((5, 'AveExpr'), (6, 'logFC'), (7, 't'), (8, 'P.Value'), (9, 'adj.P.Val')):
                np.testing.assert_allclose(
                    [float(q[j]) for q in T[1:]], d.columns[c], rtol=1e-4, atol=1e-9
                )
            self.assertEqual(read('gene_filter.txt')[0][:5], data.GENE_HEAD)
            self.assertEqual(read('gene_annotation_used.txt')[0][1:6], data.GENE_HEAD)


class Categories(unittest.TestCase):
    def test_every_pathway_has_one(self):
        for sp in data.SPECIES:
            db = data.PathwayDB(species=sp)
            C = [db.category(n) for n in db.names]
            self.assertEqual(C.count(categories.NONE), 0)
        T = categories.rows()
        self.assertEqual(len(T), 2302)
        self.assertEqual(
            Counter(r[0] for r in T), {'Reactome': 1563, 'NCI/Nature': 221, 'BioCarta': 272, 'KEGG': 246}
        )
        top = {c for r in T if r[0] == 'Reactome' for c in r[2].split('; ')}
        self.assertLessEqual({r[2] for r in T if r[0] in ('NCI/Nature', 'BioCarta')}, top)
        self.assertFalse({c for r in T for c in r[2].split('; ')} & {'Disease', 'Human Diseases'})

    def test_own_files(self):
        self.assertEqual(categories.of('something new(OWN)'), categories.NONE)
        self.assertEqual(categories.of('Apoptosis(KEGG-INFERRED)'), categories.of('apoptosis(kegg)'))
        own = categories.of_files([dict(tops={'Part of it [2](X)': ['The top'], 'The top(X)': ['The top']})])
        self.assertEqual(own, {'part of it': 'The top'})
        self.assertEqual(categories.of('part of it(x)', None, own), 'The top')


class CustomAnnotation(unittest.TestCase):
    def test_three_formats_for_three_species(self):
        """Unknown row names with a custom file give the genes of the built-in table."""
        with tempfile.TemporaryDirectory() as t:
            for sp in data.SPECIES:
                _, _, back = data.gene_ids(species=sp)
                K = [(f'g{i}', z, y) for i, (z, y) in enumerate(list(back.items())[:300])]
                files = {
                    'a.csv': (
                        'id,entrezgene_id,symbol\n' + ''.join(f'{a},{z},{y}\n' for a, z, y in K)
                    ),
                    'b.txt': ''.join(f'{a}\t{z}\n' for a, z, _ in K),
                    'c.gtf': ''.join(
                        f'1\tx\tgene\t1\t9\t.\t+\t.\tgene_id "{a}"; gene_name "{y}";'
                        f' db_xref "GeneID:{z}";\n'
                        for a, z, y in K
                    ),
                }
                for n, x in files.items():
                    f = Path(t) / n
                    f.write_text(x)
                    e, y, _, found = data.map_rows(str(f), [k[0] for k in K] + ['other'])
                    self.assertEqual((found, e[:-1]), (sp, [k[1] for k in K]), n)
                    self.assertEqual((y[:-1], e[-1]), ([k[2] for k in K], ''))

    def test_example_files(self):
        for n, sp in (
            ('human.txt', 'human'),
            ('mouse.txt', 'mouse'),
            ('rat.gtf', 'rat'),
            ('two_columns.txt', 'mouse'),
        ):
            f = os.path.join(EX, 'gene_annotation_' + n)
            m, _ = data.annotation.read_genes(f)
            e, _, _, found = data.map_rows(f, list(m))
            self.assertEqual(found, sp)
            self.assertEqual(e, data.map_rows(None, list(m), species=sp)[0])

    def test_other_species_with_a_file(self):
        rows = ['ENSCAFG00000000001', 'ENSCAFG00000000002']
        with self.assertRaises(ValueError):
            data.map_rows(None, rows)
        with tempfile.TemporaryDirectory() as t:
            f = Path(t) / 'dog.txt'
            f.write_text(f'{rows[0]}\t7157\n{rows[1]}\t4193\n')
            self.assertEqual(data.map_rows(str(f), rows)[::3], (['7157', '4193'], 'human'))


class LocalDatabases(unittest.TestCase):
    SIZE = dict(reactome=(1563, 15610), nci=(221, 8413), biocarta=(272, 3879), kegg=(246, 13274))

    def test_all_four_are_there(self):
        """One file per database and species, and all of them are used by default."""
        a = data.PathwayDB()
        self.assertEqual(a.source, 'all')
        n = Counter(data.source_of(x) for x in a.names)
        self.assertEqual(n, {k: v[0] for k, v in self.SIZE.items()})
        for k, v in self.SIZE.items():
            db = data.PathwayDB(source=k)
            self.assertEqual((len(db.names), len(db.by_intxn)), v)
            for s in ('mouse', 'rat'):
                n = {r[0] for r in pathdb.rows(k, s)}
                self.assertEqual(len(n), v[0])
                self.assertTrue(all(x.endswith('-INFERRED)') for x in n))
        self.assertEqual(len(data.PathwayDB(source='2026').names), 2056)  # former name

    def test_no_diseases_and_drugs(self):
        """KEGG and Reactome without the sections of diseases and drugs."""
        T = pathdb.table('kegg_maps')[1]
        use = {r[1].lower() + '(kegg)' for r in T if r[4] == 'yes'}
        self.assertEqual(set(data.PathwayDB(source='kegg').names), use)
        self.assertFalse({r[3] for r in T if r[4] == 'yes'} & {'Human Diseases', 'Drug Development'})
        self.assertEqual(sum(r[3] == 'Human Diseases' and r[4] == 'no' for r in T), 96)
        names = ' '.join(data.PathwayDB(source='reactome').names)
        for x in ('hiv infection', 'sars-cov', 'aspirin adme', 'in cancer', 'mutant'):
            self.assertNotIn(x, names)

    def test_entrez_ids_only(self):
        """Entrez Gene IDs join the counts and the pathways; no UniProt number is left."""
        q = data.data_dir()
        self.assertFalse((q / 'UP2LL.txt').exists())
        ok = re.compile(r'(LL:\d+|(HUMAN|NOID):\w+)')
        for k in self.SIZE:
            for s in pathdb.SPECIES:
                links = {r[5] for r in pathdb.rows(k, s)}
                odd = {x for l in links for x in re.split(r'[(),|]+', l) if x and not ok.fullmatch(x)}
                self.assertEqual(odd, set(), (k, s))

    def test_named_gene_has_its_own_id(self):
        """Merged genes and typing errors of the KEGG part are corrected."""
        _, sym, _ = data.gene_ids()
        db = data.PathwayDB(source='kegg')
        L = {r.name: r.link for r in db.rows}
        for g in ('BAX', 'BCL2L1', 'BCL2', 'JUN', 'CDKN1A', 'FOS', 'TRAF6', 'CDK4', 'VDR', 'PTH'):
            self.assertEqual(L[g], 'LL:' + sym[g])
        self.assertFalse([r for r in db.rows if r.name == 'BAX' and r.role == 'inhibitor'])


class Versions(unittest.TestCase):
    def copy(self, t):
        """A data folder with its own pathway database file."""
        for f in data.data_dir().glob('gene_ids_*.txt'):
            (Path(t) / f.name).symlink_to(f)
        shutil.copy(data.data_dir() / pathdb.FILE, t)
        return Path(t)

    def folder(self, t):
        """A small data folder: 12 Reactome pathways and one of each other source."""
        d = self.copy(t)
        rows = [r for k in versions.PARTS for r in pathdb.rows(k)]
        names = list(dict.fromkeys(r[0] for r in rows))
        use = {
            *[n for n in names if n.endswith('(REACTOME)')][:12],
            *[n for n in names if n.endswith('(BIOCARTA)')][:1],
            *[n for n in names if n.endswith('(NCI/NATURE)')][:1],
        }
        rows = [r for r in rows if r[0] in use]
        large = {}
        for k in versions.PARTS:
            part = [r for r in rows if data.source_of(r[0]) == k]
            large[k] = (part, part, part)
        pathdb.save(d, large=large)
        return d, rows

    def release(self, path, rows, number):
        """These rows as a BioPAX file of Reactome."""
        pathfiles.write_biopax(path, rows, 'Reactome')
        x = path.read_text().replace(
            'http://pathologist/pathways', f'http://www.reactome.org/biopax/{number}/48887#'
        )
        for k in range(1, 1 + len({r[0] for r in rows})):  # numbers of the pathways
            x = x.replace(
                f'<bp:Pathway rdf:ID="pathway{k}">',
                '<bp:UnificationXref'
                f' rdf:ID="px{k}"><bp:id>R-HSA-{k}</bp:id></bp:UnificationXref>\n<bp:Pathway'
                f' rdf:ID="pathway{k}"><bp:xref rdf:resource="#px{k}"/>',
            )
        path.write_text(x)

    def test_update(self):
        with tempfile.TemporaryDirectory() as t:
            d, rows = self.folder(t)
            react = [r for r in rows if r[0].endswith('(REACTOME)')]
            f = d / 'new.owl'
            self.assertIn('Reactome 96', data.database_name('all', folder=d))
            self.release(f, react, 99)
            self.assertEqual(versions.release_of(f), '99')
            self.assertIn('96 replaced by 99', versions.update(f, d))
            self.assertIn('Reactome 99', data.database_name('all', 'rat', d))
            db = data.PathwayDB(d, source='nokegg')
            self.assertEqual(sorted(db.names), sorted({r[0].lower() for r in rows}))
            self.assertEqual(len(db.by_intxn), len({(r[0], r[10]) for r in rows}))
            for n in db.names:  # no hierarchy in this file: the former categories stay
                self.assertEqual(categories.of(n, d), categories.of(n))
            self.assertTrue(data.PathwayDB(d, species='mouse', source='nokegg').names[0].endswith('-inferred)'))
            before = [r[0] for r in versions.table(d / 'previous')[1]]
            self.assertEqual(before, [r[0] for r in versions.table(d)[1]])
            self.assertIn('Reactome 96', data.database_name('all', folder=d / 'previous'))
            now = (d / pathdb.FILE).read_text()
            for part, number in ((react, 98), (react[:40], 100)):  # older; not complete
                self.release(f, part, number)
                with self.assertRaises(ValueError):
                    versions.update(f, d)
            self.assertEqual((d / pathdb.FILE).read_text(), now)

    def test_database_file(self):
        """Other tables, comments and databases stay as they are when one is written."""
        with tempfile.TemporaryDirectory() as t:
            d, _ = self.folder(t)
            f = d / pathdb.FILE
            f.write_text(f.read_text() + '# a remark\n')
            a = f.read_text()
            head, rows = pathdb.table('versions', d)
            part = tuple(list(pathdb.rows('nci', s, d)) for s in pathdb.SPECIES)
            pathdb.save(d, {'versions': [head, *rows]}, {'nci': part}, keep=True)
            self.assertEqual(f.read_text(), a)
            self.assertEqual((d / 'previous' / pathdb.FILE).read_text(), a)
            rows[0][2] = '97'
            pathdb.save(d, {'versions': [head, *rows]})
            b = f.read_text().splitlines()
            self.assertEqual(sum(x != y for x, y in zip(a.splitlines(), b, strict=True)), 1)
            self.assertIn('Reactome 97', data.database_name('all', folder=d))

    def kgml(self, path, number, title, year=2026, org='hsa'):
        """A map with one reaction, catalyzed by HK1, and one inhibition of it by TP53."""
        path.write_text(
            f'<?xml version="1.0"?>\n<!-- Creation date: Dec 8, {year} 10:00:00 +0900 -->\n'
            f'<pathway name="path:{org}{number}" org="{org}" number="{number}" title="{title}">\n'
            + ''.join(
                f'<entry id="{i}" name="{n}" type="{y}"{x}><graphics name="{g}"/></entry>\n'
                for i, n, y, x, g in (
                    (1, f'{org}:3098', 'gene', ' reaction="rn:R1"', 'HK1'),
                    (2, f'{org}:7157', 'gene', '', 'TP53'),
                    (3, 'cpd:C1', 'compound', '', 'C1'),
                    (4, 'cpd:C2', 'compound', '', 'C2'),
                )
            )
            + '<reaction id="1" name="rn:R1" type="irreversible"><substrate id="3" name="cpd:C1"/>'
            '<product id="4" name="cpd:C2"/></reaction>\n<relation entry1="2" entry2="1"'
            ' type="PPrel"><subtype name="inhibition" value="--|"/></relation>\n</pathway>\n'
        )
        return path

    def test_kegg_update(self):
        """A map replaces the one with its number, also under a new title, or is added."""
        with tempfile.TemporaryDirectory() as t:
            d = self.copy(t)
            n = len(data.PathwayDB(d, source='kegg').names)
            a = self.kgml(d / 'a.xml', '04010', 'MAPK signaling')
            b = self.kgml(d / 'b.xml', '04148', 'Efferocytosis')
            c = self.kgml(d / 'c.xml', '05999', 'A disease')
            m = versions.update([a, b, c], d)
            self.assertIn(f'2 maps read, 1 of the former maps replaced; now {n + 1} pathways', m)
            self.assertIn('Left out, diseases or drugs: 05999.', m)
            db = data.PathwayDB(d, source='kegg')
            self.assertIn('mapk signaling(kegg)', db.names)
            self.assertIn('efferocytosis(kegg)', db.names)
            self.assertNotIn('mapk signaling pathway(kegg)', db.names)
            R = [r for r in db.rows if r.pw_name.lower() == 'mapk signaling(kegg)']
            self.assertEqual(
                sorted((r.role, r.link) for r in R if r.link),
                [('agent', 'LL:3098'), ('inhibitor', 'LL:7157'), ('input', 'LL:3098'), ('output', 'LL:3098')],
            )
            self.assertEqual(len({r[1] for r in pathdb.rows('kegg', folder=d)}), n + 1)
            self.assertTrue((d / 'previous' / pathdb.FILE).exists())
            self.assertEqual(categories.of('mapk signaling(kegg)', d), 'Environmental Information Processing')
            self.assertEqual(categories.of('efferocytosis(kegg)', d), 'Cellular Processes')
            self.assertEqual(sum(r[0] == 'KEGG' for r in categories.rows(d)), n + 1)
            now = (d / pathdb.FILE).read_text()
            for f in (
                c,
                self.kgml(d / 'e.xml', '04010', 'MAPK', 2008),
                self.kgml(d / 'g.xml', '04010', 'MAPK', org='mmu'),
                d / pathdb.FILE,
            ):
                with self.assertRaises(ValueError):
                    versions.update(f, d)
            self.assertEqual((d / pathdb.FILE).read_text(), now)

    def test_check(self):
        with tempfile.TemporaryDirectory() as t:
            d, _ = self.folder(t)
            a = versions.check(d, lambda u: '{"release":"116"}' if 'ensembl' in u else '100')
            self.assertIn('newest 100, newer version available', a[0])
            self.assertIn('current', a[1])

            def off(u):
                raise OSError('no connection')

            self.assertTrue(all('not checked' in x for x in versions.check(d, off)))
            self.assertEqual(versions.table(d)[1][0][4], '100')


class States(unittest.TestCase):
    def test_contingency_against_scipy(self):
        from scipy import stats

        rng = np.random.default_rng(4)
        for n1, n2 in ((3, 4), (30, 25)):
            a, b = rng.integers(0, n1 + 1, 60), rng.integers(0, n2 + 1, 60)
            p = analysis.fisher_exact(a, n1, a + b, n2)
            q = [stats.fisher_exact([[x, n1 - x], [y, n2 - y]])[1] for x, y in zip(a, b)]
            np.testing.assert_allclose(p, q, rtol=1e-10)

    def test_states(self):
        A = np.array([[0.9, 0.8, 0.7, 0.2], [0.1, 0.1, 0.12, 0.1], [0.5, 0.5, 0.5, np.nan]])
        B = np.array([[0.1, 0.2, 0.3, 0.6], [0.3, 0.32, 0.3, 0.31], [0.1, 0.1, 0.1, 0.1]])
        s = analysis.states(A, B, 0.5)
        self.assertEqual([list(s[k][:2]) for k in ('on1', 'on2')], [[3, 0], [1, 0]])
        self.assertAlmostEqual(s['p'][0], 0.4857142857)  # fisher.test(matrix(c(3, 1, 1, 3), 2))
        self.assertEqual(s['p'][1], 1)
        self.assertTrue(np.isnan(s['p'][2]))
        s = analysis.states(A, B, None)  # own cut-off: between 0.12 and 0.3
        self.assertAlmostEqual(s['cutoff'][1], 0.21)
        self.assertEqual((s['on1'][1], s['on2'][1]), (0, 4))
        self.assertAlmostEqual(s['p'][1], 2 / 70)

    def test_result_tables(self):
        """Score, p, adjusted p, state, contingency p and its adjusted p for both metrics."""
        from scipy import stats

        s = Session(n_jobs=1)
        s.load_counts(COUNTS).set_samples(os.path.join(EX, 'simulated_metadata.csv'))
        s.designate('Class', 'Arm')
        s.normalize().updown()
        s.pathways(range(0, 2302, 14))
        s.test('class', 'treated', 'control')
        seen = set()
        with tempfile.TemporaryDirectory() as t:
            s.save(
                ['activity_result', 'consistency_result', 'state_counts', 'top_pathways_binary'], t
            )
            K = [
                x.split('\t')
                for x in (Path(t) / 'pathway_state_counts.txt').read_text().splitlines()
            ]
            self.assertEqual({x[2] for x in K[1:]} - {'NA'}, {'0.5'})
            for x in K[1:]:
                if x[2] != 'NA':
                    self.assertEqual((int(x[3]) + int(x[4]), int(x[5]) + int(x[6])), (30, 30))
            self.assertIn('cutoff_active=0.5', (Path(t) / 'run_info.txt').read_text())
            T = [
                x.split('\t')
                for x in (Path(t) / 'top_pathways_binary.txt').read_text().splitlines()
            ]
            head = [
                'Metric', 'Pathway_name', 'Pathway_category', 'Score_treated', 'Score_control',
                'p_value', 'p_adj_BH', 'State_p_value', 'State_p_adj_BH', 'Pathway_state',
            ]
            self.assertEqual(T[0], head)
            self.assertEqual({len(x) for x in T}, {len(T[0])})
            for name, X, on in (('activity', s.A, 'Active'), ('consistency', s.C, 'Consistent')):
                L = [
                    x.split('\t')
                    for x in (Path(t) / f'pathway_{name}_results.txt').read_text().splitlines()
                ]
                h = {c: i for i, c in enumerate(L[0])}
                self.assertEqual(L[0], head)
                self.assertEqual({r[0] for r in L[1:]}, {name})
                self.assertEqual({r[2] for r in L[1:]} & {'', 'NA', 'not classified'}, set())
                R = {r[1]: r for r in L[1:]}
                self.assertEqual(set(R), set(s.names))
                g = np.array(s.S['Class']) == 'treated'
                num = lambda c: np.array(
                    [np.nan if R[n][h[c]] == 'NA' else float(R[n][h[c]]) for n in s.names]
                )
                for p, q in (('p_value', 'p_adj_BH'), ('State_p_value', 'State_p_adj_BH')):
                    v = num(p)
                    k = ~np.isnan(v)
                    np.testing.assert_allclose(
                        num(q)[k], stats.false_discovery_control(v[k]), rtol=1e-3
                    )
                for i, n in enumerate(s.names):
                    if np.isnan(X[i]).any():
                        self.assertEqual(R[n][h['Pathway_state']], 'NA')
                        continue
                    a, b = (X[i][g] >= 0.5 - 1e-9).sum(), (X[i][~g] >= 0.5 - 1e-9).sum()
                    q = float(R[n][h['State_p_adj_BH']]) < 0.05
                    want = (on if a > b else 'In' + on.lower()) if q else 'not significant'
                    self.assertEqual(R[n][h['Pathway_state']], want)
                    seen.add(R[n][h['Pathway_state']])
                    p = stats.fisher_exact([[a, 30 - a], [b, 30 - b]])[1]
                    self.assertAlmostEqual(float(R[n][h['State_p_value']]), p, places=4)
        self.assertIn('not significant', seen)
        self.assertGreater(len(seen), 2)



class Filter(unittest.TestCase):
    """The gene analysis works with the genes that passed the filter on normalized counts, the
    pathway analysis with all genes."""

    def session(self):
        s = Session(n_jobs=1, database='nci')
        s.load_counts(COUNTS).set_samples(os.path.join(EX, 'simulated_metadata.csv'))
        return s.designate('Class', 'Arm')

    def test_normalized_counts(self):
        """Counts at a common library size: the geometric mean of library size x TMM factor."""
        s = self.session().normalize()
        eff = s.Y.sum(0) * normalize.tmm_factors(s.Y)
        N = normalize.normalized_counts(s.Y, s.norm.effective)
        common = np.exp(np.log(eff).mean())
        np.testing.assert_allclose(N, s.Y * common / eff, rtol=1e-12)
        # their logarithm, with the constants of voom, is the transformed expression
        E = np.log2(N * eff / common + 0.5) - np.log2(eff + 1) + np.log2(1e6)
        np.testing.assert_allclose(E, s.norm.logcpm, atol=1e-10)

    def test_rule(self):
        N = np.full((6, 8), 100.0)
        N[0] = 0
        N[1, :4] = 9.99  # low in 4 samples: as many as the condition has
        N[2, :3] = 9.99  # low in 3
        N[3, [0, 2, 5, 7]] = 0  # 4 samples of both conditions
        N[4] = 10  # not low
        self.assertEqual(
            normalize.gene_filter(N, 4)[0].tolist(), [False, False, True, False, True, True]
        )
        self.assertEqual(normalize.gene_filter(N, 3)[0].tolist()[2], False)
        self.assertEqual(normalize.gene_filter(N, 4, 10.1)[0].tolist()[4], False)
        self.assertEqual(normalize.smallest_condition(['a'] * 5 + ['b'] * 3 + ['c'] * 4), 3)
        self.assertRaises(ValueError, normalize.smallest_condition, ['a', 'b', 'c'])

    def test_workflow(self):
        s = self.session().normalize()
        self.assertEqual((s.genes.low, s.genes.size, s.genes.rule), (10, 30, 'condition'))
        k = s.genes.rows
        N = normalize.normalized_counts(s.Y, s.norm.effective)
        np.testing.assert_array_equal(k, np.where((N < 10).sum(1) < 30)[0])
        self.assertEqual((len(k), len(s.rows)), (3756, 4000))
        # transformed after the filter, with the library sizes of the normalization
        E = normalize.voom_transform(s.Y[k], s.norm.effective)
        np.testing.assert_array_equal(s.genes.norm.logcpm, E)
        # gene analysis: only these genes
        s.sample_qc()
        X = s.genes.norm.expression
        np.testing.assert_array_equal(s.qc.similarity, qc.similarity(X))
        h = s.heatmap('gene', mode='all')
        self.assertEqual(h['X'].shape, (3756, 60))
        d = s.differential('treated', 'control')
        self.assertEqual(set(d.rows), set(k))
        g = s.enrichment()
        self.assertEqual(set(g.genes), set(d.entrez))
        # pathway analysis: all genes
        s.updown()
        self.assertEqual((s.X.shape, s.U.shape), ((4000, 60), (4000, 60)))
        np.testing.assert_array_equal(s.X, normalize.normalize_counts(s.Y).expression)
        s.pathways()
        U, A, C = s.U, s.A, s.C
        self.assertEqual(s.model().matched_rows, 4000)
        # another filter changes the gene analysis only
        s.normalize(low=25, size=5)
        self.assertEqual((s.genes.size, s.genes.rule), (5, 'number'))
        self.assertLess(len(s.genes.rows), 3756)
        self.assertIsNone(s.deg)
        self.assertIs(s.U, U)
        self.assertIs(s.A, A)
        s.updown().pathways()
        np.testing.assert_array_equal(s.U, U)
        np.testing.assert_array_equal(s.A, A)
        np.testing.assert_array_equal(s.C, C)

    def test_pathway_analysis_alone(self):
        """No gene analysis and no condition are needed."""
        s = Session(n_jobs=1, database='nci').load_counts(COUNTS).updown()
        s.pathways(range(20))
        self.assertIsNone(s.genes)
        self.assertEqual(s.U.shape[0], 4000)
        self.assertRaises(ValueError, s.sample_qc)

    def test_other_condition(self):
        """The smallest condition changed: the gene analysis asks for a new filter."""
        s = self.session().normalize()
        s.designate('Class', 'Batch')
        self.assertIn('30 samples', s.genes_missing())
        self.assertRaises(ValueError, s.sample_qc)
        self.assertRaises(ValueError, s.differential)
        s.normalize()
        self.assertEqual(s.genes.size, min(Counter(s.S['Class']).values()))
        s.normalize(size=7).designate('Class', 'Arm')
        self.assertEqual(s.genes_missing(), '')  # a number that was given stays
        s = Session(n_jobs=1, database='nci').load_counts(COUNTS).normalize()
        self.assertEqual((s.genes.size, s.genes.rule), (60, 'all'))
        for x in (dict(size=0), dict(size=61), dict(low=-1), dict(low=1e12)):
            self.assertRaises(ValueError, s.normalize, **x)

    def test_table(self):
        s = self.session().normalize()
        with tempfile.TemporaryDirectory() as t:
            s.save(['gene_filter', 'counts_norm', 'expression_genes', 'logcpm', 'expression'], t)
            T = [x.split('\t') for x in (Path(t) / 'gene_filter.txt').read_text().splitlines()]
            h = {c: i for i, c in enumerate(T[0])}
            self.assertEqual(len(T), 4001)
            for r in T[1:]:
                a, b, n = (
                    int(r[h['No_or_low_samples' + x]]) for x in ('_treated', '_control', '')
                )
                self.assertEqual(a + b, n)
                self.assertEqual(r[h['Result']], 'left out' if n >= 30 else 'kept')
            size = lambda f: len((Path(t) / f).read_text().splitlines()) - 1
            self.assertEqual(size('counts_normalized.txt'), 4000)
            self.assertEqual(size('expression_gene_analysis.txt'), 3756)
            self.assertEqual(size('voom_log2cpm.txt'), 3756)
            self.assertEqual(size('expression_pathway_analysis.txt'), 4000)


class Inputs(unittest.TestCase):
    def test_everything_reads_the_transformed_matrix(self):
        """After the normalization the raw counts are replaced by nonsense: sample QC,
        heatmap, up/down states and pathway scores do not change."""
        out = []
        for spoil in (False, True):
            s = Session(n_jobs=1, database='nci')
            s.load_counts(COUNTS).set_samples(os.path.join(EX, 'simulated_metadata.csv'))
            s.designate('Class', 'Arm').normalize()
            if spoil:
                s.Y = np.random.default_rng(1).integers(0, 9, s.Y.shape).astype(float)
            s.sample_qc()
            s.updown().pathways(range(40))
            h = s.heatmap('gene', percent=1)
            out.append((s.qc.similarity, s.qc.scores, s.U, s.A, s.C, h['X']))
        for a, b in zip(*out):
            np.testing.assert_array_equal(a, b)


class Excluded(unittest.TestCase):
    def test_no_diseases_no_drugs(self):
        for source in ('all', 'original', 'kegg', 'reactome', 'nci', 'biocarta'):
            db = data.PathwayDB(source=source)
            self.assertFalse([n for n in db.names if exclude.is_excluded(n)])
            names, sets = db.gene_sets()
            self.assertEqual(len(names), len(sets))
            self.assertFalse([n for n in names if exclude.is_excluded(n)])
        for sp in ('mouse', 'rat'):
            db = data.PathwayDB(species=sp)
            self.assertFalse([n for n in db.names if exclude.is_excluded(n)])

    def test_words(self):
        for n in ('Alcoholic liver disease(KEGG)', 'HIV Life Cycle(X)', 'Multi-drug efflux(X)', 'Prion pathway(BIOCARTA-INFERRED)'):
            self.assertTrue(exclude.is_excluded(n), n)
        for n in ('ISG15 antiviral mechanism(REACTOME)', 'tumor suppressor arf(X)', 'Cell cycle(KEGG)'):
            self.assertFalse(exclude.is_excluded(n), n)

    def test_own_list(self):
        """A line added to the list takes effect; files with diseases only are refused."""
        with tempfile.TemporaryDirectory() as t:
            d = Versions().copy(t)
            f = d / pathdb.FILE
            f.write_text(
                f.read_text().replace(
                    '# excluded_terms:',
                    '##excluded\tKEGG\tCell cycle(KEGG)\tdisease\town choice\n# excluded_terms:',
                    1,
                )
            )
            a, b = data.PathwayDB(source='kegg'), data.PathwayDB(d, source='kegg')
            self.assertEqual(set(a.names) - set(b.names), {'cell cycle(kegg)'})
            f = Versions().kgml(d / 'x.xml', '05210', 'Colorectal cancer')
            self.assertRaises(ValueError, data.PathwayDB, files=f)


class Project(unittest.TestCase):
    SKIP = ('notes', 'unsaved', 'quiet', 'texts', '_genes', 'figure_width')

    def same(self, a, b, at=''):
        if isinstance(a, np.ndarray):
            self.assertEqual(a.shape, b.shape, at)
            np.testing.assert_array_equal(a, b, err_msg=at)
        elif isinstance(a, dict):
            for k in a:
                if a[k] is not None and k != 'sample_p':
                    self.assertIn(k, b, at)
                    self.same(a[k], b[k], f'{at}.{k}')
        elif isinstance(a, (list, tuple)):
            self.assertEqual(len(a), len(b), at)
            if all(isinstance(x, (str, int)) for x in a):
                self.assertEqual(list(a), list(b), at)
            else:
                for i, (x, y) in enumerate(zip(a, b)):
                    self.same(x, y, f'{at}[{i}]')
        elif hasattr(a, '__slots__'):
            self.same([getattr(a, k) for k in a.__slots__], [getattr(b, k) for k in b.__slots__], at)
        elif hasattr(a, '__dict__') and not callable(a):
            self.same(vars(a), vars(b), at)
        elif not callable(a) and a == a:
            self.assertEqual(a, b, at)

    def both(self, s, folder):
        f = s.save_project(Path(folder) / 'study')
        self.assertEqual(f.name, 'study.mat')
        self.assertFalse(s.unsaved)
        q = Session(seed=9, n_jobs=1, database='nci').load_project(f)
        drop = lambda x: {k: v for k, v in vars(x).items() if k not in self.SKIP}
        self.same(drop(s), drop(q))
        self.assertFalse(q.unsaved)
        self.assertEqual(set(s.available()), set(q.available()))
        self.assertEqual(project.contents(s), project.contents(q))
        return q

    def test_every_stage(self):
        """Saved and loaded after every step: nothing is lost or changed."""
        with tempfile.TemporaryDirectory() as t:
            s = Session(n_jobs=1, database='nci')
            self.both(s, t)
            s.set_samples(os.path.join(EX, 'simulated_metadata.csv')).designate('Class', 'Arm')
            q = self.both(s, t)
            q.load_counts(COUNTS)  # metadata that waited in the project
            self.assertEqual(set(q.S['Class']), {'control', 'treated'})
            s.load_counts(COUNTS).designate('Value', 'Marker')
            self.both(s, t)
            s.correct_batch('Batch')
            s.normalize().sample_qc()
            s.differential('treated', 'control')
            s.deg_heatmap(20)
            s.enrichment()
            s.dotplots()
            s.heatmap('gene', percent=1)
            self.both(s, t)
            s.updown().pathways()
            s.keep_gene(3)
            s.explain(0, 1)
            for k in ('class', 'value', 'survival'):
                s.test(k)
            s.heatmap('pathway')
            q = self.both(s, t)
            # the next steps give the same results
            for x in (s, q):
                x.test('survival', min_group=6)
                x.enrichment(rank='logFC')
            self.same(s.results, q.results)
            self.same(s.gsea, q.gsea)

    def test_other_inputs(self):
        with tempfile.TemporaryDirectory() as t:
            s = Session(n_jobs=1, database='nci', use_entrez=False)
            s.load_counts(COUNTS).updown(method='percentile')
            s.pathways(range(20), range(0, 60, 2))
            self.both(s, t)
            s.save(['udp', 'activity'], t)
            s = Session(n_jobs=1, database='nci')
            s.load_udp(Path(t) / 'UDP.txt')
            self.assertTrue(self.both(s, t).udp_file)
            s = Session(n_jobs=1, database='nci')
            s.load_score('activity', Path(t) / 'pathway_activity.txt')
            self.both(s, t)

    def test_damaged_file(self):
        """A file that is no project, or not complete, changes nothing."""
        with tempfile.TemporaryDirectory() as t:
            s = Session(n_jobs=1, database='nci').load_counts(COUNTS)
            f = s.save_project(Path(t) / 'a.mat')
            rows, notes = s.rows, len(s.notes)
            (Path(t) / 'b.mat').write_bytes(f.read_bytes()[:200000])
            (Path(t) / 'c.mat').write_text('no project')
            for n in ('b.mat', 'c.mat', 'none.mat'):
                self.assertRaises((ValueError, OSError), s.load_project, Path(t) / n)
            self.assertIs(s.rows, rows)
            self.assertEqual(len(s.notes), notes)


class Layouts(unittest.TestCase):
    def test_order_of_the_steps(self):
        """Gene analysis needs no up/down states; these start from the normalized expression."""
        s = Session(n_jobs=1, database='nci')
        s.load_counts(COUNTS).set_samples(os.path.join(EX, 'simulated_metadata.csv'))
        s.designate('Class', 'Arm').normalize()
        d = s.differential('treated', 'control')
        h = s.heatmap('gene', percent=1)
        s.updown()
        U, fits = udp.udp_calc(s.norm.expression, s.cfg, s.norm.offset, 1)
        np.testing.assert_array_equal(s.U, U)
        # they do not depend on the up/down states and stay
        self.assertIs(s.deg, d)
        self.assertIs(s.heat['heatmap_genes'], h)
        s.pathways(range(20))
        self.assertIs(s.deg, d)
        X = s.heatmap('gene', percent=1)['X']
        np.testing.assert_array_equal(X, h['X'])
        s.normalize(low=100)
        self.assertIsNone(s.deg)


class FileNames(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        s = cls.s = Session(n_jobs=1, database='nci')
        s.load_counts(COUNTS).set_samples(os.path.join(EX, 'simulated_metadata.csv'))
        s.designate('Class', 'Arm').normalize()
        s.differential('treated', 'control')

    def test_own_names(self):
        s = self.s
        with tempfile.TemporaryDirectory() as t:
            f = s.save(
                ['deg', 'volcano_deg', 'scatter_deg'],
                t,
                {'deg': 'treated against control', 'volcano_deg': 'my_volcano.jpg'},
            )
            self.assertEqual(
                sorted(x.name for x in f),
                sorted([
                    'treated against control.txt',
                    'treated against control_samples.txt',
                    'my_volcano.png',
                    s.file_name('scatter_deg'),
                    'run_info.txt',
                ]),
            )
            head = (Path(t) / 'treated against control.txt').read_text().split('\n')[0]
            self.assertEqual(head.split('\t')[:5], data.GENE_HEAD)
            from PIL import Image

            for x in f:
                if x.suffix == '.png':
                    with Image.open(x) as p:
                        self.assertEqual((p.format, round(p.info['dpi'][0])), ('PNG', 300))

    def test_endings_and_bad_names(self):
        s = self.s
        for typed, want in (
            ('', 'deg_results.txt'),
            ('a', 'a.txt'),
            ('a.TXT', 'a.txt'),
            ('a.xlsx', 'a.txt'),
            ('B vs. A', 'B vs. A.txt'),
            ('v1.2', 'v1.2.txt'),
        ):
            self.assertEqual(s.target('deg', typed), want)
        for x in ('a/b', '../a', 'a:b', 'what?', '...', '.txt'):
            self.assertRaises(ValueError, s.target, 'deg', x)
        with tempfile.TemporaryDirectory() as t:
            self.assertRaises(
                ValueError, s.save, ['deg', 'gene_filter'], t, {'deg': 'x', 'gene_filter': 'X'}
            )
            self.assertEqual(os.listdir(t), [])


class ScatterPlot(unittest.TestCase):
    def test_gene_and_title(self):
        from matplotlib.figure import Figure

        from pathologist import plots

        s = FileNames.s if hasattr(FileNames, 's') else None
        if s is None:
            FileNames.setUpClass()
            s = FileNames.s
        d = s.deg
        self.assertEqual(s.show_gene(d.symbols[7].lower()), 7)
        self.assertEqual(s.show_gene(d.names[3]), 3)
        self.assertIn(d.symbols[3], s.file_name('scatter_deg'))
        self.assertRaises(ValueError, s.show_gene, 'no such gene')
        fig = Figure()
        plots.deg_scatter(fig, d, 3)
        a = fig.axes[0]
        c = d.columns
        self.assertEqual(
            a.get_title(),
            f'{d.symbols[3]} ({d.names[3]})\nlog2FC = {c["logFC"][3]:.2f}, p value ='
            f' {c["P.Value"][3]:.3g}, adjusted p value = {c["adj.P.Val"][3]:.3g}',
        )
        pts = [q for q in a.lines if q.get_marker() == 'o']
        x, y = (np.concatenate([getattr(q, f'get_{k}data')() for q in pts]) for k in 'xy')
        np.testing.assert_array_equal(x, np.arange(60))
        for q, g in zip(pts, (1, 2)):  # the group of interest first
            np.testing.assert_array_equal(q.get_ydata(), d.E[3][d.group == g])
        self.assertAlmostEqual(
            pts[0].get_ydata().mean() - pts[1].get_ydata().mean(), c['logFC'][3], delta=0.5
        )


class Window(unittest.TestCase):
    """The window without a screen: status panel, file names, scatter plot."""

    @classmethod
    def setUpClass(cls):
        os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
        try:
            from PySide6 import QtWidgets
        except ImportError as e:
            raise unittest.SkipTest(str(e))
        cls.app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
        from pathologist import gui

        cls.gui = gui
        cls.w = gui.Main()
        s = cls.w.s
        s.load_counts(COUNTS).set_samples(os.path.join(EX, 'simulated_metadata.csv'))
        s.designate('Class', 'Arm')

    @classmethod
    def tearDownClass(cls):
        cls.w.s.unsaved = set()
        cls.w.close()

    def press(self, page, text):
        from PySide6 import QtWidgets as W

        p = self.w.page(page)
        self.w.open(p)
        next(b for b in p.findChildren(W.QPushButton) if b.text() == text).click()
        return p

    def test_steps(self):
        from unittest import mock

        g, w = self.gui, self.w
        titles = [p.title for p in w.pages]
        self.assertIn('Differential expression test', titles)
        self.assertFalse({'Gene tests', 'Differential genes'} & set(titles))
        self.assertEqual(w.work.now, 'Ready')
        seen = []
        step = g.Work.start

        def start(self, name, info=''):
            step(self, name, info)
            seen.append((self.state.text(), name, info))

        with mock.patch.object(g.Work, 'start', start):
            self.press(g.NormPage, 'Normalize, filter, transform')
            p = self.press(g.DegPage, 'Run differential expression test')
        self.assertEqual([x[0] for x in seen], ['Running', 'Running'])
        self.assertIn('4,000 genes x 60 samples', seen[0][2])
        self.assertIn('treated (n=30) against control (n=30)', seen[1][2])
        self.assertEqual(w.work.now, 'Finished')
        # scatter plot of the gene that was searched
        d = w.s.deg
        p.find.setText(d.symbols[5])
        p.search()
        self.assertEqual(w.s.deg_shown, 5)
        self.assertIn(f'{d.symbols[5]} ({d.names[5]})', p.p.fig.axes[0].get_title())
        # save with a name of its own
        k = p.keys.index('deg')
        for i in range(len(p.keys)):
            on = p.keys[i] in ('deg', 'scatter_deg')
            p.sl.item(i, 0).setCheckState(g.QtCore.Qt.Checked if on else g.QtCore.Qt.Unchecked)
        p.sl.item(k, 1).setText('a/b')
        self.assertEqual(p.sl.item(k, 1).text(), 'deg_results.txt')
        p.sl.item(k, 1).setText('mine.csv')
        self.assertEqual(p.sl.item(k, 1).text(), 'mine.txt')
        with tempfile.TemporaryDirectory() as t:
            p.fd.setText(t)
            p.write()
            self.assertEqual(
                sorted(os.listdir(t)),
                sorted(['mine.txt', 'mine_samples.txt', 'run_info.txt', w.s.file_name('scatter_deg')]),
            )
            with mock.patch.object(
                g.W.QMessageBox, 'question', return_value=g.W.QMessageBox.Cancel
            ) as q:
                self.assertRaises(g.Cancelled, p.write)
                self.assertTrue(q.called)
        # a step that cannot run
        w.s.S['Class'] = []
        p.classes = ['x']
        p.g1.set(['x'], [])
        p.g2.set(['x'], [])
        p.safe(p.calc, 'test')
        self.assertEqual(w.work.now, 'Not finished')
        w.s.designate('Class', 'Arm')


if __name__ == '__main__':
    unittest.main()
