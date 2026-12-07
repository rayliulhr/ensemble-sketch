import csv
import hashlib
import itertools
import json
import unittest

import numpy as np

from benchmark import blocks
from contrast import STATES, fit, read, to_target, transport
from quantiles import midpoint
from sketch import Score, geometry, pairs, sketches
from sources import PANEL, ROOT, load


class Math(unittest.TestCase):
    def setUp(self):
        self.d = np.random.default_rng(42).normal(size=(8, 23))
        self.D = geometry(self.d)

    def test_exact_random_against_enumeration(self):
        score = Score(self.d)
        for k in range(1, 9):
            losses = []
            for subset in itertools.combinations(range(8), k):
                w = np.zeros(8)
                w[list(subset)] = 1 / k
                losses.append(score(w))
            self.assertAlmostEqual(score.random(k), np.mean(losses), places=12)

    def test_weighted_midpoints_and_boundary_ties(self):
        d = np.array([[10.0, 0.0], [0.0, 10.0], [99.0, 99.0]])
        counts = np.array([3, 1, 0])
        # The first target is exactly 1/4. The left inverse keeps the lower value.
        np.testing.assert_array_equal(midpoint(d, counts, 2), [[0.0, 0.0], [10.0, 0.0]])
        np.testing.assert_array_equal(midpoint(d, counts, 1), [[10.0, 0.0]])
        np.testing.assert_array_equal(
            midpoint(d, counts, 3), midpoint(d, counts * 10, 3)
        )

    def test_equal_quantile_transport(self):
        x = midpoint(self.d, np.arange(8), 5)
        y = midpoint(self.d, np.arange(8)[::-1], 5)
        mass = np.ones(5) / 5
        np.testing.assert_allclose(
            np.abs(x - y).mean(axis=0), transport(x, mass, y, mass)
        )

    def test_two_point_transport(self):
        x = np.array([[0.0], [10.0]])
        w = np.array([0.75, 0.25])
        self.assertAlmostEqual(transport(x, w, x, w)[0], 0)
        self.assertAlmostEqual(transport(x, w, x[:1], np.ones(1))[0], 2.5)
        self.assertAlmostEqual(Score(x)(w), 2.5)

    def test_fast_solver_matches_dense(self):
        u = np.full(8, 1 / 8)
        for x, y in zip(sketches(self.D, 5), fit(self.d, u, 5)):
            np.testing.assert_allclose(x, y, atol=1e-12)
            self.assertAlmostEqual(
                Score(self.d)(x), transport(self.d, x, self.d, u).mean()
            )

    def test_weighted_objective_matches_direct_cdf_and_decreases(self):
        u = np.arange(1.0, 9) / 36
        np.testing.assert_allclose(to_target(self.d, u), self.D @ u)
        order = np.argsort(self.d, axis=0)
        gaps = np.diff(np.sort(self.d, axis=0), axis=0)
        previous = np.inf
        for k, w in enumerate(fit(self.d, u, 5), 1):
            self.assertTrue(np.all(w >= 0))
            self.assertAlmostEqual(w.sum(), 1)
            self.assertLessEqual(np.count_nonzero(w), k)
            loss = -0.5 * (w - u) @ self.D @ (w - u)
            direct = np.mean(
                np.sum(gaps * np.cumsum((w - u)[order], axis=0)[:-1] ** 2, axis=0)
            )
            self.assertAlmostEqual(loss, direct)
            self.assertLessEqual(loss, previous + 1e-12)
            previous = loss

    def test_identical_models_are_safe(self):
        d = np.zeros((5, 10))
        for w in sketches(geometry(d), 4):
            self.assertTrue(np.isfinite(w).all())
            self.assertEqual(Score(d)(w), 0)

    def test_block_endpoints_disjoint_and_rigid_motion_invariant(self):
        x, _ = load("6SNJ")
        d, i, j = pairs(x)
        np.testing.assert_allclose(d, pairs(x[:, :, [1, 2, 0]] + 10)[0])
        for train, test in blocks(x.shape[1], i, j):
            ids = lambda mask: set(i[mask]) | set(j[mask])
            self.assertFalse(ids(train) & ids(test))
            self.assertTrue(train.any() and test.any())


class Snapshot(unittest.TestCase):
    def test_integrity(self):
        root = ROOT / "data"
        for manifest, ext in [("sources", "json"), ("ped", "npz")]:
            for key, row in json.loads((root / f"{manifest}.json").read_text()).items():
                blob = (root / f"{key}.{ext}").read_bytes()
                self.assertEqual(hashlib.sha256(blob).hexdigest(), row["trace_sha256"])
        for key in PANEL:
            x, m = load(key)
            self.assertEqual(len(set(m)), len(x))
            self.assertTrue(np.isfinite(x).all())
        for key, n in zip(STATES, [2102, 551, 181]):
            d, u, i, j = read(key)
            self.assertEqual(d.shape, (n, 630))
            self.assertAlmostEqual(u.sum(), 1)
            for f in range(4):
                self.assertEqual(int(((i % 4 == f) & (j % 4 == f)).sum()), 36)

    def test_published_numbers(self):
        def table(name):
            with (ROOT / "results" / f"{name}.csv").open() as f:
                return list(csv.DictReader(f))

        q = table("quantiles")
        self.assertEqual([int(r["k"]) for r in q], [1, 3, 5, 10, 20])
        self.assertAlmostEqual(float(q[1]["reference_A"]), 4.539281, places=5)
        self.assertAlmostEqual(float(q[1]["quantile_A"]), 4.463162, places=5)
        self.assertAlmostEqual(float(q[1]["quantile_abs_error_A"]), 0.426499, places=5)
        s = table("summary")
        self.assertEqual(len(s), 200)
        err = {
            (r["pdb"], r["method"]): float(r["heldout_A"]) for r in s if r["k"] == "3"
        }
        self.assertEqual(sum(err[p, "sketch"] < err[p, "random"] for p in PANEL), 8)
        self.assertEqual(sum(err[p, "sketch"] < err[p, "uniform"] for p in PANEL), 3)
        r = next(
            r
            for r in table("contrast")
            if r["state_a"] == "condensed"
            and r["state_b"] == "dispersed"
            and r["k"] == "3"
        )
        self.assertAlmostEqual(float(r["reference_A"]), 4.539281, places=5)
        self.assertAlmostEqual(float(r["sketch_A"]), 13.034688, places=5)


if __name__ == "__main__":
    unittest.main()
