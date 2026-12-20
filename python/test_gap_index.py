"""Use 'make test' for gap checks or 'make compare' to include the original sampler."""
from functools import lru_cache
import importlib.util
import os
from pathlib import Path
import sys
import types
import unittest
from unittest.mock import patch

import cobra
import numpy as np
import pandas as pd

import gapsplit as gs


@lru_cache(maxsize=1)
def reference():
    # The original script imports cobra.test for its demo. Recent versions
    # of COBRApy have removed that module. The sampler never calls it.
    name = os.environ.get("GAPSPLIT_MASTER")
    if not name:
        return gs
    spec = importlib.util.spec_from_file_location("stock_gapsplit", Path(name))
    module = importlib.util.module_from_spec(spec)
    with patch.dict(sys.modules, {"cobra.test": types.ModuleType("cobra.test")}):
        spec.loader.exec_module(module)
    return module


def bits(x):
    return np.asarray(x).view(np.uint64)


class GapIndexTests(unittest.TestCase):
    def setUp(self):
        self.addCleanup(np.random.set_state, np.random.get_state())

    def test_gaps_after_each_draw(self):
        lo = np.array([-1., 0., -8., -3., 1., 0., -1e10])
        hi = np.array([1., 1., 0., 5., 3., 1e-4, 1e10])
        fva = pd.DataFrame(dict(minimum=lo, maximum=hi))
        rng = np.random.default_rng(42)
        rows = rng.uniform(lo, hi, size=(100, lo.size))
        rows[:6, 0] = [-0., +0., 0.5, -0.5, 0.75, -0.75]
        rows[:, 1] = rng.integers(0, 9, size=len(rows)) / 8
        rows[6:10] = [lo, hi, np.nextafter(lo, hi), np.nextafter(hi, lo)]
        original = reference()
        for threads in (1, 2):
            index = gs._GapIndex(gs._load_index(), fva, len(rows), threads)
            for k in range(len(rows) + 1):
                expected = original._maxgap(rows[:k], fva)
                np.testing.assert_array_equal(bits(index.query()), bits(expected))
                if k < len(rows):
                    index.add(rows[k])

    def test_failed_attempts_and_clipping(self):
        # Two eligible columns, two rejected attempts and several clipped values.
        fva = pd.DataFrame(dict(minimum=[0., -1., 1., 0.], maximum=[1e-8, 1., 1., 10.]))
        model = types.SimpleNamespace(reactions=list(range(4)))

        def run(module, method, primary):
            calls = []

            def solve(model, *args):
                calls.append(tuple(np.asarray(v).tobytes() for v in args))
                if len(calls) in (1, 4):
                    return None
                return np.array([0., -1.01 if len(calls) % 2 else .5, 1., len(calls)])

            np.random.seed(123)
            with patch.object(module, "_generate_sample", solve):
                out = module.gapsplit(model, 20, fva=fva, primary=primary, max_tries=18,
                                      secondary_frac=1, quiet=True, **method)
            return out, calls, np.random.random(8)

        for primary in ("sequential", "random", "max"):
            original = reference()
            a, ac, ar = run(original, {"gap_method": "sort"} if original is gs else {}, primary)
            b, bc, br = run(gs, {"gap_method": "indexed"}, primary)
            self.assertEqual(len(a), 16)
            self.assertEqual(ac, bc)
            np.testing.assert_array_equal(bits(a), bits(b))
            np.testing.assert_array_equal(bits(ar), bits(br))

    def test_auto_and_explicit_modes(self):
        self.assertIsNotNone(gs._index_library("auto", 1, True))
        self.assertIsNone(gs._index_library("auto", 1, False))
        self.assertIsNone(gs._index_library("sort", 1, True))

    def test_invalid_options_fail_before_fva(self):
        model = types.SimpleNamespace(reactions=[])
        with patch.object(cobra.flux_analysis, "flux_variability_analysis") as fva:
            for options in (dict(gap_method="invalid"), dict(gap_threads=0),
                            dict(gap_method="indexed", enforce_range=False)):
                with self.subTest(options=options), self.assertRaises(ValueError):
                    gs.gapsplit(model, 20, **options)
            for error in (OSError, AttributeError):
                with self.subTest(error=error), patch.object(gs, "_load_index", side_effect=error):
                    self.assertIsNone(gs._index_library("auto", 1, True))
                    with self.assertRaisesRegex(RuntimeError, "make"):
                        gs.gapsplit(model, 20, gap_method="indexed")
            fva.assert_not_called()

    def test_rejected_row_leaves_all_gaps_unchanged(self):
        fva = pd.DataFrame(dict(minimum=np.zeros(2), maximum=np.ones(2)))
        index = gs._GapIndex(gs._load_index(), fva, 1, 2)
        before = bits(index.query())
        for invalid in (np.nan, np.inf, -0.5, 1.5):
            with self.assertRaises(ValueError):
                index.add(np.array([0.25, invalid]))
            np.testing.assert_array_equal(bits(index.query()), before)
        # A rejected row should not use the single available slot.
        index.add(np.array([0.25, 0.5]))
        np.testing.assert_array_equal(index.query()[1], [0.625, 0.25])

    def test_textbook(self):
        solver = os.environ.get("GAPSPLIT_SOLVER", "glpk")
        model = cobra.io.load_model("textbook")
        model.solver = solver
        fva = cobra.flux_analysis.flux_variability_analysis(
            model, model.reactions, fraction_of_optimum=0., processes=1)

        def run(module, **kwargs):
            fresh = model.copy()
            np.random.seed(42)
            table = module.gapsplit(fresh, 20, fva=fva.copy(), max_tries=60, quiet=True,
                                    secondary_frac=0 if solver == "glpk" else 0.05, **kwargs)
            return table, np.random.get_state()

        original = reference()
        a, ra = run(original, **({"gap_method": "sort"} if original is gs else {}))
        # A fallback to sorting would compare the original method to itself.
        with patch.object(gs, "_maxgap", side_effect=AssertionError("unexpected sorting")):
            b, rb = run(gs, gap_method="indexed", gap_threads=2)
        self.assertEqual(a.shape, (20, len(model.reactions)))
        self.assertTrue(np.isfinite(a.to_numpy()).all())
        self.assertEqual(a.to_numpy().dtype, np.float64)
        self.assertEqual(b.to_numpy().dtype, np.float64)
        pd.testing.assert_frame_equal(a, b, check_exact=True)
        np.testing.assert_array_equal(bits(a), bits(b))
        np.testing.assert_equal(ra, rb)
        print(f"Matched {a.size} flux values bit for bit and final NumPy RNG state.")


if __name__ == "__main__":
    unittest.main()
