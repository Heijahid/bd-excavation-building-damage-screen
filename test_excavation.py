#!/usr/bin/env python3
"""Unit tests for excavation.py. Run: python3 -m unittest -v"""

import math
import unittest

import excavation as ex


class TestTrough(unittest.TestCase):
    def test_shape_endpoints(self):
        self.assertEqual(ex.trough_shape(0.0), 1.0)
        self.assertEqual(ex.trough_shape(1.0), 0.0)
        self.assertEqual(ex.trough_shape(2.5), 0.0)

    def test_settlement_at_wall_and_influence_edge(self):
        self.assertAlmostEqual(ex.trough_settlement(0.0, 0.05, 27.0), 0.05)
        self.assertEqual(ex.trough_settlement(27.0, 0.05, 27.0), 0.0)
        self.assertEqual(ex.trough_settlement(40.0, 0.05, 27.0), 0.0)

    def test_shape_monotone_decreasing(self):
        vals = [ex.trough_shape(t / 20.0) for t in range(21)]
        for a, b in zip(vals, vals[1:]):
            self.assertGreaterEqual(a, b)

    def test_trough_integral_sanity(self):
        # Integral of f(t) over [0,1] is exactly 5/12.
        n = 20000
        approx = sum(ex.trough_shape((i + 0.5) / n) for i in range(n)) / n
        self.assertAlmostEqual(approx, 5.0 / 12.0, places=4)


class TestDewatering(unittest.TestCase):
    def test_hand_check(self):
        # mv=0.5 m2/MN, drawdown 2 m at x=0, layer 6 m:
        # delta_sigma = 9.81*2 = 19.62 kPa = 0.01962 MN/m2
        # s = 0.5 * 0.01962 * 6 = 0.05886 m
        s = ex.dewatering_settlement(0.0, 2.0, 27.0, 6.0, 0.5)
        self.assertAlmostEqual(s, 0.05886, places=9)

    def test_drawdown_decays_with_distance(self):
        near = ex.dewatering_settlement(2.0, 2.0, 27.0, 6.0, 0.5)
        far = ex.dewatering_settlement(20.0, 2.0, 27.0, 6.0, 0.5)
        self.assertGreater(near, far)
        self.assertGreater(far, 0.0)

    def test_zero_drawdown_zero_settlement(self):
        self.assertEqual(ex.dewatering_settlement(3.0, 0.0, 27.0, 6.0, 0.5),
                         0.0)


class TestDamageCategory(unittest.TestCase):
    def test_beta_boundaries(self):
        self.assertEqual(ex.category_from_beta(1.0 / 2000.0), 0)
        self.assertEqual(ex.category_from_beta(1.0 / 700.0), 1)
        self.assertEqual(ex.category_from_beta(1.0 / 400.0), 2)
        self.assertEqual(ex.category_from_beta(1.0 / 200.0), 3)
        self.assertEqual(ex.category_from_beta(1.0 / 100.0), 4)
        self.assertEqual(ex.category_from_beta(1.0 / 50.0), 5)

    def test_beta_exactly_on_boundary_stays_lower(self):
        self.assertEqual(ex.category_from_beta(1.0 / 500.0), 1)
        self.assertEqual(ex.category_from_beta(1.0 / 300.0), 2)

    def test_strain_boundaries(self):
        self.assertEqual(ex.category_from_strain(0.0001), 0)   # 0.01%
        self.assertEqual(ex.category_from_strain(0.0004), 1)   # 0.04%
        self.assertEqual(ex.category_from_strain(0.0006), 2)   # 0.06%
        self.assertEqual(ex.category_from_strain(0.0010), 3)   # 0.10%
        self.assertEqual(ex.category_from_strain(0.0020), 4)   # 0.20%
        self.assertEqual(ex.category_from_strain(0.0040), 5)   # 0.40%

    def test_worse_of_two_governs(self):
        cat, cat_beta, cat_strain = ex.damage_category(1.0 / 2000.0, 0.002)
        self.assertEqual((cat, cat_beta, cat_strain), (4, 0, 4))

    def test_condition_factor_worsens(self):
        good, _, _ = ex.damage_category(1.0 / 600.0, 0.0004, 0.8)
        poor, _, _ = ex.damage_category(1.0 / 600.0, 0.0004, 1.5)
        self.assertGreater(poor, good)


class TestAssess(unittest.TestCase):
    def test_worked_example_headline(self):
        a = ex.assess(**ex.EXAMPLE)
        self.assertAlmostEqual(a["delta_h_max_mm"], 57.6, places=6)
        self.assertAlmostEqual(a["s_max_mm"], 43.2, places=6)
        self.assertEqual(a["influence_distance_m"], 27.0)
        self.assertEqual(a["category"], 3)
        self.assertTrue(250 < a["beta_reciprocal"] < 300)

    def test_settlement_increases_with_depth(self):
        shallow = ex.assess(**dict(ex.EXAMPLE, excavation_depth=6.0))
        deep = ex.assess(**dict(ex.EXAMPLE, excavation_depth=12.0))
        self.assertGreater(deep["s_near_mm"], shallow["s_near_mm"])
        self.assertGreater(deep["delta_h_max_mm"],
                           shallow["delta_h_max_mm"])

    def test_beta_decreases_with_distance(self):
        near = ex.assess(**dict(ex.EXAMPLE, distance=2.0))
        far = ex.assess(**dict(ex.EXAMPLE, distance=18.0))
        self.assertGreater(near["beta"], far["beta"])
        self.assertGreater(near["s_near_mm"], far["s_near_mm"])

    def test_pile_transmits_less_than_shallow(self):
        shallow = ex.assess(**ex.EXAMPLE)
        pile = ex.assess(**dict(ex.EXAMPLE, foundation="pile"))
        self.assertLess(pile["s_near_mm"], shallow["s_near_mm"])
        self.assertLess(pile["beta"], shallow["beta"])
        self.assertAlmostEqual(pile["s_near_mm"] / shallow["s_near_mm"],
                               0.35, places=9)

    def test_stiffer_support_less_movement(self):
        flex = ex.assess(**dict(ex.EXAMPLE, support="sheet_pile"))
        stiff = ex.assess(**dict(ex.EXAMPLE, support="diaphragm_wall"))
        self.assertGreater(flex["delta_h_max_mm"], stiff["delta_h_max_mm"])
        self.assertGreater(flex["beta"], stiff["beta"])

    def test_soft_clay_wider_trough_than_sand(self):
        soft = ex.assess(**ex.EXAMPLE)
        sand = ex.assess(**dict(ex.EXAMPLE, soil_type="sand"))
        self.assertEqual(soft["influence_distance_m"], 27.0)
        self.assertEqual(sand["influence_distance_m"], 18.0)

    def test_invalid_inputs_raise(self):
        with self.assertRaises(ValueError):
            ex.assess(**dict(ex.EXAMPLE, excavation_depth=0))
        with self.assertRaises(ValueError):
            ex.assess(**dict(ex.EXAMPLE, soil_type="peat"))
        with self.assertRaises(ValueError):
            ex.assess(**dict(ex.EXAMPLE, support="timber"))
        with self.assertRaises(ValueError):
            ex.assess(**dict(ex.EXAMPLE, condition_factor=3.0))
        with self.assertRaises(ValueError):
            ex.assess(**dict(ex.EXAMPLE, distance=-1.0))


class TestMonteCarloAndMitigation(unittest.TestCase):
    def test_mc_seeded_reproducible(self):
        a = ex.monte_carlo(n=500, seed=123, **ex.EXAMPLE)
        b = ex.monte_carlo(n=500, seed=123, **ex.EXAMPLE)
        self.assertEqual(a, b)

    def test_mc_probabilities_sane(self):
        mc = ex.monte_carlo(n=1000, seed=42, **ex.EXAMPLE)
        self.assertTrue(0.0 <= mc["p_category_ge3"]
                        <= mc["p_category_ge2"] <= 1.0)
        self.assertEqual(sum(mc["category_histogram"]), 1000)
        self.assertLess(mc["beta_p5"], mc["beta_p50"])
        self.assertLess(mc["beta_p50"], mc["beta_p95"])

    def test_every_mitigation_improves_or_holds(self):
        mit = ex.mitigations(n_mc=1000, seed=42, **ex.EXAMPLE)
        self.assertEqual(len(mit["ranked"]), 6)
        for row in mit["ranked"]:
            self.assertLessEqual(row["p_category_ge3"],
                                 mit["baseline_p_category_ge3"] + 1e-9)
        drops = [r["p_drop_per_lakh"] for r in mit["ranked"]]
        self.assertEqual(drops, sorted(drops, reverse=True))

    def test_sensitivity_shape(self):
        rows = ex.sensitivity(**ex.EXAMPLE)
        self.assertEqual(len(rows), 5)
        for row in rows:
            self.assertIn("low_beta", row)
            self.assertIn("high_beta", row)
        # More drawdown must not reduce beta.
        dd = [r for r in rows if r["parameter"] == "Drawdown at wall"][0]
        self.assertGreater(dd["high_beta"], dd["low_beta"])


class TestPortfolio(unittest.TestCase):
    def test_sample_csv_loads_and_ranks(self):
        buildings = ex.load_sample_buildings()
        self.assertEqual(len(buildings), 12)
        self.assertTrue(all(b["building_id"].startswith("SYN-B")
                            for b in buildings))
        ranked = ex.portfolio_ranking(buildings, n_mc=500)
        scores = [r["priority_score"] for r in ranked]
        self.assertEqual(scores, sorted(scores, reverse=True))
        self.assertEqual([r["rank"] for r in ranked],
                         list(range(1, 13)))

    def test_priority_formula_with_precomputed_p(self):
        b = dict(ex.EXAMPLE, building_id="SYN-T", occupants=100,
                 vulnerability=1.2, p_moderate=0.5)
        ranked = ex.portfolio_ranking([b])
        self.assertAlmostEqual(ranked[0]["priority_score"], 60.0)


if __name__ == "__main__":
    unittest.main()
