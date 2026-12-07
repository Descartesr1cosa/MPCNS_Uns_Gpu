"""Small deterministic tests of scientific diagnostic rejection/acceptance."""
import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"tools"))
from analyze_convergence import boundaries, reference, steady, peak

SW = {"n_cm3": 5, "p_nPa": .007, "u_km_s": [-400, 0, 0], "B_nT": [0, -2.5, 5]}


def profile():
    rows = []
    for i in range(65):
        x = 4+i*.25
        mp = .5*(1+math.tanh((x-10.3)/.15))
        bs = .5*(1+math.tanh((x-14.2)/.12))
        rows.append({"x_Re": x, "x_lo_Re": x-.125, "x_hi_Re": x+.125,
                     "n_cm3": (2+18*mp)*(1-bs)+5*bs, "p_nPa": .4*(1-bs)+.007*bs,
                     "ux_km_s": -100*(1-bs)-400*bs, "Bx_nT": 0, "By_nT": -2.5, "Bz_nT": 5,
                     "J_nA_m2": math.exp(-((x-10.3)/.35)**2)+.1*math.exp(-((x-14.2)/.3)**2),
                     "Mfast_x": .5*(1-bs)+6*bs, "beta_star": .2+4*mp})
    return rows


class DiagnosticsTests(unittest.TestCase):
    def test_empirical_units(self):
        r = reference(SW)
        self.assertAlmostEqual(r["Pdyn_nPa"], 1.338097538952, places=11)
        self.assertAlmostEqual(r["MP_Shue98_Re"], 10.9936708274, places=8)
        self.assertAlmostEqual(r["BS_Jelinek12_Re"], 14.3667595241, places=8)

    def test_nonuniform_parabola(self):
        x = [0, .7, 2]
        self.assertAlmostEqual(peak(x, [3-(v-.9)**2 for v in x], 1), .9)

    def test_identifiable_synthetic_fronts(self):
        b = boundaries(profile(), SW)
        self.assertTrue(b["MP_identified"], b)
        self.assertTrue(b["BS_identified"], b)
        self.assertAlmostEqual(b["MP_candidate_Re"], 10.3, delta=.125)
        self.assertAlmostEqual(b["BS_candidate_Re"], 14.2, delta=.125)

    def test_dense_initial_front_is_not_a_bow_shock(self):
        rows = profile()
        for r in rows:
            r["n_cm3"] = 5+345*(.5-.5*math.tanh((r["x_Re"]-8)/.3))
            r["p_nPa"] = .007
            r["Mfast_x"] = 6
            r["J_nA_m2"] = 0
        b = boundaries(rows, SW)
        self.assertIsNone(b["BS_candidate_Re"])
        self.assertFalse(b["MP_identified"])

    def test_dense_subfast_core_does_not_hide_an_outer_shock(self):
        rows = profile()
        for r in rows:
            r['n_cm3'] += 1000*(.5-.5*math.tanh((r['x_Re']-6)/.1))
        # The outer resolved front is unchanged. An unrelated, much steeper
        # inner density drop has no Mach transition and must not set its scale.
        b = boundaries(rows, SW)
        self.assertTrue(b['BS_identified'], b)
        self.assertAlmostEqual(b['BS_candidate_Re'], 14.2, delta=.125)

    def test_stronger_sheath_current_does_not_hide_magnetopause(self):
        rows = profile()
        for r in rows:
            r['J_nA_m2'] += 5*math.exp(-((r['x_Re']-13.8)/.2)**2)
        b = boundaries(rows, SW)
        self.assertTrue(b['MP_identified'], b)
        self.assertAlmostEqual(b['MP_candidate_Re'], 10.3, delta=.125)
        self.assertTrue(any(not p['separated_from_shock_stencil'] for p in b['current_peaks']))

    def test_only_shock_current_is_not_magnetopause(self):
        rows = profile()
        for r in rows:
            r['J_nA_m2'] = math.exp(-((r['x_Re']-13.8)/.2)**2)
        b = boundaries(rows, SW)
        self.assertIsNone(b['MP_candidate_Re'], b)
        self.assertFalse(b['MP_identified'])

    def test_uniform_and_contaminated_upstream(self):
        rows = profile()
        rows[-1]["p_nPa"] *= 10
        b = boundaries(rows, SW)
        self.assertFalse(b["BS_identified"])
        self.assertFalse(b["upstream_ok"])
        for r in rows:
            r.update(n_cm3=5, p_nPa=.007, ux_km_s=-400, Mfast_x=6, J_nA_m2=0, beta_star=100)
        b = boundaries(rows, SW)
        self.assertIsNone(b["MP_candidate_Re"])
        self.assertIsNone(b["BS_candidate_Re"])

    def test_complete_physical_window_and_failure_ledger(self):
        history = [{"time_s": t, "interval_s": 60, **{f"{reg}_{q}": .001 for reg in ("dayside", "global") for q in ("rho", "p", "u", "b")}}
                   for t in range(60, 601, 60)]
        positions = {t: {"MP_candidate_Re": 10.3, "BS_candidate_Re": 14.2, "MP_identified": True, "BS_identified": True}
                     for t in range(0, 601, 60)}
        diag = [{"E1_nd": 10, "E1_sync_abs_nd": 0, "E1_budget_error": 0, "divB_relative": 0}]
        self.assertTrue(steady(history, {"stop": "end_time"}, diag, positions)["passed"])
        self.assertFalse(steady(history[-4:], {"stop": "end_time"}, diag, positions)["passed"])
        self.assertFalse(steady(history, {"stop": "numerical_failure"}, diag, positions)["passed"])
        partial = dict(history[-1], time_s=601, interval_s=1)
        result = steady(history+[partial], {"stop": "end_time"}, diag, positions)
        self.assertEqual(result["window_end_s"], 600)
        diag[0]["E1_sync_abs_nd"] = 1
        self.assertFalse(steady(history, {"stop": "end_time"}, diag, positions)["passed"])


if __name__ == "__main__":
    unittest.main()
