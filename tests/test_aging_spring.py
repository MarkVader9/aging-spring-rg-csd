"""
Automated verification test suite for the Generalized Aging Spring RG + CSD study.

Compatible with both standard-library unittest and pytest:
    python -m unittest discover -s tests -v
    pytest -v
"""

import os
import sys
import unittest
import numpy as np
from scipy.special import j0, j1

# Ensure repository root is importable when invoked via `python -m unittest`
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
if REPO_ROOT not in sys.path:
    sys.path.insert(0, REPO_ROOT)

from aging_spring_rg_analysis import (
    delta_adiabatic,
    extract_rg_wkb_and_bessel,
    find_bounded_solution_unit_energy,
    integrate_aging_spring,
    phi_accumulated,
    phi_total,
    stiffness,
    t_star_lambert,
)


class TestGeneralizedAgingSpring(unittest.TestCase):
    def test_lambert_w_adiabatic_breakdown_exact(self):
        """Verify t*(eps, p) solves |omega'(t*)| / omega(t*)^2 = 1 to machine precision."""
        cases = [
            (0.5, 0.25),
            (0.75, 0.08),
            (1.0, 0.05),
            (1.5, 0.0025),
            (2.0, 0.002),
        ]
        for p, eps in cases:
            with self.subTest(p=p, eps=eps):
                ts = t_star_lambert(eps, p)
                self.assertGreater(ts, 0.0)
                self.assertTrue(
                    np.isclose(delta_adiabatic(ts, eps, p), 1.0, rtol=1e-12, atol=1e-12),
                    msg=f"delta(t*) = {delta_adiabatic(ts, eps, p)} != 1",
                )

    def test_kneser_non_oscillation_condition(self):
        """Verify Kneser's sufficient criterion t^2 * k(t) -> 0 < 1/4 well past t*."""
        for p, eps in [(0.5, 0.25), (1.0, 0.05), (2.0, 0.002)]:
            with self.subTest(p=p, eps=eps):
                ts = t_star_lambert(eps, p)
                t_far = 3.0 * ts if p >= 1.0 else 6.0 * ts
                kneser_val = (t_far ** 2) * stiffness(t_far, eps, p)
                self.assertLess(kneser_val, 0.25)

    def test_classical_p1_exact_bessel_j0_benchmark(self):
        """
        For classical p = 1, x(t) = J_0((2/eps) * exp(-0.5 * eps * t)) is an exact
        bounded solution of x'' + exp(-eps * t) * x = 0. Verify DOP853 integration
        matches this exact analytic solution across both oscillatory and freezing phases.
        """
        eps = 0.05
        z0 = 2.0 / eps
        x0 = float(j0(z0))
        xp0 = float(j1(z0))

        ts = t_star_lambert(eps, 1.0)
        t_max = 2.2 * ts
        sol = integrate_aging_spring(eps, 1.0, t_max, [x0, xp0])

        t_eval = np.linspace(0.0, t_max, 500)
        z_eval = (2.0 / eps) * np.exp(-0.5 * eps * t_eval)
        x_exact = j0(z_eval)
        x_num = sol.sol(t_eval)[0]

        max_err = float(np.max(np.abs(x_num - x_exact)))
        self.assertLess(max_err, 1e-8)
        self.assertLess(abs(x_num[-1] - 1.0), 1e-3)

    def test_bounded_freezing_solution_theorem_iii(self):
        """Verify Theorem (iii) unit-energy bounded solution freezes with vanishing velocity."""
        for p, eps in [(0.5, 0.25), (1.0, 0.05), (2.0, 0.002)]:
            with self.subTest(p=p, eps=eps):
                ts = t_star_lambert(eps, p)
                t_max = 2.6 * ts if p >= 1.0 else 3.2 * ts
                _, y0_unit, sol_b = find_bounded_solution_unit_energy(eps, p, t_max)

                e0 = 0.5 * (y0_unit[0] ** 2 + y0_unit[1] ** 2)
                self.assertTrue(np.isclose(e0, 0.5, rtol=1e-12))
                self.assertLess(abs(sol_b.y[1, -1]), 1e-6)

    def test_rg_bessel_velocity_accuracy(self):
        """Verify matched RG-Bessel ballistic velocity matches DOP853 within leading-order O(1/ln(2/eps)) bounds."""
        cases = [
            (0.5, 0.25, 1.75, 6.0),   # matches Figure 1 horizon (5.05% error)
            (0.5, 0.25, 3.00, 8.5),   # fully converged far-field limit (slow sub-exponential tail)
            (1.0, 0.05, 2.00, 0.5),   # exact local Bessel for p = 1 (<0.35% error)
            (2.0, 0.002, 2.00, 2.0),  # accelerated degradation (~1.3% error)
        ]
        for p, eps, mult, max_rel_err_pct in cases:
            with self.subTest(p=p, eps=eps, mult=mult):
                ts = t_star_lambert(eps, p)
                sol = integrate_aging_spring(eps, p, mult * ts, [1.0, 0.0])
                info = extract_rg_wkb_and_bessel(sol, eps, p, ts)
                v_num = float(sol.y[1, -1])
                rel_err_pct = abs(info["v_pred"] - v_num) / abs(v_num) * 100.0
                self.assertLess(rel_err_pct, max_rel_err_pct)

    def test_accumulated_phase_converges_to_phi_total(self):
        """Verify Phi(t) increases monotonically and converges to Gamma(1 + 1/p) * (2/eps)^(1/p)."""
        p, eps = 1.5, 0.0025
        ts = t_star_lambert(eps, p)
        t_grid = np.linspace(0.0, 4.0 * ts, 200)
        ph = phi_accumulated(t_grid, eps, p)
        self.assertTrue(np.all(np.diff(ph) >= 0.0))
        self.assertTrue(np.isclose(ph[-1], phi_total(eps, p), rtol=1e-6))


if __name__ == "__main__":
    unittest.main()
