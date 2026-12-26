"""Unit and invariant tests for Gravitational Sector math (M-01 / T-01)."""

from __future__ import annotations

import math
import unittest

from co_arising_gravity.constants import A0_M_S2, PHI0_OVER_C2
from co_arising_gravity.gravity import a_eff, f_coh, g_void, nu_mond, sigma_void


class TestGravityMath(unittest.TestCase):
    def test_a_eff_asymptotic_limits(self) -> None:
        # Shallow limit: |Phi| -> 0 implies a_eff -> a_0
        self.assertAlmostEqual(a_eff(0.0), A0_M_S2, places=18)
        # Crossover scale: |Phi| == |Phi_0| implies a_eff == 2 * a_0
        self.assertAlmostEqual(a_eff(PHI0_OVER_C2), 2.0 * A0_M_S2, places=18)
        # Symmetry in sign of Phi
        self.assertAlmostEqual(a_eff(-1.5e-4), a_eff(1.5e-4), places=18)

    def test_f_coh_identity_and_zones(self) -> None:
        for phi in (0.0, 5e-7, 2.58e-5, 1.5e-4, 2.15e-4):
            coh = f_coh(phi)
            self.assertGreater(coh, 0.0)
            self.assertLessEqual(coh, 1.0)
            # Exact identity from M-01: f_coh * a_eff == a_0
            self.assertAlmostEqual(coh * a_eff(phi), A0_M_S2, places=18)

        # Zone 1 isolated field: f_coh ~ 1.0
        self.assertGreater(f_coh(5e-7), 0.99)
        # Zone 3 dense cluster: f_coh << 1 (decouples EFE)
        self.assertLess(f_coh(1.5e-4), 0.05)

    def test_nu_mond_limits_and_validation(self) -> None:
        # Deep-MOND limit y << 1: nu(y) ~ 1 / sqrt(y)
        y_small = 1e-6
        self.assertAlmostEqual(nu_mond(y_small), 1.0 / math.sqrt(y_small), delta=1.0)
        # High-acceleration Newtonian limit y >> 1: nu(y) -> 1
        self.assertAlmostEqual(nu_mond(1e4), 1.0, places=12)
        with self.assertRaises(ValueError):
            nu_mond(0.0)

    def test_decoupled_efe_relieves_cluster_quenching(self) -> None:
        # A UDG in a dense cluster (|Phi_ext|/c^2 = 1.5e-4) must have higher internal
        # acceleration g_void than standard universal-EFE MOND (where f_coh = 1, a_eff = a_0).
        g_int = 1.0e-11
        g_ext = 2.0e-10
        phi_cluster = 1.5e-4

        g_standard_mond_efe = g_int * nu_mond(math.hypot(g_int, g_ext) / A0_M_S2)
        g_bv = g_void(g_int=g_int, g_ext=g_ext, phi_ext_over_c2=phi_cluster)
        self.assertGreater(g_bv, g_standard_mond_efe)

        # Velocity dispersion scales positively with sqrt(g_void * R_e / 3)
        r_e_m = 3.0e19  # ~1 kpc
        self.assertGreater(sigma_void(g_bv, r_e_m), sigma_void(g_standard_mond_efe, r_e_m))


if __name__ == "__main__":
    unittest.main()
