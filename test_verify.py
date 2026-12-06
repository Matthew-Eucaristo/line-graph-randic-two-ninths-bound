import math
import unittest
import verify


class TestLineGraphRandic(unittest.TestCase):
    def test_explicit_Fksm_matches_formula(self) -> None:
        for (k, s, m) in [(2, 2, 2), (3, 4, 5), (5, 7, 2)]:
            n, edges = verify.build_F_ksm(k, s, m)
            verify.check_simple_connected_bipartite(n, edges)
            R_exp = verify.randic_line_graph_explicit(n, edges)
            R_form, E_form = verify.formula_F_ksm(k, s, m)
            self.assertEqual(len(edges), E_form)
            self.assertAlmostEqual(R_exp, R_form, places=10)

    def test_explicit_cascade_matches_formula(self) -> None:
        for (L, M) in [(2, 4), (3, 4)]:
            n, edges = verify.build_F_cascade(L, M)
            verify.check_simple_connected_bipartite(n, edges)
            R_exp = verify.randic_line_graph_explicit(n, edges)
            R_form, E_form = verify.formula_F_cascade(L, M)
            self.assertEqual(len(edges), E_form)
            self.assertAlmostEqual(R_exp, R_form, places=8)

    def test_bounds(self) -> None:
        R1, E1 = verify.formula_F_ksm(500, 10**6, 1500)
        self.assertLess(R1 / E1, 0.25)
        R3, E3 = verify.formula_F_cascade(3, 10**4)
        self.assertLess(R3 / E3, math.sqrt(3.0) - 1.5)
        R8, E8 = verify.formula_F_cascade(8, 10**6)
        self.assertLess(R8 / E8, 0.223)


if __name__ == "__main__":
    unittest.main()
