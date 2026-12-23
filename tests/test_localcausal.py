import itertools
import random
import unittest
from fractions import Fraction as F

from localcausal.core import SCM, ball, mat_det, mat_inv, random_scm, skeleton, v_structures


class TestAlgebra(unittest.TestCase):
    def test_inv(self):
        A = [[F(2), F(1)], [F(1), F(3)]]
        Ai = mat_inv(A)
        self.assertEqual(Ai, [[F(3, 5), F(-1, 5)], [F(-1, 5), F(2, 5)]])

    def test_inv_singular(self):
        self.assertIsNone(mat_inv([[F(1), F(2)], [F(2), F(4)]]))

    def test_det(self):
        self.assertEqual(mat_det([[F(2), F(1)], [F(1), F(3)]]), F(5))
        self.assertEqual(mat_det([[F(1), F(2)], [F(2), F(4)]]), F(0))


class TestMotifs(unittest.TestCase):
    def test_collider_marginally_independent(self):
        s = SCM(3, [(0, 2, F(1, 2)), (1, 2, F(1, 3))])
        self.assertTrue(s.independent(0, 1))
        self.assertFalse(s.independent(0, 1, (2,)))

    def test_feedback_destroys_separability(self):
        s = SCM(3, [(0, 2, F(1, 2)), (1, 2, F(1, 3)), (2, 0, F(1, 4))])
        self.assertEqual(s.separating_sets(0, 1), [])
        self.assertTrue(s.has_cycle())

    def test_feedback_pcov_invariant(self):
        for t in [F(0), F(1, 100), F(1, 10), F(1, 2)]:
            s = SCM(3, [(0, 2, F(1, 2)), (1, 2, F(1, 3)), (2, 0, t)])
            self.assertEqual(s.partial_cov(0, 1, (2,)), F(-6, 49))

    def test_chain_sepset(self):
        s = SCM(3, [(0, 1, F(1, 2)), (1, 2, F(1, 3))])
        self.assertEqual(s.separating_sets(0, 2), [(1,)])

    def test_latent_inseparable(self):
        s = SCM(2, [], [[(0, F(1, 2)), (1, F(1, 3))]])
        self.assertEqual(s.separating_sets(0, 1), [])
        self.assertIn(1, s.true_adjacency()[0])

    def test_square_cycle_needs_both_neighbours(self):
        s = SCM(4, [(0, 1, F(1, 2)), (1, 2, F(1, 3)), (2, 3, F(1, 2)),
                    (3, 0, F(1, 3))])
        self.assertEqual(s.separating_sets(0, 2), [(1, 3)])

    def test_exact_cancellation(self):
        s = SCM(2, [(0, 1, F(-2, 15))], [[(0, F(1, 2)), (1, F(1, 3))]])
        self.assertEqual(s.sigma[0][1], F(0))
        self.assertTrue(s.independent(0, 1))

    def test_near_cancellation_linear(self):
        for eps in [F(1, 10), F(1, 100), F(1, 1000)]:
            s = SCM(2, [(0, 1, F(-2, 15) + eps)],
                    [[(0, F(1, 2)), (1, F(1, 3))]])
            self.assertEqual(s.sigma[0][1], F(5, 4) * eps)

    def test_singular_cycle_rejected(self):
        with self.assertRaises(ValueError):
            SCM(2, [(0, 1, F(1)), (1, 0, F(1))])


class TestDiscovery(unittest.TestCase):
    def test_dag_skeleton_recovers_adjacency(self):
        rng = random.Random(11)
        for _ in range(30):
            s = random_scm(rng, n=6, p_edge=0.25, cyclic=False, n_latent=(0,))
            ta = s.true_adjacency()
            adj, _, _, _ = skeleton(s, range(6))
            for x, y in itertools.combinations(range(6), 2):
                if y in adj[x]:
                    self.assertIn(y, ta[x])  # no false positives in a DAG

    def test_skeleton_symmetric_and_sepsets_valid(self):
        rng = random.Random(4)
        s = random_scm(rng, n=7, p_edge=0.25)
        adj, sep, q, u = skeleton(s, range(7))
        for x in range(7):
            for y in adj[x]:
                self.assertIn(x, adj[y])
        for (x, y), cond in sep.items():
            self.assertTrue(s.independent(x, y, cond))
            self.assertNotIn(y, adj[x])
        self.assertGreaterEqual(q, u)

    def test_cap_zero_only_marginal(self):
        s = SCM(3, [(0, 1, F(1, 2)), (1, 2, F(1, 3))])
        adj0, _, _, _ = skeleton(s, range(3), max_cond=0)
        self.assertIn(2, adj0[0])
        adj1, _, _, _ = skeleton(s, range(3), max_cond=1)
        self.assertNotIn(2, adj1[0])

    def test_v_structure_collider(self):
        s = SCM(3, [(0, 2, F(1, 2)), (1, 2, F(1, 3))])
        adj, sep, _, _ = skeleton(s, range(3))
        self.assertEqual(v_structures(adj, sep), [(0, 2, 1)])

    def test_no_v_structure_chain(self):
        s = SCM(3, [(0, 1, F(1, 2)), (1, 2, F(1, 3))])
        adj, sep, _, _ = skeleton(s, range(3))
        self.assertEqual(v_structures(adj, sep), [])

    def test_ball(self):
        adj = {0: {1}, 1: {0, 2}, 2: {1, 3}, 3: {2}}
        self.assertEqual(ball(adj, 0, 1), {0, 1})
        self.assertEqual(ball(adj, 0, 2), {0, 1, 2})
        self.assertEqual(ball(adj, 0, 9), {0, 1, 2, 3})

    def test_local_radius3_matches_global_small(self):
        rng = random.Random(3)
        for _ in range(20):
            s = random_scm(rng, n=8, p_edge=0.15)
            ta = s.true_adjacency()
            gadj, _, _, _ = skeleton(s, range(8))
            ladj, _, lq, _ = skeleton(s, ball(ta, 0, 3))
            self.assertEqual(ladj[0], gadj[0])

    def test_partial_corr_sq_bounds(self):
        rng = random.Random(6)
        s = random_scm(rng, n=6, p_edge=0.3)
        for x, y in itertools.combinations(range(6), 2):
            v = s.partial_corr_sq(x, y, (2,) if 2 not in (x, y) else ())
            self.assertGreaterEqual(v, 0)
            self.assertLessEqual(v, 1)

    def test_threshold_ci_removes_weak_edge(self):
        s = SCM(2, [(0, 1, F(-2, 15) + F(1, 1000))],
                [[(0, F(1, 2)), (1, F(1, 3))]])
        adj, _, _, _ = skeleton(s, range(2))
        self.assertIn(1, adj[0])
        adj_t, _, _, _ = skeleton(
            s, range(2),
            ci=lambda x, y, c: s.partial_corr_sq(x, y, c) < F(1, 10000))
        self.assertNotIn(1, adj_t[0])

    def test_random_scm_reproducible(self):
        a = random_scm(random.Random(42), n=6)
        b = random_scm(random.Random(42), n=6)
        self.assertEqual(a.sigma, b.sigma)
        self.assertEqual(a.edges, b.edges)


if __name__ == "__main__":
    unittest.main()
