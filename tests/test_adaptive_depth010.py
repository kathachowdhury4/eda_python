"""Depth controller tests and genuine CFD/Bio independent reference benchmarks."""
import unittest
from eda.solver_depth import AdaptiveDepthBudget,adaptive_refine,reference_grade
from eda.cfd_bio_bridge import adaptive_diffusion_depth,adaptive_pipe_depth
from eda.errors import ValidationError

class AdaptiveDepthTests(unittest.TestCase):
    def test_80_stages_not_hardcoded(self):
        # Synthetic numerical controller only: verified on stage 80, not a CFD claim.
        r=adaptive_refine(lambda n:{"n":n},lambda x:1/x["n"],lambda n:n,
            AdaptiveDepthBudget(2,100,100,.01235,95.,10.,1.))
        self.assertEqual(r["status"],"verified_reference")
        self.assertEqual(len(r["evidence"]),80)
        self.assertGreaterEqual(r["grade"],95)
    def test_grade_95_is_minimum(self):
        self.assertAlmostEqual(reference_grade(.05),95.)
        with self.assertRaises(ValidationError):AdaptiveDepthBudget(min_grade=94.99)
    def test_grade_not_enough_without_tolerance(self):
        r=adaptive_refine(lambda n:{"n":n},lambda _: .1,lambda n:n,
            AdaptiveDepthBudget(4,8,8,.01,95.,10.))
        self.assertEqual(r["status"],"blocked_unverified");self.assertIsNone(r["result"])
    def test_conservation_gate_is_mandatory(self):
        r=adaptive_refine(lambda n:{"n":n},lambda _:0.,lambda n:n,
            AdaptiveDepthBudget(4,8,8,.01,95.,10.),lambda _:False)
        self.assertEqual(r["status"],"blocked_unverified")
        self.assertIsNone(r["result"])
    def test_resource_gate(self):
        r=adaptive_refine(lambda n:{"n":n},lambda _:1.,lambda n:n**3,
            AdaptiveDepthBudget(4,32,70,.01,95.,10.))
        self.assertEqual(r["stop_reason"],"unknowns_limit")
    def test_real_bio(self):
        r=adaptive_diffusion_depth()
        self.assertEqual(r["status"],"verified_reference")
        self.assertGreaterEqual(r["grade"],99.6)
        self.assertTrue(r["evidence"][-1]["physics_gate"])
    def test_real_cfd(self):
        r=adaptive_pipe_depth()
        self.assertEqual(r["status"],"verified_reference")
        self.assertGreaterEqual(r["grade"],97.)
        self.assertTrue(r["evidence"][-1]["physics_gate"])
