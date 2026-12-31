"""Actual finite-volume 95 stages, budget boundaries, and fail-closed gates."""
import unittest
from eda.solver_depth import AdaptiveDepthBudget,adaptive_refine
from eda.cfd_bio_bridge import adaptive_slab_depth
from eda.errors import ValidationError

class Refinement95(unittest.TestCase):
    def test_default_stage_budget(self):
        self.assertEqual(AdaptiveDepthBudget().max_stages,95)
        with self.assertRaises(ValidationError):AdaptiveDepthBudget(max_stages=0)
        with self.assertRaises(ValidationError):AdaptiveDepthBudget(max_stages=True)
    def test_actual_bio_fvm_95(self):
        r=adaptive_slab_depth()
        self.assertEqual(r["status"],"verified_reference")
        self.assertEqual(r["stage_budget"],95)
        self.assertEqual(r["stages_executed"],95)
        self.assertEqual(r["resolution"],96)
        self.assertEqual([v["resolution"] for v in r["evidence"]],list(range(2,97)))
        self.assertTrue(all(v["physics_gate"] for v in r["evidence"]))
        self.assertTrue(all(a["error"]>b["error"] for a,b in zip(r["evidence"],r["evidence"][1:])))
        self.assertLess(r["reference_error"],.00011)
        self.assertGreater(r["grade"],99.98)
        self.assertLess(r["result"]["relative_conservation_error"],1e-8)
        self.assertAlmostEqual(r["result"]["net_outward_flux"],2.,places=8)
    def test_budget_94_fails_closed(self):
        r=adaptive_slab_depth(max_stages=94)
        self.assertEqual(r["status"],"blocked_unverified")
        self.assertEqual(r["stop_reason"],"stage_limit")
        self.assertEqual(r["stages_executed"],94)
        self.assertIsNone(r["result"])
    def test_earlier_accuracy_stops_early(self):
        r=adaptive_slab_depth(tolerance=.07)
        self.assertEqual(r["status"],"verified_reference")
        self.assertEqual(r["stages_executed"],4)
    def test_configurable_stage_budget(self):
        r=adaptive_refine(lambda n:{"n":n},lambda x:1/x["n"],lambda n:n,
            AdaptiveDepthBudget(2,300,300,1./101.,95.,10.,1.,100))
        self.assertEqual(r["stages_executed"],100)
        self.assertEqual(r["status"],"verified_reference")
