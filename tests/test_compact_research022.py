"""Independent numerical and integration tests; exact families stay blocked."""
import importlib,unittest
from eda import compact_research as r
from eda import family_grid as g
from eda.compact_provider import BLOCKED_FAMILIES
from eda.errors import ValidationError,UnsupportedError

class CompactResearchTests(unittest.TestCase):
    def test_family_coverage_scope_and_adapter(self):
        self.assertEqual(set(r.MODELS),BLOCKED_FAMILIES)
        inventory=r.inventory();self.assertEqual(inventory["research_cases"],180000)
        self.assertEqual(inventory["exact_release_slots_accepted"],0)
        for fid in BLOCKED_FAMILIES:
            module=importlib.import_module("eda.family_modules."+fid.lower().replace("-","_"))
            cfg=module.research_configuration(1)
            self.assertTrue(cfg["id"].startswith("RCD-"))
            self.assertEqual(cfg["linked_allocation_id"],g.allocation_id(fid,1))
            self.assertEqual(module.research_parameter_template(),r.MODELS[fid].card())
            self.assertIsNone(module.validate(1)["passed"])
            with self.assertRaises(UnsupportedError):module.solve(1)
            self.assertTrue(module.research_validate(1)["passed"],fid)
    def test_18_family_bias_extremes_and_middle(self):
        for fid in BLOCKED_FAMILIES:
            for slot in (1,100,101,1025,5050,9901,10000):
                x=r.validate(fid,slot)
                self.assertTrue(x["passed"],(fid,slot,x))
                self.assertGreaterEqual(x["grade"],95.)
                self.assertEqual(len(x["checks"]),7)
    def test_operationally_distinct_axes(self):
        for fid in BLOCKED_FAMILIES:
            points=[r.configuration(fid,s) for s in (1,2,101,10000)]
            self.assertEqual(len({p["input_hash"] for p in points}),4)
            i=[r.solve(fid,s)["metrics"]["output_current_a"] for s in (1,2,101)]
            # The two axes are canonical physical biases, not a row identifier.
            self.assertNotEqual(i[0],i[2],fid)
    def test_input_gate(self):
        for fid in BLOCKED_FAMILIES:
            with self.assertRaises(ValidationError):r.configuration(fid,0)
            with self.assertRaises(ValidationError):r.solve(fid,1,{"unknown":1})
            with self.assertRaises(ValidationError):r.solve(fid,1,{"temperature_k":0})
        with self.assertRaises(ValidationError):r.solve("D03-F21",1,{"vgs":1.})
        with self.assertRaises(ValidationError):r.solve("D03-F14",1,{"fin_count":1.5})
    def test_forward_bipolar_and_zero_drain(self):
        for fid in ["D03-F09","D03-F10","D03-F11","D03-F13","D03-F15","D03-F16","D03-F18","D03-F19","D03-F21","D03-F22","D03-F23","D03-F24"]:
            x=r.solve(fid,1,{"vds":0.})
            self.assertAlmostEqual(x["metrics"]["output_current_a"],0.,places=14)
        with self.assertRaises(ValidationError):r.solve("D03-F04",1,{"vbe":.8,"vce":.5})
    def test_parallel_reference_context(self):
        import concurrent.futures
        from eda.compact_research_reference import oracle
        points=[(f,r.configuration(f,5050)["parameters"]) for f in sorted(BLOCKED_FAMILIES)]
        expected=[oracle(*p) for p in points]
        with concurrent.futures.ThreadPoolExecutor(max_workers=6) as pool:
            measured=list(pool.map(lambda p:oracle(*p),points))
        self.assertEqual(expected,measured)
    def test_exact_count_not_inflated(self):
        self.assertEqual(g.summary()["implemented_families"],382)
        self.assertEqual(g.summary()["missing_exact_solver_families"],18)

if __name__=="__main__":unittest.main()
