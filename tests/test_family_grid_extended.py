"""Tests of extension contract, baseline preservation, and exact deck ingestion."""
import copy,hashlib,json,tempfile,unittest
from pathlib import Path
from eda import family_grid as g
from eda.family_grid_extended import STRATEGIES
from eda.compact_grid import CompactGridBundle
from eda.compact_equations import EquationDeckBackend
from eda.errors import ValidationError,UnsupportedError

def digest(obj):return hashlib.sha256(json.dumps(obj,sort_keys=True,separators=(",",":"),allow_nan=False).encode()).hexdigest()

def fixture_bundle():
    # A TEST-ONLY invented two-state algebraic system; never presented as
    # Gummel-Poon equations or as any real compact model.
    deck={"family_id":"D03-F04","implementation_version":"TEST_ONLY_linear_system",
          "parameters":{"v":{"lower":0.,"upper":10.,"unit":"V"}},
          "equations":[{"states":[{"name":"a","lower":"-20","upper":"20","initial":"1"},
                                   {"name":"b","lower":"-20","upper":"20","initial":"1"}],
                        "residuals":[{"expression":"a+b-v","scale":"1"},{"expression":"a-b","scale":"1"}],
                        "tolerance":1e-9,"max_evaluations":100},
                       {"name":"current","expression":"a if v >= 0 else -a"}],
          "outputs":["current","b"],"conservation":[{"expression":"a+b-v","atol":1e-8}]}
    payload={"schema_version":1,"deck":deck,"approved_deck_digest":digest(deck),
             "source":{"publisher":"test-only","release":"test-only","license":"test-only","locator":"local constructed fixture"},
             "fixtures":[]}
    for slot,v in ((1,2.),(201,4.),(10000,6.),(2,8.)):
        payload["fixtures"].append({"slot":slot,"parameters":{"v":v},"expected":{"current":v/2,"b":v/2},
                                   "reference_source":"independent algebraic test expression v/2","rtol":1e-6,"atol":1e-9})
    return payload

class ExtensionTests(unittest.TestCase):
    def test_candidate_counts(self):
        count=g.summary()
        self.assertEqual(count["recipe_families"],382)
        self.assertEqual(count["new_recipe_candidate_slots"],3743600)
        self.assertEqual(count["finite_semantic_space_families"],0)
        self.assertEqual(count["missing_exact_solver_families"],18)
    def test_extensions_and_originals(self):
        for f in STRATEGIES:
            self.assertNotEqual(g.parameter_template(f,1),g.parameter_template(f,201))
            self.assertTrue(g.validate(f,1)["passed"],f)
            for slot in (201,202,300,9021,10000):
                c=g.configuration(f,slot)
                self.assertEqual(c["strategy_revision"],"extended-v1")
                self.assertTrue(g.validate(f,slot)["passed"],(f,slot))
    def test_counterexample_and_approval(self):
        v=STRATEGIES["D16-F07"].run({"width":4,"lhs_a":3,"lhs_b":9,"rhs_a":3,"rhs_b":8,"lhs_offset":1,"rhs_offset":1})
        self.assertFalse(v["metrics"]["equivalent"]);self.assertNotEqual(v["counterexample"]["left"],v["counterexample"]["right"])
        p=g.parameter_template("D20-F09",201)
        p["approved_hash"]="b"*64
        self.assertEqual(STRATEGIES["D20-F09"].run(p)["metrics"]["reason"],"hash_mismatch")
        p["allowlisted"]=False
        self.assertEqual(STRATEGIES["D20-F09"].run(p)["metrics"]["reason"],"not_allowlisted")

class CompactBundleTests(unittest.TestCase):
    def test_exact_bundle_explicit(self):
        payload=fixture_bundle()
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/"bundle.json";p.write_text(json.dumps(payload))
            bundle=g.compact_bundle("D03-F04",p,digest(payload))
            self.assertEqual(bundle.inventory()["fixture_slots"],4)
            self.assertEqual(bundle.inventory()["missing_slots"],9996)
            for slot in (1,2,201,10000):self.assertTrue(bundle.validate(slot)["passed"])
            self.assertIsNone(bundle.validate(202)["passed"])
            with self.assertRaises(UnsupportedError):bundle.solve(202)
            with self.assertRaises(ValidationError):g.compact_bundle("D03-F05",p,digest(payload))
            self.assertIsNone(g.validate("D03-F04",201)["passed"])
    def test_admission_failure_and_duplicate(self):
        p=fixture_bundle()
        with self.assertRaises(ValidationError):CompactGridBundle(p,"0"*64)
        q=copy.deepcopy(p);q["fixtures"][0]["expected"]["current"]=999.
        with self.assertRaises(ValidationError):CompactGridBundle(q,digest(q))
        q=copy.deepcopy(p);q["fixtures"][1]["parameters"]=q["fixtures"][0]["parameters"]
        with self.assertRaises(ValidationError):CompactGridBundle(q,digest(q))
    def test_unadmitted_reference_failure(self):
        p=fixture_bundle()
        # Three smallest slots are 1,2,201. A bad held-out reference must
        # fail per-slot comparison even when the admission fixtures pass.
        p["fixtures"][2]["expected"]["current"]=999.
        b=CompactGridBundle(p,digest(p));self.assertFalse(b.validate(10000)["passed"])
    def test_unsafe_piecewise_rejected(self):
        p=fixture_bundle()
        p["deck"]["equations"][1]["expression"]="a if __import__('os') else -a"
        with self.assertRaises(ValidationError):EquationDeckBackend(p["deck"])

if __name__=="__main__":unittest.main()
