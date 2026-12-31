"""Explicit synthetic equation deck test; does not claim exact device model."""
import copy,math,unittest
from eda.compact_equations import EquationDeckBackend
from eda.compact_provider import CompactProviderRegistry,KnownReference
from eda.errors import ValidationError

def fixture():
    # Test only: series resistance with linear conductance; this is NOT a BSIM model.
    return {"family_id":"D03-F11","implementation_version":"synthetic-test-only",
      "parameters":{"v":{"lower":0.,"upper":2.,"unit":"V"},"r":{"lower":1.,"upper":10.,"unit":"ohm"},
                    "g":{"lower":.001,"upper":1.,"unit":"S"}},
      "equations":[{"name":"node","residual":"(v-node)/r - g*node","lower":"0","upper":"v+1","xtol":1e-12,"max_iter":100},
                   {"name":"drain","expression":"g*node"},{"name":"source","expression":"-drain"}],
      "outputs":["drain","source","node"],"conservation":[{"expression":"drain+source","atol":1e-12}]}
class TestCompactEquationDeck(unittest.TestCase):
    def test_implicit_known_analytic_reference(self):
        m=EquationDeckBackend(fixture());p={"v":1.,"r":5.,"g":.1}
        z=m.evaluate(p);self.assertAlmostEqual(z["node"],1/1.5);self.assertAlmostEqual(z["drain"],.1/1.5)
    def test_trusted_fixture_registration_and_boundary_rejection(self):
        m=EquationDeckBackend(fixture());r=CompactProviderRegistry()
        refs=[KnownReference({"v":v,"r":5.,"g":.1},{"drain":v*.1/1.5},"constructed exact linear fixture") for v in (.25,.5,1.)]
        with self.assertRaises(ValidationError):r.register(m,refs,"0"*64)
        r.register(m,refs,m.source_digest)
        self.assertAlmostEqual(r.evaluate("D03-F11",{"v":.75,"r":5.,"g":.1})["metrics"]["drain"],.05)
        with self.assertRaises(ValidationError):m.evaluate({"v":3.,"r":5.,"g":.1})
    def test_no_arbitrary_python_or_nonfinite(self):
        for bad in ("__import__('os')","v.__class__","[v][0]","v**100000000"):
            d=fixture();d["equations"][1]["expression"]=bad
            with self.assertRaises((ValidationError,ValueError)):
                m=EquationDeckBackend(d);m.evaluate({"v":1.,"r":5.,"g":.1})
    def test_conservation_failure_and_tamper_digest(self):
        d=fixture();a=EquationDeckBackend(d);d["equations"][2]["expression"]="drain"
        b=EquationDeckBackend(d);self.assertNotEqual(a.source_digest,b.source_digest)
        with self.assertRaises(ValidationError):b.evaluate({"v":1.,"r":5.,"g":.1})

    def test_module_route_requires_exact_family_and_approved_digest(self):
        import json
        from eda.catalog import DATA
        from eda.module_runtime import expected_binding,solve_compact_deck
        with (DATA/"model_configuration_design_trace.jsonl").open() as f:
            record=next(r for r in map(json.loads,f) if r["family_id"]=="D03-F11")
        state,p,e=expected_binding(record);self.assertEqual(state,"blocked_missing_solver")
        deck=fixture();m=EquationDeckBackend(deck)
        refs=[KnownReference({"v":v,"r":5.,"g":.1},{"drain":v*.1/1.5},"constructed exact linear fixture; not a BSIM deck") for v in (.25,.5,1.)]
        x=solve_compact_deck(record,state,p,e,deck,m.source_digest,refs,{"v":1.,"r":5.,"g":.1})
        self.assertEqual(x["qualification"],"not_qualified")
        self.assertAlmostEqual(x["result"]["metrics"]["drain"],1/15)
        with self.assertRaises(ValidationError):solve_compact_deck(record,state,p,e,deck,"0"*64,refs,{"v":1.,"r":5.,"g":.1})
        self.assertEqual(expected_binding(record),(state,p,e))
