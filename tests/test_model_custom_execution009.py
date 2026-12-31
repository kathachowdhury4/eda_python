"""Checkpoint 009: explicit input execution is distinct from prepared evidence."""
import json
import unittest
from eda.catalog import DATA
from eda.models import MODELS
from eda.module_runtime import expected_binding,solve_custom,validate_custom,check_module,solve_module
from eda.errors import ValidationError,UnsupportedError

class ModelCustomExecutionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.unbound=None;cls.blocked=None;cls.nominal=None
        with (DATA/"model_configuration_design_trace.jsonl").open() as f:
            for line in f:
                r=json.loads(line)
                if r["family_id"]=="D01-F01":
                    if r["profile_id"]=="P01" and r["configuration_slot"]==1:cls.nominal=r
                if cls.unbound is None and r["family_id"] in MODELS and expected_binding(r)[0]=="unbound_configuration":cls.unbound=r
                if cls.blocked is None and r["family_id"]=="D03-F04":cls.blocked=r
                if cls.nominal and cls.unbound and cls.blocked:break

    def test_unbound_custom_execution_is_exploratory(self):
        r=self.unbound;state,p,e=expected_binding(r)
        self.assertEqual(state,"unbound_configuration")
        model=MODELS[r["family_id"]]
        result=solve_custom(r,state,p,e,model.parameters())
        self.assertEqual(result["qualification"],"not_qualified")
        self.assertEqual(result["execution_kind"],"custom_exploratory")
        self.assertEqual(result["profile_binding"],state)
        self.assertEqual(expected_binding(r),(state,p,e))

    def test_incomplete_and_extra_inputs_rejected(self):
        r=self.nominal;state,p,e=expected_binding(r)
        with self.assertRaises(ValidationError):solve_custom(r,state,p,e,{"v0":.2})
        with self.assertRaises(ValidationError):solve_custom(r,state,p,e,{**p,"unrecognized":4})

    def test_caller_reference_is_not_independent_qualification(self):
        r=self.nominal;state,p,e=expected_binding(r)
        a=validate_custom(r,state,p,e,p,e,"user-supplied fixture")
        self.assertTrue(a["passed"]);self.assertEqual(a["validation_kind"],"caller_supplied_reference")
        self.assertEqual(a["qualification"],"not_qualified")
        b=validate_custom(r,state,p,e,p,{"midpoint_v":1000.},"intentional bad reference")
        self.assertFalse(b["passed"])
        with self.assertRaises(ValidationError):validate_custom(r,state,p,e,p,e,"")

    def test_blocked_exact_compact_family_cannot_be_bypassed(self):
        r=self.blocked;state,p,e=expected_binding(r)
        with self.assertRaises(UnsupportedError):solve_custom(r,state,p,e,{})
        with self.assertRaises(UnsupportedError):solve_module(r,state,p,e)
