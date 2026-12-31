import importlib
import unittest
from eda import family_grid as g
from eda.expansion import summary as expansion_summary
from eda.errors import ValidationError,UnsupportedError
from eda.models import MODELS

class FamilyGridTest(unittest.TestCase):
    def test_allocation_total(self):
        s=g.summary()
        self.assertEqual(s["family_count"],400)
        self.assertEqual(s["total_allocations"],4000000)
        self.assertEqual(s["new_allocation_slots"],3920000)
        self.assertEqual(expansion_summary()["new_executable_configurations"],500000)
    def test_all_modules_and_id_endpoints(self):
        ids=set()
        for f in g.all_families():
            m=importlib.import_module("eda.family_modules."+f.lower().replace("-","_"))
            self.assertEqual(m.CONFIGURATION_COUNT,10000)
            for slot in (1,200,201,10000):
                aid=g.allocation_id(f,slot)
                self.assertEqual(g.parse(aid),(f,slot))
                self.assertNotIn(aid,ids);ids.add(aid)
            self.assertEqual(m.parameter_template() is not None,f in MODELS)
    def test_bound_execution_and_trace(self):
        for f in ("D03-F01","D05-F16","D06-F04","D15-F01","D18-F07","D19-F17"):
            cfg=g.configuration(f,201)
            self.assertEqual(cfg["status"],"executable_synthetic_reference")
            self.assertTrue(cfg["brd_ids"])
            self.assertTrue(g.validate(f,201)["passed"])
    def test_invalid_and_blocked(self):
        for aid in ("EDA4-D01-F01-00001","EDA4-D01-F01-10001","EDA-090000"):
            with self.assertRaises(ValidationError):g.parse(aid)
        f=next(f for f in g.all_families() if f not in MODELS)
        with self.assertRaises(UnsupportedError):g.solve(f,201)
        self.assertIsNone(g.validate(f,201)["passed"])
        self.assertTrue(g.validate("D16-F07",201)["passed"])
    def test_page(self):
        p=g.page("D03-F01",9998,20)
        self.assertEqual(len(p["items"]),2)
        self.assertEqual(p["items"][-1]["slot"],10000)
        with self.assertRaises(ValidationError):g.page("D03-F01",0,1001)
    def test_original_preservation(self):
        x=g.configuration("D01-F01",1)
        self.assertEqual(x["id"],"EDA-000001")
        self.assertTrue(g.validate("D01-F01",1)["passed"])
    def test_custom_params(self):
        with self.assertRaises(ValidationError):g.solve("D16-F07",201,{})
        x=g.solve("D16-F07",201,g.parameter_template("D16-F07",201))
        self.assertEqual(x["execution_kind"],"custom_exploratory")
        self.assertTrue(x["result"]["metrics"]["equivalent"])

if __name__=="__main__":unittest.main()
