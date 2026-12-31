import unittest
from eda.upgrade078.catalog import DEVICES, UNAVAILABLE
from eda.upgrade078.native import compare, solve
from eda.compact_provider import BLOCKED_FAMILIES

class NativeIntegration(unittest.TestCase):
    def test_catalog(self):
        self.assertEqual(set(DEVICES)|set(UNAVAILABLE),set(BLOCKED_FAMILIES))
        self.assertFalse(set(DEVICES)&set(UNAVAILABLE))
    def test_closed(self):
        with self.assertRaises(ValueError):solve("D03-F07")
        with self.assertRaises(ValueError):solve("D03-F04",n=101)
        with self.assertRaises(ValueError):solve("D03-F04",point=[100.,100.])
    def test_point(self):
        r=solve("D03-F04",point=[.65,1.])
        self.assertGreater(r["currents"]["d"][0],0.)
        self.assertAlmostEqual(sum(v[0] for v in r["currents"].values()),0.,places=10)
    def test_dynamic(self):
        from eda.upgrade078.dynamic import assess_ac,assess_transient
        a=assess_ac("D03-F04",[.55,1.],"g")
        t=assess_transient("D03-F09",[.8,.8],"d")
        self.assertTrue(a["passed"]);self.assertTrue(t["passed"])
        self.assertEqual(a["points"],100);self.assertEqual(t["points"],301)
    def test_native_grid(self):
        for family in DEVICES:
            with self.subTest(family=family):
                r=compare(family,5)
                self.assertEqual(r["tested"],25)
                self.assertEqual(r["passed"],25)
                self.assertFalse(r["industry_qualified"])
if __name__=="__main__":unittest.main()
