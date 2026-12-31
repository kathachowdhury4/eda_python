import unittest
from eda.upgrade064.reference import analytic,equilibrium
class Upgrade064(unittest.TestCase):
    def test_analytic(self):
        for p in ('electron','hole'):
            c=analytic(carrier=p);self.assertTrue(c['passed'],c)
    def test_equilibrium(self):
        for p in ('electron','hole'):
            c=equilibrium(carrier=p);self.assertTrue(c['passed'],c)
