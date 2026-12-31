import unittest
from eda.upgrade060.benchmarks import pulse_case,padded_case
class Upgrade060(unittest.TestCase):
    def test_outgoing_pulse(self):
        c=pulse_case(n=80,thick=10,steps=220);self.assertTrue(c['passed'],c);self.assertGreater(c['grade'],95)
    def test_3d_padded(self):
        c=padded_case(n=26,thick=6,steps=32);self.assertTrue(c['passed'],c);self.assertGreater(c['grade'],95)
