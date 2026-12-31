import unittest,tempfile
from pathlib import Path
from eda.upgrade063.reference import case,uniform,layered,junction
from eda.upgrade063.project import execute
from eda.workflow031 import verify
class Upgrade063(unittest.TestCase):
    def test_manufactured(self):
        c=case([8,9,10],[1e-6,.8e-6,1.2e-6]);self.assertTrue(c['passed'],c)
    def test_uniform(self):self.assertTrue(uniform()['passed'])
    def test_layered(self):
        c=layered();self.assertTrue(c['passed'],c)
    def test_junction(self):
        c=junction();self.assertTrue(c['passed'],c)
    def test_sealed_project(self):
        with tempfile.TemporaryDirectory() as root:
            d=Path(root)/'run';c=execute(dict(mode='manufactured',parameters=dict(shape=[8]*3,lengths_m=[1e-6]*3)),d);self.assertTrue(c['reference']['passed']);self.assertTrue(verify(d)['verified'])
