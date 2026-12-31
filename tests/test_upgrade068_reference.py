import unittest,tempfile,pathlib,numpy as np
from eda.upgrade068.reference import smooth_junction
from eda.upgrade068.bipolar import solve
from eda.upgrade068.project import execute
class IndependentJunctionTests(unittest.TestCase):
    def test_continuum_reference(self):
        spec,ref=smooth_junction((24,3,3),(1e-6,.2e-6,.2e-6),bias=.02)
        r=solve(**spec)
        self.assertLess(np.linalg.norm(np.asarray(r['potential_v'])[:,0,0]-ref['potential_v'])/np.linalg.norm(ref['potential_v']),.05)
        self.assertLess(abs(r['total_contact_current_a']['x_max']-ref['x_max_current_a'])/abs(ref['x_max_current_a']),.05)
    def test_project(self):
        with tempfile.TemporaryDirectory() as d:
            out=pathlib.Path(d)/'tcad'
            r=execute({'mode':'uniform_reference','parameters':{'shape':[8,4,4],'lengths_m':[1e-6,.3e-6,.3e-6],'bias':.025}},out)
            self.assertGreaterEqual(r['reference']['grade'],95)
            self.assertTrue((out/'device_fields.vti').exists());self.assertTrue((out/'viewer.html').exists());self.assertTrue((out/'manifest.json').exists())
if __name__=='__main__':unittest.main()
