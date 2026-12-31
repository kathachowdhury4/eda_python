import unittest,tempfile,json
from pathlib import Path
import numpy as np
from eda.upgrade058.yee import plane_wave,solve
from eda.upgrade058.reference import wave_reference,conductive_reference
from eda.upgrade058.project import execute
from eda.workflow031 import verify
class Upgrade058(unittest.TestCase):
    def test_oblique(self):
        p=dict(shape=[8,9,10],spacing=[.001,.002,.003],epsilon_r=2.1,mu_r=1.3,courant=.75,steps=20,mode=[1,2,-1],polarization=[1.,.5,.25]);self.assertTrue(wave_reference(p,plane_wave(**p))['passed'])
    def test_passive_loss(self):
        shape=[5,6,7];p=dict(shape=shape,spacing=[.001]*3,epsilon_r=2.,mu_r=1.,conductivity_s_m=.3,courant=.8,steps=30,initial_e=np.ones((3,*shape)).tolist(),initial_h_a_m=0.);o=solve(**p);self.assertTrue(conductive_reference(p,o)['passed'])
    def test_export(self):
        p=dict(shape=[5,6,7],spacing=[.001]*3,epsilon_r=1.,mu_r=1.,courant=.9,steps=4,mode=[1,0,0],polarization=[0.,1.,0.])
        with tempfile.TemporaryDirectory() as root:
            dest=Path(root)/'run';r=execute(dict(mode='plane_wave',parameters=p),dest);self.assertTrue(r['reference']['passed']);self.assertTrue(verify(dest)['verified']);self.assertTrue((dest/'fields.vti').is_file())
