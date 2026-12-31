import unittest,numpy as np
from eda.upgrade069.scatter import solve,slab_reference
class ScatterTests(unittest.TestCase):
    def test_empty_calibration(self):
        r=solve((4,4,128),(.0005,.0005,.0005),1.,steps=1800,pulse_width_s=5e-11,delay_s=2e-10,center_frequency_hz=12e9,frequencies_hz=(9e9,12e9))
        self.assertTrue(np.allclose(r['reflection_power'],0,atol=1e-12))
        self.assertTrue(np.allclose(r['transmission_power'],1,atol=1e-12))
    def test_dielectric_slab(self):
        shape=(4,4,128);er=np.ones(shape);er[:,:,60:76]=2.25
        r=solve(shape,(.0005,)*3,er,steps=2000,pulse_width_s=5e-11,delay_s=2e-10,center_frequency_hz=10e9,frequencies_hz=(7e9,10e9,13e9))
        ref=slab_reference(r['frequencies_hz'],.008,2.25)
        self.assertLess(max(abs(np.asarray(r['reflection_power'])-ref['reflection_power'])),.05)
        self.assertLess(max(abs(np.asarray(r['transmission_power'])-ref['transmission_power'])),.05)
if __name__=='__main__':unittest.main()
