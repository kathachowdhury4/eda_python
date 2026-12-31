import unittest,numpy as np
from eda.upgrade068.bipolar import solve,uniform_case,ohmic_contacts
from eda.upgrade063.poisson_boltzmann import solve as equilibrium
class BipolarTests(unittest.TestCase):
    def test_uniform_bias(self):
        for bias in (0.01,-0.02,0.05):
            spec,ref=uniform_case((8,4,4),(1e-6,.5e-6,.5e-6),bias=bias)
            r=solve(**spec)
            self.assertLess(abs(r['total_contact_current_a']['x_max']-ref)/abs(ref),1e-5)
            self.assertLess(r['residual_history'][-1]['poisson_residual'],1e-7)
    def test_pn_equilibrium(self):
        shape=(8,3,3);D=np.zeros(shape);D[:4]=-2e20;D[4:]=2e20
        lengths=(1e-6,.3e-6,.3e-6);contacts=ohmic_contacts(shape,D,1e16,300.,{'x_min':0.,'x_max':0.})
        r=solve(shape,lengths,11.7,1e16,D,300.,.14,.045,contacts)
        e=equilibrium(shape,lengths,11.7,1e16,D,300.,{k:v['potential_v'] for k,v in contacts.items()})
        self.assertLess(np.max(np.abs(np.asarray(r['potential_v'])-np.asarray(e['potential_v']))),1e-6)
        self.assertLess(max(abs(x) for x in r['total_contact_current_a'].values()),1e-10)
    def test_charge_neutrality(self):
        spec,ref=uniform_case((4,3,3),(1e-6,.4e-6,.4e-6),bias=0.)
        r=solve(**spec);self.assertLess(r['gauss_absolute_error_c'],1e-20)
if __name__=='__main__':unittest.main()
