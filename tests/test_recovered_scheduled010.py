"""Independent closed-form and exhaustive comparisons, including negative cases."""
import copy
import itertools
import unittest
import numpy as np
from scipy.optimize import brentq
from eda.geometry import mesh
from eda.tensor_thermal import tensor_thermal, radiating_slab
from eda.sat_miter import sat_miter
from eda.digital import NET, eval_net
from eda.errors import ValidationError, NumericalError
from eda.viewer import scene
from eda.mesh_solver import run_mesh_operation


class TensorThermalTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.v, cls.t, *_ = mesh(.01, .01, [{'name': 'die', 'thickness': .01,
                                          'conductivity': 1.}], 3, 3, 3)
        cls.k = [[5., 1., .4], [1., 4., .2], [.4, .2, 3.]]
        cls.boundary = np.flatnonzero(np.any((cls.v == 0) | (cls.v == .01), axis=1))
        cls.expected = 300 + cls.v @ np.array([1000., -500., 200.])
        cls.bc = [[int(i), float(cls.expected[i])] for i in cls.boundary]

    def test_affine_patch_and_flux(self):
        out = tensor_thermal(self.v, self.t, self.k, 0., self.bc)
        np.testing.assert_allclose(out['field']['nodal_values'], self.expected, atol=1e-8)
        flux = -np.array(self.k) @ np.array([1000., -500., 200.])
        np.testing.assert_allclose(out['field']['cell_heat_flux_w_m2'],
                                   np.tile(flux, (len(self.t), 1)), atol=1e-6)

    def test_radiation_closed_form(self):
        out = radiating_slab(4)
        # Independent 1-D exact heat balance, not a second FEM solve.
        exact = brentq(lambda x: 1.5*(600-x)/.004 - .85*5.670374419e-8*(x**4-300**4), 300, 600)
        self.assertAlmostEqual(out['metrics']['minimum_k'], exact, places=5)
        self.assertLess(out['metrics']['energy_imbalance_w'], 2e-7)
        self.assertLess(out['residual_history'][-1], out['residual_history'][0])
        self.assertGreater(out['metrics']['newton_iterations'], 0)

    def test_two_layer_tensor_series_resistance(self):
        v,t,mat,*_ = mesh(.01,.01,[{'name':'A','thickness':.002,'conductivity':1.},
            {'name':'B','thickness':.004,'conductivity':1.}],3,3,2)
        ks=np.array([np.diag([3.,4.,2.]),np.diag([7.,8.,8.])])[mat]
        low=np.flatnonzero(v[:,2]==0); high=np.flatnonzero(v[:,2]==.006)
        bc=[[int(i),300.] for i in low]+[[int(i),360.] for i in high]
        out=tensor_thermal(v,t,ks,0.,bc)
        expected=60/(.002/2+.004/8)
        np.testing.assert_allclose(np.array(out['field']['cell_heat_flux_w_m2'])[:,2],-expected,atol=1e-5)
        interface=np.flatnonzero(v[:,2]==.002)
        np.testing.assert_allclose(np.array(out['field']['nodal_values'])[interface],340.,atol=1e-8)

    def test_invalid_tensor_and_face(self):
        for k in ([[1,2,0],[0,1,0],[0,0,1]], [[1,0,0],[0,-1,0],[0,0,1]]):
            with self.assertRaises(ValidationError): tensor_thermal(self.v,self.t,k,0.,self.bc)
        with self.assertRaises(ValidationError):
            tensor_thermal(self.v,self.t,self.k,0.,self.bc,[dict(face=[0,1,2],emissivity=2.,ambient=300.)])
        with self.assertRaises(ValidationError): tensor_thermal(self.v,self.t,self.k,0.,[])

    def test_nonconvergence_rejected(self):
        with self.assertRaises(NumericalError):
            tensor_thermal(self.v,self.t,self.k,1e20,self.bc,max_iterations=1)

    def test_dispatch_and_scene(self):
        p=dict(vertices=self.v.tolist(),tetrahedra=self.t.tolist(),conductivity_tensor=self.k,
               source=0.,dirichlet=self.bc)
        out=run_mesh_operation('tensor_thermal',p)
        self.assertEqual(out['qualification'],'not_qualified')
        self.assertEqual(len(out['output_hash']),64)
        s=scene('Tensor thermal','D15-F03',out['result'],'Tensor FEM')
        self.assertEqual(s['vectors'][0]['association'],'cell centres')


class SATMiterTests(unittest.TestCase):
    def test_de_morgan(self):
        a={'inputs':['a','b'],'gates':[{'id':'y','op':'NAND','args':['a','b']}],'outputs':['y']}
        b={'inputs':['b','a'],'gates':[{'id':'n1','op':'NOT','args':['a']},
           {'id':'n2','op':'NOT','args':['b']},{'id':'y','op':'OR','args':['n1','n2']}],'outputs':['y']}
        self.assertEqual(sat_miter(a,b)['status'],'unsat_miter')

    def test_counterexample_exhaustive(self):
        for op in ['AND','OR','XOR','NAND','NOR']:
            candidate=copy.deepcopy(NET); candidate['gates'][0]['op']=op
            exact=all(eval_net(NET,dict(zip(NET['inputs'],x)))==eval_net(candidate,dict(zip(NET['inputs'],x)))
                      for x in itertools.product((0,1),repeat=3))
            out=sat_miter(NET,candidate)
            self.assertEqual(out['metrics']['equivalent'],exact)
            if not exact:
                c=out['counterexample'];self.assertNotEqual(eval_net(NET,c['inputs']),eval_net(candidate,c['inputs']))

    def test_wide_xor(self):
        ins=[f'a{i}' for i in range(12)]
        a={'inputs':ins,'gates':[{'id':'y','op':'XOR','args':ins}],'outputs':['y']}
        b=copy.deepcopy(a);b['gates'][0]['args']=ins[:-1]
        self.assertFalse(sat_miter(a,b)['metrics']['equivalent'])

    def test_invalid_cycle_and_ports(self):
        bad=copy.deepcopy(NET);bad['gates'][0]['args']=['y','a']
        with self.assertRaises(ValidationError):sat_miter(NET,bad)
        bad=copy.deepcopy(NET);bad['outputs']=['n1']
        with self.assertRaises(ValidationError):sat_miter(NET,bad)

if __name__=='__main__':unittest.main()
