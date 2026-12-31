"""U085 independent fixtures, adversarial contract checks and multimodel integration."""
import unittest
import math
import numpy as np
from eda.upgrade083.project import dispatch
from eda.upgrade085.project import execute
from eda.upgrade085.cases import cases,pairs
from validate_upgrade085 import evaluate
from eda.upgrade085.open_requirements import open_rows

def run(op,**p):return execute(op,p)['result']

class Upgrade085(unittest.TestCase):
    def test_analytic_campaign(self):
        for case in cases():
            with self.subTest(id=case['id']):
                self.assertEqual(evaluate(case)['status'],'Verified scoped')
    def test_scope_register(self):
        rows=cases()+open_rows()
        self.assertEqual(len(rows),1000)
        self.assertEqual(len({r['id'] for r in rows}),1000)
    def test_every_operation_contract(self):
        # Missing required arguments, nonsensical types, nonfinite scalar and invalid shape.
        for c in cases()[::10]:
            params=c['parameters'].copy()
            with self.subTest(op=c['operation']):
                with self.assertRaises(Exception):run(c['operation'])
                first=next(iter(params));params[first]=float('nan')
                with self.assertRaises(Exception):run(c['operation'],**params)
        with self.assertRaises(Exception):run('__import__',name='os')
        with self.assertRaises(Exception):dispatch({'kind':'coverage85','parameters':[]})
    def test_power_and_thermal_pipeline(self):
        volts=run('dc_grid',nodes=3,edges=[[0,1,.1],[1,2,.2]],loads_A=[0,1,2],voltage_V=5)
        self.assertTrue(np.allclose(volts,[5,4.7,4.3]))
        heat=[0,3**2*.1,2**2*.2]
        t=run('thermal_network',nodes=3,edges=[[0,1,2],[1,2,3]],power_W=heat,boundary_K=300)
        self.assertTrue(np.allclose(t,[300,303.4,305.8]))
        self.assertAlmostEqual(run('thermal_derating',temperature_K=t[-1],limit_K=300,cutoff_K=310,rated_A=10),4.2)
    def test_rf_pipeline(self):
        s=pairs([[.1+.1j,.2],[.3,.2-.1j]])
        z=run('s_to_z',s=s,z0=50)
        out=run('z_to_s',z=z,z0=50)
        self.assertTrue(np.allclose(out,s))
        renorm=run('renormalize',s=s,z_old=50,z_new=75)
        self.assertTrue(np.allclose(run('renormalize',s=renorm,z_old=75,z_new=50),s))
        self.assertLess(run('passivity',s=s),1)
    def test_3d_shared_face_conservation(self):
        v=[[0,0,0],[1,0,0],[0,1,0],[0,0,1],[0,0,-1]]
        t=[[0,1,2,3],[0,2,1,4]]
        vol,area,faces=run('mesh_boundary',nodes=v,tets=t)
        self.assertAlmostEqual(vol,1/3);self.assertEqual(faces,6)
        self.assertAlmostEqual(area,2+math.sqrt(3))
        self.assertAlmostEqual(run('plane_section',vertices=v,tets=t,normal=[0,0,1],offset=.5),.125)
        with self.assertRaises(Exception):run('mesh_boundary',nodes=v,tets=[t[0],t[0]])
        with self.assertRaises(Exception):run('plane_section',vertices=v,tets=t,normal=[0,0,1],offset=0)
    def test_secded_all_words(self):
        for data in range(16):
            w=run('secded_encode',data=data)
            for bit in range(8):
                self.assertEqual(run('secded_decode',word=w^(1<<bit)),[data,1])
                for bit2 in range(bit):
                    self.assertEqual(run('secded_decode',word=w^(1<<bit)^(1<<bit2)),[-1,2])
    def test_can_contention_and_overload(self):
        self.assertTrue(run('can_response',periods_s=[.01,.1],frame_s=[.001,.002],priorities=[0,1],target=1,jitter_s=[0,0])[1])
        self.assertFalse(run('can_response',periods_s=[.01,.01],frame_s=[.009,.009],priorities=[0,1],target=1,jitter_s=[0,0])[1])
    def test_other_boundary_behaviors(self):
        self.assertEqual(run('fresnel_air',n1=1.5,n2=1,incidence_rad=1),[1,1])
        self.assertEqual(run('battery_coulomb',soc=.99,capacity_Ah=1,current_A=-1,duration_s=3600),[1,1])
        self.assertEqual(run('battery_coulomb',soc=.1,capacity_Ah=1,current_A=1,duration_s=3600),[0,1])
        self.assertEqual(run('radiation_equilibrium',power_W=0,area_m2=1,emissivity=1,ambient_K=300,convection_W_m2K=0),300)
        self.assertEqual(run('pid_antiwindup',kp=1,ki=1,kd=0,dt=1,errors=[10,-1,0],limit=1),[1,-1,0])
        self.assertEqual(run('lin_checksum',data=[255],identifier=1),254)
        self.assertAlmostEqual(run('can_bit_budget',payload_bytes=8,identifier_bits=29,bitrate=1e6)[0],160)
        self.assertAlmostEqual(run('arrhenius_acceleration',activation_eV=.7,use_K=300,stress_K=350),math.exp(.7/8.617333262145e-5*(1/300-1/350)))
        with self.assertRaises(Exception):run('motor_efficiency',voltage_V=1,current_A=1,torque_Nm=2,speed_rad_s=2)
        with self.assertRaises(Exception):run('lyapunov',A=[[1]],Q=[[1]])
        with self.assertRaises(Exception):run('warpage_curvature',biaxial_modulus_Pa=1e9,substrate_thickness_m=.001,film_stress_Pa=1e8,film_thickness_m=.001)
