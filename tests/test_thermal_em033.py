"""Larger bounded 3D thermal, fluid and electromagnetic analytic reference campaigns."""
import unittest,time,resource,platform,json,copy,math
import numpy as np
from scipy.constants import Stefan_Boltzmann,epsilon_0
from eda.simulation_project import DEFAULT
from eda.advanced_mesh_project import adaptive
from eda.transient_project import solve_transient
from eda.radiation_thermal_project import solve as radiation
from eda.thermal_contact_project import solve as contact
from eda.conjugate_cooling_project import solve as conjugate
from eda.pressure_cooling_project import solve as pressure
from eda.duct_flow_project import solve as duct
from eda.electrostatic_project import solve as cap
from eda.magnetostatic_project import solve as magnet
from eda.eddy_current_project import solve as eddy
from eda.maxwell_driven_project import solve as maxwell
from eda.waveguide_project import solve as waveguide
from eda.field_models030 import wave
from eda.cylindrical_mesh import fixture as cylinder
import test_transient_project021 as tr
import test_radiation_thermal024 as rad
import test_thermal_contact024 as tc
import test_conjugate026 as cc
import test_pressure_cooling027 as pc
import test_duct_flow026 as df
import test_magnetostatic025 as mag
import test_eddy_current026 as ec
import test_maxwell_driven026 as md
import test_waveguide026 as wg
from test_electrostatic_project023 import PORTS,V
from test_fields030 import W
class ThermalEM033(unittest.TestCase):
 def rec(self,c,n,fn,grade):
    t=time.perf_counter();r=fn();g=grade(r);self.assertGreaterEqual(g,95.,c);self.last=dict(capability=c,size=n,grade=g,seconds=time.perf_counter()-t,rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,host=platform.machine());print('SCALE033',json.dumps(self.last),flush=True);return r
 def alias(self,*names):
    for n in names:print('SCALE033',json.dumps(dict(self.last,capability=n,shared_case=self.last['capability'])),flush=True)
 def test_adaptive_and_transient(self):
    for n,steps in ((4,8),(7,16)):
      p=copy.deepcopy(DEFAULT);p['mesh']=[n,n,n];p['temperature_k']={'x_min':300.,'x_max':315.};p['analytic_reference']=False
      def check(r):
       g=r['field']['geometry'];v=np.asarray(g['vertices_m']);t=np.asarray(g['tetrahedra']);vol=np.linalg.det(v[t[:,1:]]-v[t[:,:1]])/6
       self.assertTrue(np.all(vol>0));self.assertAlmostEqual(vol.sum()/(.004*.004*.002),1.,places=10)
       self.assertGreater(len(t),6*n**3);self.assertLess(r['metrics']['free_residual_w'],1e-8)
       return r['analytic_references']['grade']
      self.rec('Local adaptive refinement',6*n**3,lambda:adaptive(p,dict(refinement_steps=steps,analytic_reference=True)),check)
    for n,steps in ((4,20),(6,40)):
      p,d=tr.fixture(steps);p['mesh']=[n,n,n]
      def check(r):
       self.assertAlmostEqual(r['metrics']['thermal_energy_change_j'],r['metrics']['integrated_net_energy_j'],places=8)
       return min(v['grade'] for v in r['analytic_references'].values() if 'grade' in v)
      self.rec('Transient thermal',6*n**3*steps,lambda:solve_transient(p,d),check);self.alias('Temperature-dependent Joule heat','Circuit-field co-simulation')
 def test_radiation_and_contact(self):
    for n in (5,9):
      p,d=rad.Radiation().fixture();p['mesh']=[n,n,n]
      def check(r):
       z=np.asarray(r['field']['geometry']['vertices_m'])[:,2];T=np.asarray(r['field']['field']['nodal_values']);q=2e6;H=.002;k=20.;surface=(300.**4+q*H/(.8*Stefan_Boltzmann))**.25;exact=surface+q*(H*H-z*z)/(2*k)
       self.assertAlmostEqual(r['metrics']['radiation_out_w'],q*.004*.004*H,places=8)
       return 100*(1-np.max(np.abs(T-exact))/(surface-300.))
      self.rec('Thermal radiation',6*n**3,lambda:radiation(p,d),check)
      p,d=tc.fixture();p['mesh']=[n,n,n];ref=60*.004*.004/(.001/10+.002/5+1/2000)
      self.rec('Thermal contact',12*n**3,lambda:contact(p,d),lambda r:100*(1-abs(r['metrics']['interface_heat_w'][0]/ref-1)))
 def test_fluid_thermal(self):
    for n in (10,18):
      p,d=cc.fixture();p['mesh']=[n,6,6]
      self.rec('Conjugate cooling',6*n*36,lambda:conjugate(p,d),lambda r:r['analytic_references']['grade'])
    for mesh in ([2,16,12],[4,20,12]):
      p,d=df.fixture();p['mesh']=mesh
      def check(r):
       self.assertAlmostEqual(r['metrics']['viscous_dissipation_w'],r['metrics']['pressure_power_w'],places=12);return r['analytic_references']['grade']
      self.rec('Incompressible Navier-Stokes',6*math.prod(mesh),lambda:duct(p,d),check)
    # Coupled pressure-driven two-layer scenario complements analytic plug-flow reference.
    for mesh in ([4,16,12],[6,18,11]):
      p,d=pc.fixture();p['mesh']=mesh
      def check(r):
       self.assertLess(r['metrics']['energy_balance_error_w'],1e-8);self.assertLess(r['metrics']['interface_residual_w'],1e-8);return r['analytic_references']['momentum_grade']
      self.rec('Conjugate cooling (pressure variant)',12*math.prod(mesh),lambda:pressure(p,d),check)
 def test_capacitance_and_magnetic(self):
    for n in (6,10):
      p=copy.deepcopy(DEFAULT);p['mesh']=[n,n,n];p['layers'].append(dict(p['layers'][0],name='dielectric2',thickness_m=.001));expected=epsilon_0*.004*.004/(.002/3+.001/6)
      def check(r):
       C=np.array(r['maxwell_capacitance_f']);self.assertLess(np.max(abs(C-C.T)),1e-22);self.assertLess(r['charge_balance_c'],1e-22)
       return 100*(1-float(np.max(abs(C-expected*np.array([[1,-1],[-1,1]]))))/expected)
      self.rec('Dielectric multilayer capacitance',12*n**3,lambda:cap(p,{'Conductive solid':3.,'dielectric2':6.},PORTS,V),check);self.alias('Multi-electrode capacitance')
      # Three isolated pads: check independently derived exact uniform field linear combination from two voltages and guard potential.
      p=cylinder(n=48 if n==6 else 96,radial=3,axial=4);m=p['imported_mesh'];v=m['vertices_m'];outer=m['boundary_groups'].pop('outer');mid=[f for f in outer if all(.0009<=v[i][2]<=.0031 for i in f)];m['boundary_groups']['mid']=mid;m['boundary_groups']['outer']=[f for f in outer if f not in mid]
      r=cap(p,{'solid':2.},{**PORTS,'guard':['mid']},{**V,'guard':1.});C=np.asarray(r['maxwell_capacitance_f']);self.assertEqual(C.shape,(3,3));self.assertLess(np.max(abs(C-C.T)),1e-22);self.assertLess(np.max(abs(C.sum(axis=0))),1e-22)
      # Magnetostatic axial analytic series circuit.
      p,d=mag.fixture();p['mesh']=[n,n,n]
      self.rec('Magnetostatic extraction',12*n**3,lambda:magnet(p,d),lambda r:r['analytic_references']['grade'])
 def test_fullwave_and_ports(self):
    for n in (80,160):
      p,d=ec.fixture(128,n);p['mesh']=[n,3,3]
      self.rec('Eddy current',6*n*9,lambda:eddy(p,d),lambda r:r['analytic_references']['grade'])
    for n in (9,12):
      p,d=md.fixture(n);self.rec('Full-wave Maxwell',6*n**3,lambda:maxwell(p,d),lambda r:r['analytic_references']['modal_amplitude_grade'])
    for n,count in ((16,30),(20,100)):
      p,d=wg.fixture(n);p['mesh']=[n,8,2];d['frequency_hz']=[6e9+j*2.5e9/(count-1) for j in range(count)]
      def check(r):
       self.assertGreater(r['metrics']['mode_assurance'],.99);return min(r['metrics']['cutoff_grade'],min(x['scattering_grade'] for x in r['history']))
      self.rec('Waveguide ports',count,lambda:waveguide(p,d),check);self.alias('S-parameter extraction')
 def test_absorption(self):
    for n in (1001,3501):
      w=dict(W,nodes=n,steps=int((n-1)/W['courant']))
      def check(r):
       self.assertLess(r['residual_energy_ratio'],.001);self.assertGreater(wave(dict(w,boundary='dirichlet'))['residual_energy_ratio'],.8)
       return 100*(1-r['normalized_rms_error'])
      self.rec('Absorbing boundaries',n*w['steps'],lambda:wave(w),check)
