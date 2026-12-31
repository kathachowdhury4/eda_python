"""Measured synthetic near-limit scale/refinement, independent exact or analytic checks."""
import unittest,math,time,resource,platform,json,copy
from eda.package_layout030 import placement,route,array
from eda.physical_signoff030 import pdn,lvs,erc,clock_project
from eda.digital_project029 import elaborate,equivalence,timing,timed_simulation
from eda.fpga_dft030 import map_luts,scan_insert
from eda.spice_project029 import run
from eda.rf_analysis030 import hb,load_pull,monte,rc_eye
from eda.field_models030 import rlgc,wave
from eda.reliability030 import friction,fatigue
from test_package030 import R,A
from test_physical030 import C
from test_spice029 import RC,spec
from test_rf030 import H,M,E
from test_fields030 import R as COAX,W
from test_reliability030 import F,A as FAT
from test_digital029 import H as HIER,T
from eda.spec import ValidationError
class ScaleSystem(unittest.TestCase):
 def run_case(self,cap,n,fn,grade):
    t=time.perf_counter();r=fn();g=grade(r);self.assertGreaterEqual(g,95.,cap);self.last=dict(capability=cap,size=n,grade=g,seconds=time.perf_counter()-t,rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,host=platform.machine());print('SCALE032',json.dumps(self.last),flush=True);return r
 def alias(self,*names):
    for n in names:print('SCALE032',json.dumps(dict(self.last,capability=n,shared_case=self.last['capability'])),flush=True)
 def test_package_and_signoff(self):
    for n in (20,60):
      s=dict(outline=[n,5],keepouts=[],dies=[dict(name='d'+str(j),size=[1,1],position=None) for j in range(n)],clearance_sites=0)
      self.run_case('Die placement',n,lambda:placement(s),lambda x:100. if x['die_area_sites2']==n and len(x['rectangles'])==n else 0.);self.alias('Interposer floorplan')
      r=dict(R,shape=[30,2*n+1,1],blocked=[],spacing_sites=1,nets=[dict(name='n'+str(j),pins=[[0,2*j,0],[29,2*j,0]]) for j in range(n)])
      self.run_case('Detailed routing',n*29,lambda:route(r),lambda x:100. if len(x['extracted_connectivity'])==n and all(y['cost']==29 and abs(y['total_conductor_resistance_ohm']/(r['rho_ohm_m']*29*r['pitch_m']/(r['trace_width_m']*r['trace_thickness_m']))-1)<1e-10 and abs(y['parallel_plate_capacitance_f']/(8.8541878128e-12*r['relative_permittivity']*r['trace_width_m']*29*r['pitch_m']/r['dielectric_height_m'])-1)<1e-10 for y in x['nets']) else 0.);self.alias('Redistribution layer routing','Package assembly connectivity','Parasitic extraction')
    for n in (16,64):
      s=dict(A,rows=n,cols=n);expected=s['rho_ohm_m']*s['height_m']/(n*n*math.pi*s['radius_m']**2)
      self.run_case('TSV array',n*n,lambda:array(s),lambda x:100*(1-abs(x['parallel_resistance_ohm']/expected-1)));self.alias('Microbump arrays','Hybrid bonding')
    for n in (100,500):
      names=['n'+str(x) for x in range(n)];edges=[dict(a=names[j],b=names[j+1],resistance_ohm=.001,area_m2=1e-8,j_limit_a_m2=1e8) for j in range(n-1)]
      s=dict(nodes=names,edges=edges,voltage_v={names[0]:1.},loads_a={names[-1]:.1},minimum_v=.9)
      ex=1-(n-1)*.0001;self.run_case('Power grid analysis',n,lambda:pdn(s),lambda x:100*(1-max(abs(x['node_voltages_v'][names[-1]]/ex-1),max(abs(y['current_density_a_m2']/1e7-1) for y in x['branches']))));self.alias('Power integrity','Electromigration')
      a=[dict(name=str(j),terminals=[f'U{j}.a',f'U{j}.b']) for j in range(n)]
      self.run_case('Layout versus schematic',n,lambda:lvs(dict(schematic=a,extracted=list(reversed(a)))),lambda x:100. if x['equivalent'] else 0.)
      ports={x:dict(direction=('output' if x.endswith('.a') else 'input'),domain='V') for net in a for x in net['terminals']}
      self.run_case('Electrical rule checking',2*n,lambda:erc(dict(ports=ports,nets=[x['terminals'] for x in a])),lambda x:100. if x['passes'] else 0.)
    for n in (4,5):
      ex=C['span_m']*(1-2**(-n))*C['delay_s_per_m']+n*C['buffer_delay_s'];self.run_case('Clock-tree synthesis',4**n,lambda:clock_project(dict(C,levels=n)),lambda x:100*(1-abs(x['max_latency_s']/ex-1)))
 def test_spice_rf_and_reliability(self):
    for n in (60,200):
      net='V1 n0 0 1\n'+'\n'.join(f'R{j} n{j} '+('out' if j==n-1 else f'n{j+1}')+' 1k' for j in range(n))+'\nRload out 0 1k\n.end'
      self.run_case('DC operating point',n,lambda:run(spec(net,'dc')),lambda x:100*(1-abs(x['probe_v']*(n+1)-1)))
    for n in (1000,10000):
      f=[float(j+1) for j in range(n)]
      self.run_case('AC small-signal',n,lambda:run(spec(RC,'ac',frequencies_hz=f)),lambda x:100*(1-max(abs(complex(y['real_v'],y['imag_v'])/(1/(1+2j*math.pi*y['frequency_hz']*.001))-1) for y in x['rows'])))
      self.run_case('Noise analysis',n,lambda:run(spec(RC,'noise',frequencies_hz=f,temperature_k=300.)),lambda x:100*(1-max(abs(y['voltage_psd_v2_hz']/(4*1.380649e-23*300*1000/(1+(2*math.pi*y['frequency_hz']*.001)**2))-1) for y in x['rows'])))
      self.run_case('Transient circuit',n,lambda:run(spec(RC,'transient',dt_s=.001/n,source_scale=[1.]*n)),lambda x:100*(1-abs(x['rows'][-1]['probe_v']/(1-math.exp(-1))-1)))
      f=[1e8+j*1e5 for j in range(n)];z=60/math.sqrt(COAX['relative_permittivity'])*math.log(COAX['outer_radius_m']/COAX['inner_radius_m'])
      self.run_case('RLGC extraction',n,lambda:rlgc(dict(COAX,frequencies_hz=f)),lambda x:100*(1-max(abs(y['impedance_real_ohm']/z-1) for y in x['rows'])))
    for n in (1000,4096):
      z=1/complex(.5,2*math.pi*H['frequency_hz']*.001);self.run_case('Harmonic balance',n,lambda:hb(dict(H,samples=n)),lambda x:100*(1-abs(complex(x['voltage_fourier_v'][1],-x['voltage_fourier_v'][2])/z-1)))
    for n in (100,200):
      loads=[2*j/(n//2) for j in range(1,n+1)];self.run_case('RF load pull',n,lambda:load_pull(dict(source=dict(H,capacitance_f=0.),loads_ohm=loads)),lambda x:100*(1-abs(x['best']['load_ohm']/2-1)))
    for n in (100000,1000000):
      self.run_case('Monte Carlo variation',n,lambda:monte(dict(M,samples=n)),lambda x:100*(1-abs(x['std_v']/x['analytic_std_v']-1)))
    for n in (1000,10000):
      bits=[0,1]*(n//2);self.run_case('Signal integrity',n*20,lambda:rc_eye(dict(E,bits=bits)),lambda x:100*(1-abs(x['center_samples_v'][1]/(1-math.exp(-5))-1)))
      self.run_case('Frictional contact',n,lambda:friction(dict(F,displacements_m=[.04*j/(n-1) for j in range(n)])),lambda x:100*(1-abs(x['dissipation_j']/.04-1)))
      self.run_case('Fatigue and creep',n,lambda:fatigue(dict(FAT,blocks=FAT['blocks']*n)),lambda x:100*(1-abs(x['miner_damage']/(.1*n)-1)))
