"""Independent manufactured and analytical U086 qualification fixtures."""
import math,unittest
import numpy as np
from eda.upgrade086 import fem,tcad,fdtd
from eda.upgrade083.project import dispatch
from eda.upgrade086.project import OPS

def run(name,**kw):return dispatch({'kind':'depth86','parameters':{'operation':name,'parameters':kw}})['result']
def box(n=3):
    x,t=fem.box([n,n,n],[1,1,1]);m=fem.Tetra(x,t);return x,t,m

class Qualification086(unittest.TestCase):
    def test_3d_affine(self):
        for n in (2,3,4,6):
            x,t,m=box(n)
            # Exact affine potential on arbitrary anisotropic grid; no source.
            u=x@np.array([2.,-3.,4.])+1.;r=run('fem.scalar',nodes=x.tolist(),tets=t.tolist(),conductivity=[[2,0,0],[0,3,0],[0,0,4]],source=0,fixed=m.bn.tolist(),values=u[m.bn].tolist())
            self.assertLess(np.max(abs(np.asarray(r['values'])-u)),1e-10)
            self.assertLess(np.max(abs(np.asarray(r['gradient'])-np.array([2,-3,4]))),1e-9)
            self.assertAlmostEqual(r['volume'],1.)
            self.assertLess(abs(sum(r['reaction'])),1e-9)
    def test_3d_joule_thermoelastic(self):
        r=run('fem.electrothermal',counts=[4,4,4],size=[1,1,1],voltage=2,sigma=3,alpha_sigma=.001,thermal_k=10,ambient=300,young=1e8,poisson=.25,expansion=1e-5)
        self.assertGreater(max(r['temperature']),300)
        self.assertLess(abs(r['joule_W']-r['electric_W'])/r['joule_W'],1e-8)
        self.assertLess(abs(r['joule_W']-r['thermal_out_W'])/r['joule_W'],1e-8)
        self.assertLess(max(r['residuals']),1e-7)
        self.assertGreater(np.linalg.norm(r['displacement']),0)
    def test_3d_manufactured_convergence(self):
        # -laplacian u=6, u=3-x²-y²-z². Nodal max error should tend to zero.
        errs=[]
        for n in (2,4,8):
            x,t,m=box(n);u=3-np.sum(x*x,axis=1);r=run('fem.scalar',nodes=x.tolist(),tets=t.tolist(),conductivity=1,source=6,fixed=m.bn.tolist(),values=u[m.bn].tolist())
            errs.append(np.max(abs(np.asarray(r['values'])-u)))
        self.assertLess(errs[-1],max(errs[0],1e-10));self.assertLess(errs[-1],.05)
    def test_thermal_free_expansion_patch(self):
        x,t,m=box(2);T=np.full(len(x),350.);u0=(T[0]-300)*1e-5*x
        # All boundary displacements exact free expansion, interior should follow.
        fixed=(3*m.bn[:,None]+np.arange(3)).ravel();u,s,r=m.elastic(T,1e8,.25,1e-5,300,fixed,u0.ravel()[fixed])
        self.assertLess(np.max(abs(u-u0)),1e-11);self.assertLess(np.max(abs(s)),1e-6)
    def test_3d_adaptive_transfer(self):
        x,t,m=box(2);u=x[:,0]+2*x[:,1]+3*x[:,2]
        r=run('fem.adaptive_scalar',nodes=x.tolist(),tets=t.tolist(),conductivity=1,source=0,fixed=m.bn.tolist(),values=u[m.bn].tolist())
        self.assertGreater(len(r['tets']),len(t));self.assertAlmostEqual(r['old_volume'],r['new_volume'])
        self.assertLess(np.max(abs(np.asarray(r['transferred'])-np.asarray(r['nodes'])@np.array([1,2,3]))),1e-9)
    def test_transient_constant_and_restart(self):
        x,t,m=box(2);p=dict(nodes=x.tolist(),tets=t.tolist(),conductivity=1,capacity=1,source=1,fixed=m.bn.tolist(),values=[0]*len(m.bn),initial=[0]*len(x),dt=.02,tolerance=1e-6)
        a=run('fem.transient',duration=.1,**p);b=run('fem.transient',duration=.2,resume=a,**p);c=run('fem.transient',duration=.2,**p)
        self.assertGreater(max(a['values']),0);self.assertLess(np.max(abs(np.asarray(b['values'])-c['values'])),3e-5)
        self.assertAlmostEqual(b['time'],.2);self.assertTrue(a['accepted'])
        with self.assertRaises(Exception):run('fem.transient',duration=.2,resume=a,**dict(p,conductivity=2))
    def test_tcad_equilibrium_and_conservation(self):
        for v in (0.,.1,.3):
            r=run('tcad.solve',shape=[9,4,4],doping=1.,voltage=[0,v],contact_density=[1,math.exp(v)],poisson_coupling=0)
            expect=np.exp(np.linspace(0,v,9))[:,None,None]
            self.assertLess(np.max(abs(np.asarray(r['electron_density'])-expect)),1e-8)
            self.assertLess(max(abs(x) for x in r['contact_currents']),1e-7)
            self.assertLess(r['continuity_residual'],1e-9)
        r=run('tcad.solve',shape=[9,5,4],doping=1.2,voltage=[0,.2],contact_density=[1.,1.],poisson_coupling=.05)
        self.assertLess(abs(sum(r['contact_currents'])),1e-7);self.assertLess(r['poisson_residual'],1e-6)
    def test_bipolar_srh_auger(self):
        r=run('tcad.bipolar',shape=[7,4,4],doping=0.,voltage=[0,.2],electron_contact=[1,math.exp(.2)],hole_contact=[1,math.exp(-.2)],poisson_coupling=0.,auger_n=.1,auger_p=.2)
        self.assertLess(np.max(abs(np.asarray(r['electrons'])-np.exp(np.linspace(0,.2,7))[:,None,None])),1e-7)
        self.assertLess(np.max(abs(np.asarray(r['holes'])-np.exp(-np.linspace(0,.2,7))[:,None,None])),1e-7)
        self.assertLess(np.max(abs(np.asarray(r['recombination']))),1e-7)
        r=run('tcad.bipolar',shape=[7,4,4],doping=0.,voltage=[0,0],electron_contact=[1,1],hole_contact=[1,1],poisson_coupling=.05,generation=.1,auger_n=.1,auger_p=.2)
        self.assertGreater(np.max(r['electrons']),1);self.assertGreater(np.max(r['recombination']),0);self.assertLess(max(r['residuals']),1e-6)
        self.assertLess(abs(sum(r['net_contact_current'])),1e-7)
    def test_yee_frequency_and_energy(self):
        for n in (12,20):
            h=1/n;dt=.3*h;r=run('fdtd.run',shape=[n,4,4],spacing=[h,h,h],dt=dt,steps=20,frames=20)
            # Analytic discrete dispersion, H initially zero: E step recurrence,
            # E_n/E_0 = cos((n+1/2)theta)/cos(theta/2).
            theta=2*math.asin(dt/h*math.sin(math.pi/n));initial=math.sin(2*math.pi*(n//4)/n)
            err=max(abs(e-initial*math.cos((i+.5)*theta)/math.cos(theta/2)) for i,e,_ in r['trace'])
            self.assertLess(err,1e-10)
            self.assertLess(max(abs(en/r['initial_energy']-1) for _,_,en in r['trace']),1e-10)
        with self.assertRaises(Exception):run('fdtd.run',shape=[12,4,4],spacing=[.1]*3,dt=.1,steps=2)
    def test_optics_modes(self):
        n=12;h=.2;w=.5;ref=1.5
        r=run('engineering.td_modes',index=[[ref]*n for _ in range(n)],spacing=h,wavelength=w,modes=1)
        beta2=(2*math.pi/w*ref)**2-8/h**2*math.sin(math.pi/(2*(n+1)))**2
        self.assertAlmostEqual(r['effective_index'][0],math.sqrt(beta2)*w/(2*math.pi),places=9)
    def test_variation(self):
        r=run('engineering.timing_covariance',delays=[2,3],covariance=[[1,.5],[.5,1]],deadline=5)
        self.assertAlmostEqual(r['sigma'],math.sqrt(3));self.assertAlmostEqual(r['yield_probability'],.5)
        self.assertAlmostEqual(run('engineering.aocv',depth=2,distance=5,depth_grid=[1,3],distance_grid=[0,10],derate=[[1,1.2],[1.2,1.4]]),1.2)
        self.assertEqual(run('digital.cppr',launch=['a','b'],capture=['a','c'],early={'a':1,'b':2,'c':3},late={'a':2,'b':3,'c':4},setup=-.5)['corrected_setup'],.5)
    def test_physical_checks(self):
        self.assertFalse(run('engineering.color_graph',vertices=3,edges=[[0,1],[1,2],[2,0]])['colorable'])
        self.assertTrue(run('engineering.color_graph',vertices=4,edges=[[0,1],[1,2],[2,3],[3,0]])['colorable'])
        self.assertEqual(run('engineering.antenna_ratio',gates=[1,1],metal=[2,3],limit=3)['violations'],[1])
        self.assertEqual(run('engineering.sliding_density',mask=[[1,0],[0,1]],window=2,minimum=.4,maximum=.6)['densities'],[[.5]])
        g=np.zeros((2,4,4),int);g[0,1,:]=1
        r=run('geometry.route',grid=g.tolist(),start=[0,0,0],end=[0,3,3],via_cost=2);self.assertEqual(r['vias'],2);self.assertEqual(r['cost'],10)
    def test_geometry(self):
        r=run('geometry.heal',vertices=[[0,0,0],[1,0,0],[0,1,0],[1e-7,0,0]],triangles=[[0,1,2],[3,1,2]],tolerance=1e-6)
        self.assertEqual((r['merged'],r['removed']),(1,1))
        r=run('geometry.prism',vertices=[[0,0,0],[1,0,0],[0,1,0]],triangles=[[0,1,2]],normal=[0,0,1],thickness=2,layers=4);self.assertAlmostEqual(r['volume'],1);self.assertEqual(len(r['prisms']),4)
        x,t,m=box(2);r=run('geometry.partition',nodes=x.tolist(),tets=t.tolist(),parts=3);self.assertEqual(sum(r['element_counts']),len(t));self.assertTrue(r['halo'])
    def test_formal_and_atpg(self):
        base=[['y','AND',['a','b']]];other=[['n','NAND',['a','b']],['y','NOT',['n']]]
        self.assertTrue(run('digital.equivalence',inputs=['a','b'],first=base,second=other,outputs=['y'])['equivalent'])
        self.assertFalse(run('digital.equivalence',inputs=['a','b'],first=base,second=[['y','OR',['a','b']]],outputs=['y'])['equivalent'])
        r=run('digital.atpg',inputs=['a','b'],netlist=base,outputs=['y']);self.assertEqual(r['coverage'],1)
        f=dict(next_a=[[0,1],[1,0]],out_a=[[0,0],[1,1]],next_b=[[0,1],[1,0]],out_b=[[0,0],[1,1]],initial_a=0,initial_b=0)
        self.assertTrue(run('digital.transition_check',**f)['equivalent'])
        f['out_b']=[[0,0],[0,0]];self.assertEqual(run('digital.transition_check',**f)['witness'],[1,0])
        self.assertEqual(run('digital.four_state',op='AND',inputs=['X','0']),'0')
        self.assertEqual(run('digital.four_state',op='XOR',inputs=['Z','0']),'X')
        self.assertEqual(run('digital.pulse_checks',edges=[[0,1],[.1,0],[.5,1]],min_high=.2,min_low=.2)['violations'],[0])
    def test_vehicle_network(self):
        r=run('engineering.network_schedule',frames=[[0,10],[0,10],[0,10]],rate_bps=80,capacity_bytes=20)
        self.assertEqual([x['dropped'] for x in r],[False,False,True]);self.assertAlmostEqual(r[1]['latency'],2)
        self.assertEqual(run('engineering.tsc_gate',arrival=2,length_bits=2,rate=2,cycle=10,windows=[[3,5]])['finish'],4)
        self.assertEqual(run('engineering.com_pack',signals=[[0,4,10],[4,4,3]],size_bytes=1),[58])
        self.assertTrue(run('engineering.march_c',memory=8,stuck_zero=2)['detected']);self.assertFalse(run('engineering.march_c',memory=8)['detected'])
        self.assertEqual(run('engineering.timing_deadlines',period=[4,8],execution=[1,2],deadline=[4,8])['response'],[1,3])
    def test_reliability(self):
        self.assertAlmostEqual(run('engineering.fmeda',rates=[2,3],detected_fraction=[.5,1])['diagnostic_coverage'],.8)
        self.assertEqual(run('engineering.uncertainty',jacobian=[[1,2]],covariance=[[1,0],[0,1]])['output_covariance'],[[5.]])
        self.assertGreater(run('engineering.moisture_slab',diffusivity=1,length=1,time=1),.999)
    def test_million_dof(self):
        r=run('scale.large_poisson',shape=[100,100,100],contrast=.5)
        self.assertEqual(r['dofs'],1000000);self.assertGreaterEqual(r['grade'],95);self.assertLess(r['relative_residual'],2e-9)
        from pathlib import Path
        import json
        dest=Path('reports/upgrade086');dest.mkdir(parents=True,exist_ok=True);(dest/'million_dof.json').write_text(json.dumps(r,indent=2))
    def test_vtk_field_export(self):
        import xml.etree.ElementTree as ET
        x,t,m=box(2);data=run('export.vtk',nodes=x.tolist(),tets=t.tolist(),point_fields={'temperature':[300]*len(x),'displacement':np.zeros_like(x).tolist()},cell_fields={'energy':[1]*len(t)})
        root=ET.fromstring(data);piece=root.find('.//Piece');self.assertEqual(int(piece.attrib['NumberOfPoints']),len(x));self.assertEqual(len(root.findall('.//PointData/DataArray')),2)
    def test_adaptive_maxwell(self):
        r=run('rf.adaptive_cavity',initial=5,rounds=2,fraction=.3,high_order=True);hist=r['history']
        self.assertGreater(hist[-1]['cells'],hist[0]['cells']);self.assertLess(hist[-1]['error'],hist[0]['error'])
        self.assertLess(max(x['power_balance'] for x in hist),1e-8);self.assertGreaterEqual(hist[-1]['grade'],95)
        from pathlib import Path
        import json
        dest=Path('reports/upgrade086');dest.mkdir(parents=True,exist_ok=True);(dest/'adaptive_maxwell.json').write_text(json.dumps(r,indent=2))
    def test_invalid(self):
        for op in OPS:
            with self.subTest(op=op):
                if op=="rf.adaptive_cavity":
                    with self.assertRaises(Exception):run(op,initial=0)
                else:
                    with self.assertRaises(Exception):run(op)
        with self.assertRaises(Exception):run('engineering.com_pack',signals=[[0,4,3],[2,3,1]],size_bytes=1)
