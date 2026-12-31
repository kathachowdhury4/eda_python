"""Checkpoint 002 analytic, independent-formulation, conservation and negative evidence."""
import unittest, math, hashlib, json, zipfile, pathlib, tempfile
import numpy as np
from scipy.optimize import brentq
from eda.models import MODELS,ALTERNATE_MODELS
from eda.spec import ValidationError
from eda.catalog import DATA,hash_value,canonical
from eda.service import Service
from eda.digital import NET,truth
from eda import __version__

def run(fid,**overrides):return ALTERNATE_MODELS.get(fid,MODELS[fid]).run(overrides)
class ExtensionTests(unittest.TestCase):
    def test_archive_complete_integrity(self):
        root=DATA.parent
        with zipfile.ZipFile(next((root/'source_baseline').glob('*.zip'))) as z:
            manifest=json.loads(z.read('manifest.json'))
            for name,h in manifest['files'].items(): self.assertEqual(hashlib.sha256(z.read(name)).hexdigest(),h,name)
            for name in z.namelist():
                if (DATA/name).exists():self.assertEqual(hashlib.sha256((DATA/name).read_bytes()).hexdigest(),hashlib.sha256(z.read(name)).hexdigest(),name)
        f=json.loads((DATA/'family_detailed_design.json').read_text());r=json.loads((DATA/'brd_requirement_design_trace.json').read_text());self.assertEqual(len({x['family_id'] for x in f}),400);self.assertEqual(len({x['brd_id'] for x in r}),340);self.assertTrue(set(MODELS)<={x['family_id'] for x in f})
    def test_continuity_equilibrium(self):self.assertEqual(run('D01-F02',initial=2e20)['metrics']['excess_m3'],2e20)
    def test_sg_equilibrium_boltzmann(self):
        v=np.linspace(0,.05,21);vt=1.380649e-23*300/1.602176634e-19;n=1e20*np.exp(v/vt)
        r=run('D01-F03',potential=v.tolist(),left=float(n[0]),right=float(n[-1]));np.testing.assert_allclose(r['series']['density_m3'],n,rtol=1e-10);self.assertLess(abs(r['metrics']['flux_m2_s']),1e-9*(.1*vt*max(n)/1e-6))
    def test_sg_constant_field_analytic(self):
        v=np.linspace(0,.04,31);vt=1.380649e-23*300/1.602176634e-19;nl,nr=2e20,1e20;ex=np.exp(v/vt);alpha=(nr-nl*ex[-1])/(1-ex[-1]);expected=alpha+(nl-alpha)*ex
        r=run('D01-F03',potential=v.tolist(),left=nl,right=nr);np.testing.assert_allclose(r['series']['density_m3'],expected,rtol=1e-10)
    def test_sg_rejects_extreme_cell_voltage(self):
        with self.assertRaises(ValidationError):run('D01-F03',potential=[0.,0.,100.])
    def test_fermi_dilute_limit(self):self.assertAlmostEqual(run('D01-F18',eta=-20.)['metrics']['f_half']/math.exp(-20),1.,places=6)
    def test_impact_zero_field(self):self.assertEqual(run('D01-F15',field=0.)['metrics']['generation_m3_s'],0.)
    def test_nonlinear_diffusion_conservation(self):
        r=run('D02-F02',initial=[0.,0.,1.,0.,0.],length=5.,beta=2.,dt=.05,steps=20);self.assertAlmostEqual(r['metrics']['total_inventory'],1.);self.assertGreaterEqual(r['metrics']['min_concentration'],0.);self.assertLess(r['metrics']['center'],.5)
    def test_diffusion_reject_unstable(self):
        with self.assertRaises(ValidationError):run('D02-F02',dt=1.)
    def test_activation_bound(self):
        with self.assertRaises(ValidationError):run('D02-F11',active_initial=1e25)
    def test_cvd_flux_consistency(self):
        r=run('D02-F17')['metrics'];self.assertAlmostEqual(r['flux_mol_m2_s'],.02*(1-r['surface_concentration']))
    def test_newton_independent_brent(self):
        for supply in [-.4,.2,.7,1.2]:
            ref=brentq(lambda x:(x-supply)/1000+1e-12*math.expm1(x/.026),min(supply,0),max(supply,0),xtol=1e-14)
            for fid in ('D04-F03','D04-F04','D04-F05'):
                r=run(fid,supply=supply)['metrics'];self.assertAlmostEqual(r['node_v'],ref,places=10);self.assertLess(abs(r['residual_a']),1e-12)
    def test_diode_invalid_resistor(self):
        with self.assertRaises(ValidationError):run('D04-F03',resistance=0.)
    def test_bdf2_convergence(self):
        exact=1-math.exp(-1);a=abs(run('D04-F08',dt=.0001,steps=10)['metrics']['final_v']-exact);b=abs(run('D04-F08',dt=.00005,steps=20)['metrics']['final_v']-exact);self.assertLess(b,a/3)
    def test_noise_kt_over_c(self):
        actual=run('D04-F17',f_high=1e10)['metrics']['noise_variance_v2'];self.assertAlmostEqual(actual/(1.380649e-23*300/1e-6),1.,places=6)
    def test_state_space_integrator(self):self.assertAlmostEqual(run('D04-F24',a=[[0.]],b=[[2.]],dt=.1,steps=10)['metrics']['final_output'],2.)
    def test_anisotropic_linear_solution(self):
        r=run('D15-F03',k=[2.,7.,11.]);z=np.array(r['geometry']['vertices_m'])[:,2];np.testing.assert_allclose(r['field']['nodal_values'],300+40*z/.002,atol=1e-8);self.assertAlmostEqual(r['metrics']['heat_w'],22.,places=7)
    def test_transient_heating_and_balance(self):
        r=run('D15-F02',heat=1e8,steps=20);self.assertGreater(r['metrics']['final_mean_k'],300.);self.assertLess(r['metrics']['max_balance_error_w'],1e-7)
    def test_transient_approaches_steady_state(self):
        layers=[dict(name='solid',thickness=.002,conductivity=10.)];r=run('D15-F02',layers=layers,hot=340.,steps=50,dt=.1,nx=2,ny=2,nz_per_layer=4);self.assertAlmostEqual(r['metrics']['final_mean_k'],320.,places=5)
    def test_transient_invalid_capacity(self):
        with self.assertRaises(ValidationError):run('D15-F02',capacity=0.)
    def test_electrostatics_energy(self):
        r=run('D14-F13',voltage=-4.,er=2.);m=r['metrics'];self.assertAlmostEqual(m['capacitance_f']/(8.8541878128e-12*2*.1),1.,places=8);self.assertAlmostEqual(m['stored_energy_j']/(.5*m['capacitance_f']*16),1.,places=8)
    def test_fdtd_dispersion_and_stability(self):
        # At equal physical half-period, grid refinement reduces phase error in omega.
        c=1/math.sqrt(8.8541878128e-12*1.25663706212e-6);coarse=run('D14-F02',cells=20,steps=40)['metrics'];fine=run('D14-F02',cells=40,steps=80)['metrics'];exact=math.pi*c
        self.assertLess(abs(fine['discrete_omega_rad_s']-exact),abs(coarse['discrete_omega_rad_s']-exact)/3);self.assertAlmostEqual(fine['electric_midpoint'],-1.,places=4)
        with self.assertRaises(ValidationError):run('D14-F02',courant=1.1)
    def test_remap_nonuniform_constant_and_conservation(self):
        r=run('D15-F20',source_edges=[0.,.2,1.,2.],target_edges=[0.,.1,.4,1.6,2.],values=[7.,7.,7.]);np.testing.assert_allclose(r['series']['values'],7.);self.assertAlmostEqual(r['metrics']['target_integral'],14.)
    def test_remap_reject_different_domain(self):
        with self.assertRaises(ValidationError):run('D15-F20',target_edges=[0.,1.])
    def test_event_sim_matches_truth_table(self):
        for row in truth(NET):
            r=run('D16-F01',net=NET,delays={'n1':2,'y':3},events=[dict(time=0,signal=s,value=str(row[s])) for s in NET['inputs']]);self.assertEqual(r['metrics']['final_output'],str(row['y']))
    def test_event_sim_preserves_short_pulse(self):
        r=run('D16-F01',events=[dict(time=0,signal='a',value='0'),dict(time=0,signal='b',value='1'),dict(time=4,signal='a',value='1'),dict(time=5,signal='a',value='0')]);self.assertEqual(r['waveforms']['y'],[[2,'0'],[6,'1'],[7,'0']])
    def test_event_reject_same_tick_writes(self):
        with self.assertRaises(ValidationError):run('D16-F01',events=[dict(time=0,signal='a',value='0'),dict(time=0,signal='a',value='1')])
    def test_four_state_truth(self):
        self.assertEqual(run('D05-F10',op='OR',args=['1','Z'])['metrics']['value'],'1');self.assertEqual(run('D05-F10',op='XOR',args=['1','Z'])['metrics']['value'],'X')
    def test_mealy_missing_transition(self):
        with self.assertRaises(ValidationError):run('D05-F13',transitions={'idle':{'0':'idle'}})
    def test_assertion_violation_vs_pending(self):
        r=run('D16-F05',request=[1,0,0,1],ack=[0,0,0,0],bound=2);self.assertEqual(r['failed_samples'],[0]);self.assertEqual(r['pending_samples'],[3]);self.assertFalse(r['metrics']['passed'])
    def test_invariant_counterexample(self):
        r=run('D16-F08',invariant=['idle']);self.assertFalse(r['metrics']['inductive']);self.assertEqual(r['counterexamples'],[['idle','1','busy']])
    def test_legalizer_overflow_and_negative_initial(self):
        r=run('D09-F17',cells=[dict(id='a',x=-5,width=2),dict(id='b',x=100,width=3)],row_width=5);self.assertEqual([x['x'] for x in r['placement']],[0,2]);
        with self.assertRaises(ValidationError):run('D09-F17',row_width=5)
    def test_gp_independent_dense_solve(self):
        x=np.array([[0.],[1.],[2.]]);y=np.array([1.,3.,2.]);p=np.array([[.5],[1.5]]);k=lambda a,b:np.exp(-.5*(a-b.T)**2);K=k(x,x)+.1*np.eye(3);ks=k(x,p);r=run('D19-F05',x=x.tolist(),y=y.tolist(),predict=p.tolist(),noise=.1);np.testing.assert_allclose(r['predictions'],ks.T@np.linalg.solve(K,y));np.testing.assert_allclose(np.array(r['posterior_std'])**2,1-np.sum(ks*np.linalg.solve(K,ks),axis=0))
    def test_ei_zero_uncertainty(self):
        r=run('D19-F19',mean=[-2.,1.],std=[0.,0.]);self.assertEqual(r['acquisition'],[2.,0.]);self.assertEqual(r['metrics']['best_index'],0)
    def test_bayes_reject_seen_only(self):
        with self.assertRaises(ValidationError):run('D19-F18',candidates=[[0.]])
    def test_csg_volume_inclusion_exclusion(self):
        u=run('D18-F04',operation='union')['metrics']['volume_m3'];i=run('D18-F04',operation='intersection')['metrics']['volume_m3'];d=run('D18-F04',operation='difference')['metrics']['volume_m3'];self.assertAlmostEqual(u+i,16e-9,places=14);self.assertAlmostEqual(d+i,8e-9,places=14)
    def test_csg_invalid_box(self):
        with self.assertRaises(ValidationError):run('D18-F04',hi_a=[0.,0.,0.])
    def test_generated_vectors_independent_boolean_formula(self):
        for v in run('D20-F04')['vectors']:
            a,b,c=[v['stimulus'][x] for x in ('a','b','c')];self.assertEqual(v['expected']['y'],int((a and b) or c))
    def test_diagnostic_no_match(self):self.assertIsNone(run('D20-F05',query='nothingmatching')['metrics']['top_id'])
    def test_template_negative_trace(self):
        r=run('D20-F03',request=[1,0,0],ack=[0,0,0],bound=1);self.assertFalse(r['metrics']['passed']);self.assertIn('##[0:1]',r['systemverilog_template'])

class NewServiceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.tmp=tempfile.TemporaryDirectory();cls.s=Service(pathlib.Path(cls.tmp.name)/'eda.db')
    @classmethod
    def tearDownClass(cls):cls.tmp.cleanup()
    def test_approved_nonlinear_plan(self):
        p=self.s.make_plan('nonlinear diode dc');self.assertEqual(p['plan']['revision'],__version__);self.assertEqual(p['status'],'pending_approval');r=self.s.approve_execute(p['id'],p['plan_hash'],True);self.assertEqual(r['status'],'completed');job=self.s.get_run(r['run_id']);self.assertEqual(job['solver_revision'],__version__);self.assertEqual(job['output_hash'],hash_value(job['result']));self.assertAlmostEqual(job['result']['metrics']['probe_v'],.025*math.log(2),places=8)
    def test_stale_approval_rejected(self):
        p=self.s.make_plan('dc circuit');old=p['plan'];old['revision']='0.1.0';h=hash_value(old)
        with self.s.catalog.conn() as db:db.execute('UPDATE plans SET plan=?,plan_hash=? WHERE id=?',(canonical(old),h,p['id']))
        with self.assertRaises(ValidationError):self.s.approve_execute(p['id'],h,True)
    def test_3d_electrostatic_worker(self):
        r=self.s.run(self.s.catalog.fixture_id('D14-F13'));self.assertEqual(r['status'],'succeeded',r['error']);self.assertEqual(r['output_hash'],hash_value(r['result']));self.assertTrue(r['result']['geometry']['tetrahedra']);self.assertEqual(r['qualification'],'not_qualified')
    def test_linked_electrical_flow(self):
        from eda.workflows import run_linked_electrical
        r=run_linked_electrical(self.s,width=.02,er=2.);self.assertEqual(r['status'],'succeeded');self.assertTrue(all(r['independent_formula_checks'].values()));a,b,c=r['stages'];self.assertEqual(b['params']['c'],a['result']['metrics']['capacitance_f']);self.assertEqual(c['context']['upstream'][0]['output_hash'],a['output_hash']);self.assertEqual(b['kind'],'exploratory_parameters')
    def test_waveform_render(self):
        from eda.visuals import render
        self.assertEqual(render(run('D16-F01'))[:8],b'\x89PNG\r\n\x1a\n')

class AlternativeReferenceTests(unittest.TestCase):pass
def make_alt(fid):
    def test(self):
        r=ALTERNATE_MODELS[fid].check();self.assertTrue(r["passed"],r["errors"])
    return test
for fid in sorted(ALTERNATE_MODELS):setattr(AlternativeReferenceTests,"test_alt_"+fid.replace("-","_"),make_alt(fid))
