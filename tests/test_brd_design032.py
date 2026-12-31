import unittest,tempfile,copy
from pathlib import Path
from eda.brd_design032 import library_layout,fabric,encode_fabric,decode_fabric,lut_sim,pcb,boundary_scan,memory_bist,scan_compact,multi_clock
from eda.workflow031 import verify
from eda.spec import ValidationError
from test_package030 import R
L=dict(revision='generic-v1',cells=[dict(name='NAND',width_m=1.,height_m=1.,pins={'A':[0.,.5],'Y':[1.,.5]},delay_s=1e-9,leakage_w=1e-6,switched_cap_f=1e-12)],instances=[dict(path='top/a',cell='NAND',origin_m=[0.,0.],scale=1.),dict(path='top/b',cell='NAND',origin_m=[2.,0.],scale=2.)],outline_m=[5.,3.],minimum_spacing_m=.5)
class Design(unittest.TestCase):
 def test_pcell_and_library(self):
    r=library_layout(L);self.assertEqual(r['total_area_m2'],5.);self.assertEqual(r['instances'][1]['pins_m']['Y'],[4.,1.]);self.assertEqual(r['total_leakage_w'],2e-6)
    s=copy.deepcopy(L);s['instances'][1]['origin_m']=[1.,0.]
    with self.assertRaises(ValidationError):library_layout(s)
 def test_fabric_config_and_replay(self):
    s=dict(shape=R['shape'][:2],reserved=[[0,0]],luts=[dict(name='a',inputs=2,truth=[0,0,0,1],position=None)],routing=R);r=fabric(s);self.assertEqual(r['luts'][0]['position'],[1,0]);b=encode_fabric(r);x=decode_fabric(b);self.assertEqual(lut_sim(x,[{'a':[0,0]},{'a':[1,1]}]),[{'a':0},{'a':1}])
    with self.assertRaises(ValidationError):decode_fabric(b[:-1]+bytes([b[-1]^1]))
 def test_pcb_artifacts(self):
    r=copy.deepcopy(R);r['blocked']=[];r['spacing_sites']=0
    tm={','.join(map(str,p)):n['name']+str(j) for n in r['nets'] for j,p in enumerate(n['pins'])}
    schematic=[dict(name=n['name'],terminals=[n['name']+str(j) for j,p in enumerate(n['pins'])]) for n in r['nets']]
    s=dict(routing=r,stackup=[dict(name='L'+str(i),thickness_m=1e-4,er=4.) for i in range(r['shape'][2])],pairs=[dict(positive='n1',negative='n2',max_skew_m=0.)],bom=[dict(reference='U1',part='abstract',footprint='F1')],schematic=schematic,terminal_map=tm)
    with tempfile.TemporaryDirectory() as t:
      d=Path(t)/'pcb';o=pcb(s,d);self.assertTrue(o['lvs']['equivalent']);self.assertTrue(verify(d)['verified']);self.assertIn('D01*',(d/'copper_0.gbr').read_text())
 def test_dft_and_timing(self):
    r=boundary_scan(dict(width=3,initial=[1,0,1],vectors=[0,0,1]));self.assertEqual(r['serial_out'],[1,0,1]);self.assertEqual(r['register'],[1,0,0]);self.assertEqual(memory_bist(dict(words=10,faults={'3':0,'9':1}))['detected'],[3,9])
    s=dict(width=3,polynomial=3,bits=[1,0,1,1],test_mode=True);self.assertEqual(scan_compact(s)['signature'],0)
    c=dict(clocks={'a':10.,'b':15.},paths=[dict(name='x',launch='a',capture='b',delay_s=20.,setup_s=1.),dict(name='y',launch='a',capture='a',delay_s=8.,setup_s=1.)],exceptions={'x':2})
    r=multi_clock(c);self.assertEqual([x['slack_s'] for x in r['paths']],[9.,1.])
    with self.assertRaises(ValidationError):multi_clock(dict(c,exceptions={}))
