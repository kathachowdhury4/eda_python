import unittest,tempfile,math,hashlib,json,copy
from pathlib import Path
from eda.package_layout030 import placement,route,array,execute
from eda.spec import ValidationError
P=dict(outline=[8,7],keepouts=[[3,0,4,3]],dies=[dict(name='a',size=[2,2],position=[0,0]),dict(name='b',size=[2,2],position=None)],clearance_sites=1)
R=dict(shape=[8,7,2],blocked=[[3,y,0] for y in range(7)],nets=[dict(name='n1',pins=[[1,1,0],[5,1,0]]),dict(name='n2',pins=[[1,5,0],[5,5,0]])],via_cost=3,spacing_sites=1,pitch_m=1e-4,trace_width_m=2e-5,trace_thickness_m=1e-5,rho_ohm_m=1.7e-8,dielectric_height_m=3e-5,relative_permittivity=4.,via_radius_m=1e-5,layer_height_m=2e-5)
A=dict(rows=2,cols=3,pitch_m=1e-4,radius_m=2e-5,height_m=1e-4,offset_m=[0.,0.],max_misalignment_m=1e-5,rho_ohm_m=1.7e-8,conductivity_w_mk=400.)
class Package(unittest.TestCase):
 def test_placement_and_keepout(self):
    r=placement(P);self.assertEqual(r['rectangles']['a'],[0,0,2,2]);self.assertEqual(r['rectangles']['b'],[5,0,7,2]);self.assertAlmostEqual(r['utilization'],8/56)
    p=copy.deepcopy(P);p['dies'][1]['position']=[1,0]
    with self.assertRaises(ValidationError):placement(p)
 def test_route_independent_optimum_and_connectivity(self):
    for via in (1,3,8):
      r=route(dict(R,via_cost=via));self.assertEqual(len(r['extracted_connectivity']),2)
      for n in r['nets']:
        self.assertEqual(n['cost'],4+2*via);self.assertEqual(n['planar_segments'],4);self.assertEqual(n['vias'],2)
        ex=R['rho_ohm_m']*(4*R['pitch_m']/(R['trace_width_m']*R['trace_thickness_m'])+2*R['layer_height_m']/(math.pi*R['via_radius_m']**2))
        self.assertAlmostEqual(n['total_conductor_resistance_ohm']/ex,1.,places=12)
        self.assertAlmostEqual(n['parallel_plate_capacitance_f']/(8.8541878128e-12*4*R['trace_width_m']*4*R['pitch_m']/R['dielectric_height_m']),1.,places=12)
    with self.assertRaises(ValidationError):route(dict(R,shape=[8,7,1]))
    bad=copy.deepcopy(R);bad['nets'][1]['pins'][0]=bad['nets'][0]['pins'][0]
    with self.assertRaises(ValidationError):route(bad)
 def test_array_reference_and_variant(self):
    r=array(A);self.assertEqual(r['count'],6);self.assertAlmostEqual(r['bond_overlap_area_m2'],6*math.pi*A['radius_m']**2,places=17);self.assertAlmostEqual(r['parallel_resistance_ohm'],A['rho_ohm_m']*A['height_m']/(6*math.pi*A['radius_m']**2))
    v=array(dict(A,rows=4,offset_m=[5e-6,0.]));self.assertGreater(v['count'],r['count']);self.assertLess(v['bond_overlap_area_m2']/v['count'],r['bond_overlap_area_m2']/r['count'])
    with self.assertRaises(ValidationError):array(dict(A,offset_m=[2e-5,0.]))
 def test_export(self):
    with tempfile.TemporaryDirectory() as t:
      d=Path(t)/'out';r=execute(dict(placement=P,routing=R,array=A),d);self.assertEqual(len(r['routing']['nets']),2)
      for f,h in json.loads((d/'manifest.json').read_text()).items():self.assertEqual(hashlib.sha256((d/f).read_bytes()).hexdigest(),h)
      self.assertTrue((d/'layout.svg').is_file())
