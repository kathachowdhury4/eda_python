import unittest,tempfile,math,hashlib,json
from pathlib import Path
from eda.brep_assembly029 import inspect
from eda.spec import ValidationError
A=dict(name='die',material='silicon',kind='box',size_m=[.002,.003,.001],translation_m=[.004,.001,0.],rotation_z_deg=90.)
B=dict(name='via',material='copper',kind='cylinder',size_m=[.0005,.002],translation_m=[.007,0.,0.],rotation_z_deg=0.)
def spec(parts,heal=False):return dict(parts=parts,heal_duplicates=heal,overlap_tolerance_m3=0.)
class BRep(unittest.TestCase):
 def test_assembly_pose_and_step(self):
    with tempfile.TemporaryDirectory() as t:
      for i,a in enumerate([A,dict(A,rotation_z_deg=0.,translation_m=[.001,.002,0.])]):
       d=Path(t)/str(i);r=inspect(spec([a,B]),d)
       self.assertEqual(r['part_count'],2);self.assertAlmostEqual(r['volume_m3'],.002*.003*.001+math.pi*.0005**2*.002,places=17)
       point=[.0025,.002,.0005] if i==0 else [.002,.0035,.0005]
       for x,y in zip(r['parts'][0]['center_m'],point):self.assertAlmostEqual(x,y,places=12)
       for f,h in json.loads((d/'manifest.json').read_text()).items():self.assertEqual(hashlib.sha256((d/f).read_bytes()).hexdigest(),h)
 def test_duplicate_heal_conflict_and_overlap(self):
    with tempfile.TemporaryDirectory() as t:
      p=Path(t);dup=dict(A,name='dup')
      r=inspect(spec([A,dup,B],True),p/'healed');self.assertEqual(r['removed_duplicates'],[dict(part='dup',retained='die')]);self.assertEqual(r['step_roundtrip_solid_count'],2)
      for i,s in enumerate([spec([A,dup]),spec([A,dict(dup,material='copper')],True),spec([A,dict(dup,translation_m=[.004,.0015,0.])],True),spec([A,dict(B,size_m=[-1.,2.])])]):
       with self.assertRaises(ValidationError):inspect(s,p/f'bad{i}')
       self.assertFalse((p/f'bad{i}').exists())
