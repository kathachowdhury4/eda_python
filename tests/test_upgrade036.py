import json,tempfile,unittest
from pathlib import Path
from eda.upgrade036 import registry,scaled,discrete,geometry,unified
from eda.upgrade035.registry import UPGRADES
from eda.workflow031 import run,verify
class Upgrade036(unittest.TestCase):
    def test_candidates_covered(self):
        r=unified.catalog();self.assertEqual(len(r),400);self.assertEqual(len({x['family_id'] for x in r}),400)
        fs=set(registry.CANDIDATES)|set(scaled.S)|set(discrete.D)|set(geometry.G)
        self.assertFalse(fs&set(UPGRADES));self.assertEqual(len(fs),62)
        self.assertTrue(all(r0['upgrade_id']==r0['family_id']+'-U036' for r0 in r if r0['family_id'] in fs))
    def test_reference_and_boundary_cases(self):
        for fid in ('D02-F12','D02-F25','D17-F11','D17-F12','D18-F14','D18-F24'):
            with self.subTest(fid=fid):
                r=registry.compare(fid,registry.CANDIDATES[fid][3]);self.assertTrue(r['comparison'][1]['eligible'],r);self.assertTrue(r['material_improvement'],r)
        for fid in scaled.S:
            with self.subTest(fid=fid):
                r=scaled.compare(fid,scaled.S[fid][2]);self.assertTrue(r['comparison'][1]['eligible'],r);self.assertTrue(r['material_improvement'],r)
    def test_exact_digital(self):
        for fid in ('D08-F02','D08-F08','D16-F05'):
            with self.subTest(fid=fid):
                r=discrete.compare(fid,discrete.D[fid][1],repeat=1);self.assertTrue(r['comparison'][1]['eligible'],r)
    def test_geometry(self):
        for fid in geometry.G:
            with self.subTest(fid=fid):
                r=geometry.compare(fid);self.assertTrue(r['comparison'][1]['eligible'],r)
    def test_workflow(self):
        with tempfile.TemporaryDirectory() as t:
            d=Path(t)/'q';r=run({'kind':'model_upgrade','project':{'query':'Maxwell'}},d)
            self.assertTrue(verify(d)['verified']);self.assertTrue(r['result']['families'])
            d=Path(t)/'u';r=run({'kind':'model_upgrade','project':{'family_id':'D01-F15','parameters':scaled.S['D01-F15'][2]}},d)
            self.assertTrue(verify(d)['verified']);self.assertTrue(r['result']['comparison'][1]['eligible'])
if __name__=='__main__':unittest.main()
