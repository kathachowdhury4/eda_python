import unittest,math,tempfile
from pathlib import Path
from eda.upgrade038 import numeric as n,geometry as g,discrete as d,registry as r,unified as u
class Upgrade038(unittest.TestCase):
    def test_scaled(self):
        self.assertAlmostEqual(n.product([1e-200,1e-200],[1e-150])/1e-250,1.)
        self.assertEqual(n.setup(1e100,1.,1e100,0.)['metrics']['passes'],False)
    def test_box(self):
        o=g.csg([2.,2.,2.],[1.,1.,3.],[.5,.5,-.5],'difference')
        self.assertAlmostEqual(o['metrics']['volume_m3'],6.)
        self.assertTrue(g.mesh_checks(o,6.))
    def test_cylinder_and_annulus(self):
        for o in [g.tessellate(.01,.02,.00002),g.barrel(.01,.001,.02)]:
            self.assertTrue(g.mesh_checks(o,o['metrics']['volume_m3']))
    def test_boolean(self):
        p=dict(a=[[0,0,2,2]],b=[[1,1,3,3]],operation='xor')
        self.assertTrue(r.certify('D18-F02',p,g.polygon_boolean(**p)))
    def test_discrete(self):
        for cap in (1,2,5):
            for latency in (1,2,5):
                for flits in (1,7,31):
                    for cycles in (1,6,35):
                        p=dict(credits=cap,latency=latency,flits=flits,cycles=cycles)
                        self.assertTrue(r.certify('D06-F10',p,d.credits(**p)))
        p=dict(width=16,weight=8,count=1000,seed=2);self.assertTrue(r.certify('D16-F03',p,d.stimulus(**p)))
    def test_catalog(self):
        rows=u.catalog();self.assertEqual(len(rows),400);self.assertEqual(len({x['family_id'] for x in rows}),400)
        self.assertTrue(any(x['upgrade_id']=='D18-F05-U038' for x in rows))
    def test_selector_workflow(self):
        from eda.workflow031 import run,verify
        with tempfile.TemporaryDirectory() as t:
            path=Path(t)/'result';r=run(dict(kind='model_upgrade',project=dict(family_id='D14-F10')),path);self.assertTrue(verify(path)['verified']);self.assertEqual(r['result']['family_id'],'D14-F10')
if __name__=='__main__':unittest.main()
