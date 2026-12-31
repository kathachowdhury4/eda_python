import json,math,tempfile,unittest
from pathlib import Path
import numpy as np
from eda.upgrade037 import registry as r,mesh,unified
from eda.workflow031 import run,verify
class Upgrade037(unittest.TestCase):
    def test_admissions(self):
        for fid in unified.admissions():
            with self.subTest(fid=fid):
                a=r.compare(fid,include_output=False)
                self.assertTrue(a['comparison'][1]['eligible'])
    def test_mesh_shared_edge(self):
        v=[[0,0,0],[2,0,0],[0,1,0],[0,0,1],[0,-1,0]]
        t=[[0,1,2,3],[0,1,3,4]]
        f=[sum(p) for p in v]
        o=mesh.refine_mesh(v,t,f,[0,1]);self.assertEqual(o['metrics']['split_elements'],2)
        self.assertEqual(o['metrics']['children'],4);self.assertAlmostEqual(o['metrics']['volume'],2/3)
        self.assertEqual(o['field']['nodal_values'][-1],1)
        vertices=np.array(o['geometry']['vertices_m']);cells=np.array(o['geometry']['tetrahedra'])
        self.assertTrue(all(np.linalg.det(vertices[q[1:]]-vertices[q[0]])>0 for q in cells))
        self.assertEqual(len(o['geometry']['surface_triangles']),8)
    def test_mesh_workflow(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'run';run(dict(kind='mesh_refinement',project=dict(vertices=[[0,0,0],[1,0,0],[0,1,0],[0,0,1]],tetrahedra=[[0,1,2,3]],values=[0,1,1,1])),p)
            self.assertTrue(verify(p)['verified'])
    def test_reject_degenerate(self):
        with self.assertRaises(Exception):mesh.refine_mesh([[0,0,0]]*4,[[0,1,2,3]],[0]*4)
    def test_selector_register(self):
        self.assertEqual(len(unified.catalog()),400)
        self.assertEqual(len({x['family_id'] for x in unified.catalog()}),400)
if __name__=='__main__':unittest.main()
