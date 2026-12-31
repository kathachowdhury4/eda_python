import copy,hashlib,json,tempfile,threading,time,unittest
from pathlib import Path
from fastapi.testclient import TestClient
import numpy as np
from eda.upgrade081.electrothermal import DEFAULT,validate,run
from eda.upgrade081.reference import diffusion,nonlinear,parallel_layers,advection
from eda.upgrade081.runtime import Journal,execute
from eda.web import create_app

class RuntimeTests(unittest.TestCase):
    def test_reference(self):
        self.assertGreater(diffusion(6)["grade"],95.)
        self.assertGreater(nonlinear(5)["grade"],95.)
        self.assertGreater(parallel_layers(6)["grade"],99.99)
        self.assertEqual(advection(5)["grade"],100.)
    def test_bad_grid(self):
        p=copy.deepcopy(DEFAULT);p["shape"]=[3,3,3]
        with self.assertRaises(Exception):validate(p)
    def test_manifest_and_fields(self):
        with tempfile.TemporaryDirectory() as d:
            p=copy.deepcopy(DEFAULT);p.update(shape=[6,6,6],frame_count=3)
            target=Path(d)/"run";r=execute({"engine":"electrothermal","parameters":p},target)
            self.assertEqual(r["status"],"completed");self.assertEqual(r["frames"],4)
            for n,h in json.loads((target/"manifest.json").read_text()).items():
                self.assertEqual(hashlib.sha256((target/n).read_bytes()).hexdigest(),h)
            with np.load(target/"frame_0003.npz",allow_pickle=False) as f:
                self.assertEqual(f["temperature_K"].shape,(6,6,6))
                self.assertTrue(np.isfinite(f["potential_V"]).all())
    def test_pause_cancel(self):
        with tempfile.TemporaryDirectory() as d:
            j=Journal(Path(d)/"run",{"engine":"electrothermal","parameters":DEFAULT})
            j.control("pause");thread=threading.Thread(target=j.run);thread.start();time.sleep(.04)
            self.assertEqual(j.snapshot()["status"],"paused");self.assertEqual(j.snapshot()["frames"],0)
            j.control("cancel");thread.join(5)
            self.assertEqual(j.snapshot()["status"],"cancelled");self.assertFalse((j.root/"manifest.json").exists())
    def test_tetra_import_and_vtk(self):
        from eda.upgrade081.tetra_runtime import DEFAULT as TD,build
        from eda.reuse_cfd.fv3d.mesh import box_tets,_FACES
        from eda.upgrade081.vtk import export
        import xml.etree.ElementTree as ET
        c=copy.deepcopy(TD);c.update(subdivisions=[2,2,2],size_m=[1.,1.,2.])
        nodes,tets=box_tets((2,2,2),(1.,1.,2.))
        faces,counts=np.unique(np.vstack([np.sort(tets[:,list(f)],axis=1) for f in _FACES]),axis=0,return_counts=True)
        boundary=[]
        for face in faces[counts==1]:
            z=nodes[face,2].mean();boundary.append({"vertices":face.tolist(),"patch":"inlet" if z==0 else "outlet" if z==2 else "wall"})
        c.update(geometry="imported_tets",imported_mesh={"nodes_m":nodes.tolist(),"tets":tets.tolist(),"boundary_faces":boundary})
        m=build(c);self.assertEqual(m.n_cells,48);self.assertAlmostEqual(m.V.sum(),2.)
        with tempfile.TemporaryDirectory() as d:
            gp=Path(d)/"mesh.npz";fp=Path(d)/"frame.npz"
            np.savez(gp,nodes_m=m.nodes,tets=m.tets);np.savez(fp,cell_centres_m=m.C,pressure_Pa=np.zeros(m.n_cells))
            ext,data=export(fp,gp);self.assertEqual(ext,".vtu");self.assertEqual(ET.fromstring(data).find(".//Piece").get("NumberOfCells"),"48")
        c["imported_mesh"]["boundary_faces"].pop()
        with self.assertRaises(Exception):build(c)
    def test_api(self):
        with tempfile.TemporaryDirectory() as d:
            app=create_app(Path(d)/"test.sqlite");client=TestClient(app);auth={"X-EDA-Token":app.state.local_token}
            p=copy.deepcopy(DEFAULT);p.update(shape=[6,6,6],frame_count=3)
            req={"engine":"electrothermal","parameters":p}
            self.assertEqual(client.post("/api/runtime-3d",json=req).status_code,403)
            res=client.post("/api/runtime-3d",json=req,headers=auth);self.assertEqual(res.status_code,201,res.text);ident=res.json()["id"]
            for _ in range(100):
                result=client.get("/api/runtime-3d/"+ident).json()
                if result["status"] in ("completed","failed"):break
                time.sleep(.03)
            self.assertEqual(result["status"],"completed",result)
            self.assertEqual(client.get("/runtime-3d/"+ident).status_code,200)
            self.assertEqual(client.get("/api/runtime-3d/"+ident+"/frame/0").json()["index"],0)
            self.assertEqual(client.get("/api/runtime-3d/"+ident+"/full/0").status_code,200)
            self.assertEqual(client.get("/api/runtime-3d/"+ident+"/vtk/0").status_code,200)
            self.assertEqual(client.get("/api/runtime-3d/"+ident+"/frame/99").status_code,404)
if __name__=="__main__":unittest.main()
