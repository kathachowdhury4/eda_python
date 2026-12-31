import copy,json,tempfile,unittest
from pathlib import Path
from eda.orthogonal_mesh import build,write_gmsh,step_export
from eda.mesh_import import read_gmsh22,validate_import
from eda.simulation_project import solve_project,write_project
from eda.project_benchmark020 import GEOMETRY,parameters,benchmark
from eda.spec import ValidationError

class ImportedProject(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.m=build(GEOMETRY)
    def test_l_section_exact(self):
        p=parameters(self.m);s=solve_project(p);g=benchmark(p,s)
        self.assertEqual(len(g),6);self.assertGreater(min(x["grade"] for x in g.values()),99.99)
        self.assertAlmostEqual(s["metrics"]["joule_power_w"],.3,places=12)
        self.assertAlmostEqual(s["metrics"]["max_temperature_k"],301.25,places=8)
        self.assertGreater(s["mesh_quality"]["minimum_mean_ratio"],.7)
    def test_gmsh_roundtrip(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/"l.msh";write_gmsh(self.m,path);m,provenance=read_gmsh22(path,1.)
            self.assertEqual(m,self.m);self.assertEqual(provenance["format"],"gmsh-2.2-ascii")
            p=parameters(m);out=Path(tmp)/"sim";s=write_project(p,out,import_provenance=provenance)
            self.assertEqual(len(benchmark(p,s)),6)
            self.assertTrue((out/"mesh_import_provenance.json").exists())
            with self.assertRaises(ValidationError):write_project(p,Path(tmp)/"wrong",step=True)
    def test_step(self):
        try:import cadquery
        except ImportError:self.skipTest("cadquery unavailable")
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/"l.step";step_export(GEOMETRY,self.m,path)
            self.assertGreater(path.stat().st_size,1000)
    def test_bad_mesh(self):
        for kind in ("missing","duplicate","unknown_material","inverted","interior","wrong_vertex"):
            with self.subTest(kind=kind):
                m=copy.deepcopy(self.m)
                if kind=="missing":m["boundary_groups"]["z_min"].pop()
                elif kind=="duplicate":m["boundary_groups"]["z_max"].append(m["boundary_groups"]["z_min"][0])
                elif kind=="unknown_material":m["cell_materials"][0]="invalid"
                elif kind=="inverted":m["tetrahedra"][0][1],m["tetrahedra"][0][2]=m["tetrahedra"][0][2],m["tetrahedra"][0][1]
                elif kind=="interior":m["boundary_groups"]["z_max"].append(m["tetrahedra"][0][:3])
                else:m["tetrahedra"][0][0]=True
                with self.assertRaises(ValidationError):validate_import(m,["solid"])
    def test_overlap_conflict(self):
        p=copy.deepcopy(GEOMETRY);p["boxes"].append({**p["boxes"][0],"material":"other"})
        with self.assertRaises(ValidationError):build(p)
    def test_arbitrary_analytic_reference_rejected(self):
        p=parameters(self.m);p["analytic_reference"]=True
        with self.assertRaises(ValidationError):solve_project(p)
    def test_bad_gmsh(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/"bad.msh";path.write_text("$MeshFormat\n4.1 0 8\n$EndMeshFormat\n")
            with self.assertRaises(ValidationError):read_gmsh22(path,1.)

if __name__=="__main__":unittest.main()
