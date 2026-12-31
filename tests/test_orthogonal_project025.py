import copy,unittest,tempfile,hashlib,json
from pathlib import Path
from eda.orthogonal_mesh import build
from eda.orthogonal_reference import verification,union_volume
from eda.engineering_project import execute
from eda.project_benchmark020 import GEOMETRY,parameters,benchmark
from eda.spec import ValidationError
class OrthogonalProject(unittest.TestCase):
    def test_union_and_variants(self):
        boxes=[{"min_m":[0.,0.,0.],"max_m":[2.,2.,1.],"material":"a"},{"min_m":[1.,1.,0.],"max_m":[3.,3.,1.],"material":"a"}]
        self.assertEqual(union_volume(boxes),7.)
        boxes.append({"min_m":[1.,1.,1.],"max_m":[3.,3.,2.],"material":"b"})
        spec={"boxes":boxes,"max_cell_m":1.}
        for h in (1.,.5):
            spec["max_cell_m"]=h;r=verification(spec,build(spec));self.assertAlmostEqual(r["mesh_volume_m3"],11.,places=10);self.assertAlmostEqual(r["materials"]["b"]["mesh_volume_m3"],4.)
    def test_project_and_independent_fields(self):
        p=parameters(build(GEOMETRY));del p["imported_mesh"]
        g={"kind":"box_union",**GEOMETRY,"minimum_geometry_grade":99.9}
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/"out";s=execute({"geometry":g,"project":p,"analysis":"steady","controls":{}},path)
            grades=benchmark(parameters(build(GEOMETRY)),s);self.assertGreater(min(x["grade"] for x in grades.values()),99.)
            for f,h in json.loads((path/"manifest.json").read_text()).items():self.assertEqual(hashlib.sha256((path/f).read_bytes()).hexdigest(),h)
            self.assertTrue((path/"geometry.msh").exists())
    def test_bad_overlap(self):
        spec=copy.deepcopy(GEOMETRY);spec["boxes"].append(dict(spec["boxes"][0],material="other"))
        with self.assertRaises(ValidationError):build(spec)
