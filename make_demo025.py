import sys,json,zipfile
from pathlib import Path
sys.path.insert(0,'tests')
from eda.engineering_project import execute
from test_harmonic025 import fixture as harmonic
from test_elastoplastic025 import fixture as plastic
from test_modal025 import fixture as modal
from test_frictionless_contact025 import fixture as contact
from test_magnetostatic025 import fixture as magnetic
from eda.cylindrical_mesh import fixture
root=Path('../../outputs/eda025/demo');root.mkdir(parents=True,exist_ok=True)
for name,fn in [('harmonic',harmonic),('elastoplastic',plastic),('modal',modal),('frictionless_contact',contact),('magnetostatic',magnetic)]:
    p,d=fn();s=execute({"geometry":{"kind":"embedded"},"project":p,"analysis":name,"controls":d},root/name);print(name,s["metrics"],flush=True)
p=fixture(n=16);del p["imported_mesh"]
g={"kind":"rounded_rectangle","width_m":.006,"depth_m":.004,"height_m":.002,"fillet_radius_m":.001,"corner_segments":8,"radial":2,"axial":3,"axial_materials":["solid"]*3,"minimum_geometry_grade":99.}
s=execute({"geometry":g,"project":p,"analysis":"steady","controls":{}},root/'fillet');print('fillet',s['metrics'],flush=True)
out=Path('../../deliverables/EDA_3D_Advanced_Solvers_Demo_025.zip')
with zipfile.ZipFile(out,'w',zipfile.ZIP_DEFLATED) as z:
    for f in sorted(root.rglob('*')):
        if f.is_file():z.write(f,f.relative_to(root))
with zipfile.ZipFile(out) as z:assert z.testzip() is None
