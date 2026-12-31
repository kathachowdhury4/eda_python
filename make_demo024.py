import copy,json,sys,zipfile,hashlib
from pathlib import Path
sys.path.insert(0,'tests')
from eda.engineering_project import execute
from test_maxwell_cavity024 import fixture as em
from test_thermal_contact024 import fixture as contact
from eda.simulation_project import DEFAULT
root=Path('../../outputs/eda024/demo')
for tag,fixture,analysis in [('cavity',em,'maxwell_cavity'),('thermal_contact',contact,'thermal_contact')]:
    p,d=fixture();spec={'geometry':{'kind':'embedded'},'project':p,'analysis':analysis,'controls':d};r=execute(spec,root/tag);print(tag,r['metrics'])
p=copy.deepcopy(DEFAULT);p.pop('width_m');p.pop('depth_m');p.pop('mesh');p['materials']=p.pop('layers');p['materials'][0].pop('thickness_m');p['analytic_reference']=False
# Curved thermal boundary uses end faces; electric end-face voltages.
p['voltage_v']={'z_min':0.,'z_max':.01}
g={'kind':'frustum','bottom_radius_m':.002,'top_radius_m':.0015,'inner_ratio':.25,'height_m':.002,'angular':32,'radial':2,'axial':4,'axial_materials':['Conductive solid']*4,'minimum_geometry_grade':95}
r=execute({'geometry':g,'project':p,'analysis':'steady','controls':{}},root/'tapered_via')
print('tapered',r.get('metrics',{}))
out=Path('../../deliverables/EDA_3D_Taper_Maxwell_Thermal_Contact_Demo_024.zip')
with zipfile.ZipFile(out,'w',zipfile.ZIP_DEFLATED) as z:
    for f in sorted(root.rglob('*')):
        if f.is_file():z.write(f,f.relative_to(root))
with zipfile.ZipFile(out) as z:assert z.testzip() is None
