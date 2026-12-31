"""Additional project-level validation beyond nominal/stress admission fixtures."""
import json,math,tempfile
from pathlib import Path
from eda.upgrade047 import reference as q,scientific as s
from eda.upgrade048 import registry as r
from eda.upgrade048.unified import cumulative_admissions
from eda.workflow031 import run,verify
from eda.geometry import STACK
def main():
    rows=[]
    for heat in (0.,1e5,2e6):
        p=dict(**STACK,capacity=2e6,initial=310.,cold=300.,hot=360.,heat=heat,dt=.001,steps=8)
        o=s.transient_heat(**p);rows.append(dict(case='nonuniform_transient_heat',heat=heat,passed=q.certify('D15-F02',p,o),metrics=o['metrics']))
    for size,n in ((.01,3),(1e-12,3)):
        p=dict(size=size,n=n,wavenumber=1/size,loss=.11);o=s.maxwell(**p);rows.append(dict(case='maxwell_3d_scaled',size=size,n=n,passed=q.certify('D14-F01',p,o),metrics=o['metrics']))
    for nu in (.15,.45):
        p=dict(width=.01,depth=.02,height=.004,n=3,young=1e11,poisson=nu,alpha=1e-5,delta_t=60.,boundary_strain=[.001,.002,-.001]);o=s.thermoelastic(**p);rows.append(dict(case='nonuniform_affine_3d_thermoelastic',passed=q.certify('D15-F14',p,o),metrics=o['metrics']))
    for n in (8,16):
        p=dict(n=n,viscosity=.05,dt=.01,steps=15,size=.01);o=s.navier(**p);rows.append(dict(case='spectral_fluid',n=n,passed=q.certify('D15-F09',p,o),metrics=o['metrics']))
    root=Path('reports/upgrade048/workflow_validation');root.mkdir(exist_ok=True)
    # Real dispatch, serialized outputs, provenance and seal verification.
    for fid,params in [('D10-F09',r.D['D10-F09'][1]),('D14-F01',dict(size=1e-12,n=2,wavenumber=1e12,loss=.1))]:
        with tempfile.TemporaryDirectory(dir=root) as t:
            dst=Path(t)/'output';out=run(dict(kind='model_upgrade',project=dict(family_id=fid,parameters=params)),dst);integrity=verify(dst);x=out['result']
            rows.append(dict(case='integrated_selector',family=fid,passed=x['selected']=='upgrade' and integrity['verified'] and x['family_admitted'],selected=x['selected'],manifest=integrity))
    (root/'independent_project_validation.json').write_text(json.dumps(rows,indent=2));print(json.dumps(rows,indent=2))
    assert all(r['passed'] for r in rows)
if __name__=='__main__':main()
