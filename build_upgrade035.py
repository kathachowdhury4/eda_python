"""Produce independently reproducible checkpoint evidence and complete 400-family status."""
from pathlib import Path
import csv,json,sys,hashlib,math
sys.path.insert(0,str(Path('tests').resolve()))
from test_upgrade035 import STRESS
from eda.upgrade035.registry import catalog,compare,UPGRADES
from eda.upgrade035.maths import probes
from eda.upgrade035.poisson3d import solve
import numpy as np
OUT=Path('reports/upgrade035');OUT.mkdir(parents=True,exist_ok=True)
def dump(name,doc): (OUT/name).write_text(json.dumps(doc,indent=2,allow_nan=False))
cases=[]
for fid in UPGRADES:
    for scenario,p in [('nominal',{}),('stress',STRESS[fid])]:
        r=compare(fid,p);r.pop('output');r['scenario']=scenario;r['parameters']=p;cases.append(r)
assert all(r['comparison'][1]['eligible'] for r in cases)
rows=catalog()
for row in rows:
    fid=row['family_id'];mine=[c for c in cases if c['family_id']==fid]
    if mine:
        row['candidate_status']='validated_bounded_nominal_and_stress'
        row['validation_cases']=len(mine);row['min_candidate_grade']=min(c['comparison'][1]['grade'] for c in mine);row['demonstrated_improvement']=any(c['material_improvement'] for c in mine)
    else:row.update(validation_cases=0,min_candidate_grade=None,demonstrated_improvement=False)
assert len(rows)==400
dump('family_register.json',rows);dump('comparisons.json',cases)
with (OUT/'family_register.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
convergence=[]
for n in (8,16,32):
    x=(np.arange(n)+.5)/n;z=np.arange(1,n+1)/(n+1)
    phi=np.cos(np.pi*x[:,None,None])*np.cos(2*np.pi*x[None,:,None])*np.sin(np.pi*z[None,None,:])
    rho=8.8541878128e-12*2*6*np.pi**2*phi
    r=solve(1.,1.,1.,2.,0.,rho.tolist());err=float(np.linalg.norm(np.asarray(r['field']['nodal_values'])[:,:,1:-1]-phi)/np.linalg.norm(phi))
    convergence.append(dict(grid=n,relative_error=err,grade=100*(1-err),**r['metrics']))
dump('poisson3d_convergence.json',convergence)
dump('mathematical_rules.json',probes())
stats=dict(families=len(rows),implemented=len(UPGRADES),pending=400-len(UPGRADES),pending_runnable=sum(r['candidate_status']=='not_implemented' for r in rows),blocked=sum(r['candidate_status']=='blocked_exact_core' for r in rows),comparison_cases=len(cases),passed=sum(c['comparison'][1]['eligible'] for c in cases),improved=sum(r['demonstrated_improvement'] for r in rows),min_grade=min(c['comparison'][1]['grade'] for c in cases),or_cases=sum(c['or_selection'] is not None for c in cases),poisson3d_convergence=convergence)
dump('summary.json',stats);print(json.dumps(stats,indent=2))
