"""Numerical benchmark grades for new 3D solver scopes, not industrial certification."""
import json,math,base64,tempfile
from pathlib import Path
import numpy as np
from eda.upgrade087 import cad,coupled,dispersive,geometry
from eda.upgrade086 import fem
def grade(actual,reference):
    a=np.asarray(actual,float);b=np.asarray(reference,float)
    err=float(np.linalg.norm((a-b).ravel())/max(np.linalg.norm(b.ravel()),1e-30))
    return dict(relative_error=err,grade=max(0.,100*(1-err)))
def step(s):
    import cadquery as cq
    with tempfile.TemporaryDirectory() as tmp:
        p=Path(tmp)/'test.step';cq.exporters.export(s,str(p));return base64.b64encode(p.read_bytes()).decode()
def run():
    import cadquery as cq
    rows=[]
    s=cad.describe(step(cq.Workplane('XY').circle(2).extrude(3)),'step')
    rows.append(dict(case='Curved STEP cylinder exact volume',**grade(s['volume_mm3'],12*math.pi),scope='OCCT mm solid volume'))
    mesh=geometry.graded_tets([[0,.05,.5,1],[0,.25,1],[0,.1,1]])
    rows.append(dict(case='Graded tetra mesh volume',**grade(mesh['volume'],1),scope='Structured tetra volume conservation'))
    for n in (4,6):
        x,t=fem.box([n]*3,[1,1,1]);m=fem.Tetra(x,t);l=np.flatnonzero(x[:,0]==0);h=np.flatnonzero(x[:,0]==1)
        r=coupled.solve(x.tolist(),t.tolist(),3.,0.,10.,300.,np.r_[l,h].tolist(),np.r_[np.zeros(len(l)),np.full(len(h),2)].tolist(),m.bn.tolist(),[300]*len(m.bn))
        rows.append(dict(case=f'Monolithic electrothermal constant-conductivity {n}^3',**grade([r['joule_W'],r['electric_W'],r['thermal_out_W']],[12,12,12]),scope='Analytic DC total power and thermal heat outflow',iterations=r['iterations']))
    for dt in (.02,.01):
        steps=round(1/dt);eps=2;de=3;tau=.5
        r=dispersive.solve([4,4,4],[.2]*3,dt,steps,eps,de,tau,initial='relaxation')
        steady=de/(eps+de);k=(1+de/eps)/tau;expected=steady+(1-steady)*math.exp(-k)
        rows.append(dict(case=f'Debye relaxation dt={dt}',**grade(r['trace'][-1][2],expected),scope='Continuous exact uniform material relaxation'))
    dest=Path('reports/upgrade087');dest.mkdir(exist_ok=True);d=dict(cases=rows,minimum_grade=min(x['grade'] for x in rows),passed=sum(x['grade']>=95 for x in rows),total=len(rows),scope='Independent analytic or manufactured bounded numerical reference comparisons')
    (dest/'3d_benchmark.json').write_text(json.dumps(d,indent=2));print(json.dumps(d));return int(d['passed']!=d['total'])
if __name__=='__main__':raise SystemExit(run())
