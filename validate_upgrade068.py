"""Repeatable independent bipolar TCAD benchmark campaign."""
import json,time,math,pathlib,itertools,sys
import numpy as np
from eda.upgrade068.bipolar import solve,uniform_case
from eda.upgrade068.reference import smooth_junction
from eda.upgrade068.project import grade
from eda.workflow031 import run,verify
def main():
    dest=pathlib.Path('reports/upgrade068');dest.mkdir(parents=True,exist_ok=True);rows=[]
    for mesh,bias,doping in itertools.product(((8,4,4),(16,8,8),(24,12,8)),(-.05,.01,.05),(1e19,-1e20)):
        spec,ref=uniform_case(mesh,(1e-6,.4e-6,.3e-6),doping=doping,bias=bias)
        t=time.perf_counter();r=solve(**spec);g=grade([r['total_contact_current_a']['x_max']],[ref])
        rows.append(dict(kind='uniform_analytic',shape=mesh,bias=bias,doping=doping,grade=g,dofs=r['dofs'],iterations=r['gummel_iterations'],seconds=time.perf_counter()-t,poisson_residual=r['residual_history'][-1]['poisson_residual']))
        print('uniform',mesh,bias,doping,g,flush=True)
    for mesh,bias,amp in itertools.product(((24,3,3),(48,4,4)),(-.02,.02,.04),(1e19,2e19)):
        spec,ref=smooth_junction(mesh,(1e-6,.3e-6,.3e-6),bias=bias,doping_amplitude=amp)
        t=time.perf_counter();r=solve(**spec);gs=[grade(np.asarray(r['potential_v'])[:,0,0],ref['potential_v']),grade(np.asarray(r['electron_density_m3'])[:,0,0],ref['n_m3']),grade(np.asarray(r['hole_density_m3'])[:,0,0],ref['p_m3']),grade([r['total_contact_current_a']['x_max']],[ref['x_max_current_a']])]
        rows.append(dict(kind='junction_continuum',shape=mesh,bias=bias,doping=amp,grade=min(gs),field_grades=gs,dofs=r['dofs'],iterations=r['gummel_iterations'],seconds=time.perf_counter()-t,poisson_residual=r['residual_history'][-1]['poisson_residual']))
        print('junction',mesh,bias,amp,min(gs),flush=True)
    for mesh in ((24,24,24),(40,40,40)):
        spec,ref=uniform_case(mesh,(1e-6,.8e-6,.6e-6),bias=.02,doping=1e19)
        t=time.perf_counter();r=solve(**spec);g=grade([r['total_contact_current_a']['x_max']],[ref])
        rows.append(dict(kind='uniform_scale',shape=mesh,bias=.02,doping=1e19,grade=g,dofs=r['dofs'],iterations=r['gummel_iterations'],seconds=time.perf_counter()-t,poisson_residual=r['residual_history'][-1]['poisson_residual']))
        print('scale',mesh,g,flush=True)
    (dest/'validation.json').write_text(json.dumps(rows,indent=2))
    summary={'total':len(rows),'passed':sum(r['grade']>=95 for r in rows),'minimum_grade':min(r['grade'] for r in rows),'maximum_dofs':max(r['dofs'] for r in rows),'max_seconds':max(r['seconds'] for r in rows),'scope':'internal analytical drift current and independent continuum collocation comparison; no foundry qualification'}
    (dest/'summary.json').write_text(json.dumps(summary,indent=2));print(summary,flush=True)
    output=dest/'e2e_junction'
    if not output.exists():
        result=run({'kind':'tcad_bipolar_3d','project':{'mode':'junction_reference','parameters':{'shape':[48,4,4],'lengths_m':[1e-6,.3e-6,.3e-6],'bias':.025}}},output)
        (dest/'e2e_summary.json').write_text(json.dumps({'result':result,'manifest':verify(output)},indent=2))
    return int(summary['passed']!=summary['total'])
if __name__=='__main__':raise SystemExit(main())
