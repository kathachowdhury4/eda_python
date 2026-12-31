"""Independent continuum TCAD recombination validation with retained grades."""
import itertools,json,time
from pathlib import Path
import numpy as np
from eda.upgrade075.reference import illuminated_slab,recombining_junction
from eda.upgrade068.bipolar import solve
from eda.upgrade068.project import grade
from eda.workflow031 import run,verify

def main():
    dest=Path('reports/upgrade075');dest.mkdir(parents=True,exist_ok=True);rows=[];start=time.perf_counter()
    for n,tau,G,B,A in [(n,t,G,B,A) for n,t,G in itertools.product((32,64),(1e-8,1e-7),(1e24,1e25)) for B,A in ((0.,0.),(1e-17,1e-43))]:
        p,ref=illuminated_slab([n,3,3],[5e-6,1e-6,1e-6],tau_s=tau,generation_m3_s=G,radiative_m3_s=B,auger_m6_s=A)
        r=solve(**p);gs=[grade(np.asarray(r[k])[:,0,0],ref['density_m3']) for k in ('electron_density_m3','hole_density_m3')]
        gs.append(grade([r['integrated_recombination_particles_s']],[ref['integrated_recombination_particles_s']]))
        for k in ('electron_contact_current_a','hole_contact_current_a'):gs.append(grade([r[k][f] for f in ('x_min','x_max')],[ref[k][f] for f in ('x_min','x_max')]))
        rows.append({'kind':'illuminated_intrinsic_slab','shape':p['shape'],'tau':tau,'generation':G,'radiative':B,'auger':A,'grades':gs,'minimum_grade':min(gs),'iterations':r['gummel_iterations'],'recombination_residual':r['residual_history'][-1]['recombination_residual']});print(rows[-1]['kind'],n,tau,G,min(gs),flush=True)
    for n,bias,G in itertools.product((48,96),(-.025,.025,.05),(0.,1e23)):
        p,ref=recombining_junction([n,4,4],[2e-6,1e-6,1e-6],bias=bias,generation_m3_s=G)
        r=solve(**p);gs=[grade(np.asarray(r[k])[:,0,0],ref[k]) for k in ('potential_v','electron_density_m3','hole_density_m3')]
        gs.append(grade([r['integrated_recombination_particles_s']],[ref['integrated_recombination_particles_s']]))
        for k in ('electron_contact_current_a','hole_contact_current_a'):gs.append(grade([r[k][f] for f in ('x_min','x_max')],[ref[k][f] for f in ('x_min','x_max')]))
        rows.append({'kind':'recombining_pn_junction','shape':p['shape'],'bias':bias,'generation':G,'grades':gs,'minimum_grade':min(gs),'iterations':r['gummel_iterations'],'recombination_residual':r['residual_history'][-1]['recombination_residual']});print(rows[-1]['kind'],n,bias,G,min(gs),flush=True)
    grades=[g for row in rows for g in row['grades']];summary={'cases':len(rows),'comparisons':len(grades),'passed_95':sum(g>=95 for g in grades),'minimum_grade':min(grades),'maximum_gummel_iterations':max(r['iterations'] for r in rows),'elapsed_s':time.perf_counter()-start,'scope':'Independent nonlinear intrinsic slab and biased doped junction 1D collocation vs fully coupled 3D Poisson-SG with SRH, radiative and Auger pair rates'}
    (dest/'validation.json').write_text(json.dumps(rows,indent=2));(dest/'summary.json').write_text(json.dumps(summary,indent=2));print(summary,flush=True)
    out=dest/'e2e'
    if not out.exists():
        r=run({'kind':'tcad_bipolar_3d','project':{'mode':'junction_recombination_reference','parameters':{'shape':[96,4,4],'lengths_m':[2e-6,1e-6,1e-6]}}},out);(dest/'e2e_summary.json').write_text(json.dumps({'result':r,'verification':verify(out)},indent=2))
    return int(summary['passed_95']!=len(grades))
if __name__=='__main__':raise SystemExit(main())
