"""Analytical transfer matrix validation of 3D driven Maxwell scattering."""
import pathlib,json,time,itertools
import numpy as np
from eda.upgrade069.project import stack
from eda.upgrade069.scatter import solve
from eda.upgrade069.reference import transfer_matrix,grade_report
from eda.workflow031 import run,verify
def main():
    dest=pathlib.Path('reports/upgrade069');dest.mkdir(parents=True,exist_ok=True)
    rows=[]
    controls={'steps':2000,'pulse_width_s':5e-11,'delay_s':2e-10,'center_frequency_hz':10e9,'frequencies_hz':[7e9,10e9,13e9]}
    stacks=[]
    for er,cells in itertools.product((1.5,2.25,4.),(8,16,24)):stacks.append([{'cells':cells,'epsilon_r':er,'mu_r':1.,'conductivity_s_m':0.}])
    for er,sig in itertools.product((2.25,4.),(.02,.08)):stacks.append([{'cells':16,'epsilon_r':er,'mu_r':1.,'conductivity_s_m':sig}])
    stacks.append([{'cells':8,'epsilon_r':2.25,'mu_r':1.,'conductivity_s_m':0.},{'cells':12,'epsilon_r':4.,'mu_r':1.,'conductivity_s_m':0.}])
    stacks.append([{'cells':6,'epsilon_r':4.,'mu_r':1.,'conductivity_s_m':.04},{'cells':8,'epsilon_r':1.8,'mu_r':1.,'conductivity_s_m':0.},{'cells':6,'epsilon_r':3.,'mu_r':1.,'conductivity_s_m':.02}])
    for i,layers in enumerate(stacks):
        p={'shape':[4,4,128],'spacing_m':[.0005]*3,'layers':layers,'start_plane':58,'controls':controls}
        spec,ref=stack(p);t=time.perf_counter();r=solve(**spec);g=grade_report(r,transfer_matrix(r['frequencies_hz'],ref))
        rows.append({'case':i,'layers':layers,'grade':g['minimum_grade'],'late_signal_peak_fraction':r['late_signal_peak_fraction'],'seconds':time.perf_counter()-t,'frequency_grades':g['rows']})
        print(i,g['minimum_grade'],r['late_signal_peak_fraction'],flush=True)
    summary={'cases':len(rows),'passed':int(sum(r['grade']>=95 for r in rows)),'frequency_comparisons':sum(len(r['frequency_grades']) for r in rows),'minimum_grade':min(r['grade'] for r in rows),'maximum_late_signal_fraction':max(r['late_signal_peak_fraction'] for r in rows),'scope':'3D full-vector calibrated normal-incidence co-polar scattering vs independent continuum multilayer characteristic matrix, unit-incident-power normalization'}
    (dest/'validation.json').write_text(json.dumps(rows,indent=2));(dest/'summary.json').write_text(json.dumps(summary,indent=2));print(summary,flush=True)
    output=dest/'e2e'
    if not output.exists():
        p={'shape':[4,4,128],'spacing_m':[.0005]*3,'layers':stacks[-1],'start_plane':58,'controls':{**controls,'store_every':250}}
        r=run({'kind':'maxwell_scattering_3d','project':{'mode':'stack_reference','parameters':p}},output)
        (dest/'e2e_summary.json').write_text(json.dumps({'result':r,'manifest':verify(output)},indent=2))
    return int(summary['passed']!=summary['cases'])
if __name__=='__main__':raise SystemExit(main())
