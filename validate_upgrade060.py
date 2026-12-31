import json,time
from pathlib import Path
from eda.upgrade060.benchmarks import pulse_case,padded_case
P=Path('reports/upgrade060');P.mkdir(exist_ok=True);rows=[]
for k in range(12):
    n=80+8*(k%4);thick=10+2*(k%3);courant=.72+.04*(k%3);steps=round(2.5*n/courant*.8);start=time.monotonic()
    r=pulse_case(n=n,thick=thick,target=10**(-4-k%3),courant=courant,steps=steps,transverse=4+k%3,width=4.+k%4);rows.append(dict(case=f'PULSE-{k}',seconds=time.monotonic()-start,**r));print(rows[-1],flush=True)
for k in range(6):
    n=26+2*k;thick=6+k%3;start=time.monotonic();r=padded_case(n=n,thick=thick,steps=30+2*k,width=2.2+.1*k,offset=10);rows.append(dict(case=f'PADDED-{k}',seconds=time.monotonic()-start,**r));print(rows[-1],flush=True)
(P/'validation.json').write_text(json.dumps(rows,indent=2));s=dict(cases=len(rows),passed=sum(r['passed'] for r in rows),minimum_grade=min(r['grade'] for r in rows),scope='homogeneous isotropic 3D split-field PML validation; no CPML or arbitrary geometry external qualification');(P/'summary.json').write_text(json.dumps(s,indent=2));print(s)
