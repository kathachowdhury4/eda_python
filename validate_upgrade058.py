"""Independent 3D FEM/FDTD model verification campaign, saved record by record."""
import json,random,time,resource
from pathlib import Path
import numpy as np
from eda.upgrade058.yee import plane_wave,solve
from eda.upgrade058.reference import wave_reference,conductive_reference
OUT=Path('reports/upgrade058');OUT.mkdir(exist_ok=True)
rng=random.Random(58);rows=[]
for i in range(64):
    p=dict(shape=[rng.randint(6,15) for k in range(3)],spacing=[rng.uniform(.001,.003) for k in range(3)],epsilon_r=rng.uniform(1,7),mu_r=rng.uniform(1,2),courant=rng.uniform(.25,.95),steps=rng.randint(5,70),mode=[rng.choice([-2,-1,0,1,2]) for k in range(3)],polarization=[.37,.71,1.2])
    if p['mode']==[0,0,0]:p['mode'][0]=1
    start=time.monotonic();o=plane_wave(**p);c=wave_reference(p,o);rows.append(dict(case=f'PW-{i:03d}',parameters=p,**c,seconds=time.monotonic()-start))
for i in range(12):
    shape=[6+i%3,7,8];p=dict(shape=shape,spacing=[.001,.0014,.0018],epsilon_r=1.+i/2,mu_r=1.,conductivity_s_m=.1+i/10,courant=.8,steps=13+i,initial_e=np.broadcast_to(np.array([2.,-1.,.5])[:,None,None,None],(3,*shape)).tolist(),initial_h_a_m=0.)
    start=time.monotonic();o=solve(**p);c=conductive_reference(p,o);rows.append(dict(case=f'LOSS-{i:03d}',**c,seconds=time.monotonic()-start))
# Heterogeneous material and conductivity: exact discrete conservation only.
for i in range(8):
    shape=[10,11,12];grid=np.indices(shape);material=1.+(grid[0]>=5)*(1+i*.5);sigma=.01+(grid[1]>=5)*.05;E=np.zeros((3,*shape));E[2]=np.cos(2*np.pi*grid[0]/shape[0]);start=time.monotonic();o=solve(shape,[.001,.0013,.0016],material,1.,sigma,.7,30,E,0.);scale=np.max(abs(E))/.001;error=max(o['relative_energy_balance'],o['charge_continuity_max_abs']/scale,o['magnetic_divergence_drift_max_abs']/scale);rows.append(dict(case=f'HET-{i:03d}',passed=bool(error<1e-8),grade=float(100*(1-error)),max_normalized_error=float(error),scope='independent discrete conservation identity, not external measurement',seconds=time.monotonic()-start))
for n in (16,32,48,64):
    p=dict(shape=[n]*3,spacing=[.001]*3,epsilon_r=2.,mu_r=1.,courant=.85,steps=20,mode=[1,2,3],polarization=[.2,.8,.4]);start=time.monotonic();o=plane_wave(**p);c=wave_reference(p,o);rows.append(dict(case=f'SCALE-{n}',cells=n**3,field_dofs=6*n**3,**c,seconds=time.monotonic()-start,peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss))
(OUT/'validation.json').write_text(json.dumps(rows,indent=2,allow_nan=False));summary=dict(cases=len(rows),passed=sum(r['passed'] for r in rows),minimum_grade=min(r['grade'] for r in rows),max_field_dofs=max(r.get('field_dofs',0) for r in rows),scope='3D periodic full-vector Maxwell; homogeneous analytical dispersion and conductive decay; heterogeneous conservation')
(OUT/'summary.json').write_text(json.dumps(summary,indent=2));print(summary,flush=True)
