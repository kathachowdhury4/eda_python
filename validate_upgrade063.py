import json,random,time
from pathlib import Path
from eda.upgrade063.reference import case,uniform,layered,junction
P=Path('reports/upgrade063');P.mkdir(exist_ok=True);rng=random.Random(63);rows=[]
for i in range(20):
    shape=[rng.randint(8,15) for _ in range(3)];L=[rng.uniform(.7e-6,1.5e-6) for _ in range(3)];t=time.monotonic();r=case(shape,L,amplitude=rng.uniform(.2,.8),offset=rng.uniform(-.2,.2),epsilon_r=rng.uniform(4,15),ni=10**rng.uniform(15,18),temperature_k=rng.uniform(250,400));rows.append(dict(case=f'MANUFACTURED-{i}',seconds=time.monotonic()-t,**r));print(rows[-1],flush=True)
for i in range(4):
    rows.append(dict(case=f'UNIFORM-{i}',**uniform(doping=(-1 if i%2 else 1)*10**(17+i))))
    rows.append(dict(case=f'LAYERED-{i}',**layered(shape=(12+2*i,7,8),epsilon=(3.+i,10.+i))))
    rows.append(dict(case=f'JUNCTION-{i}',**junction(nx=24+8*i,doping=1e18*(i+1))))
for n in (8,16,24,32,40):
    t=time.monotonic();r=case([n]*3,[1e-6]*3);rows.append(dict(case=f'SCALE-{n}',seconds=time.monotonic()-t,**r));print(rows[-1],flush=True)
(P/'validation.json').write_text(json.dumps(rows,indent=2));r=dict(cases=len(rows),passed=sum(v['passed'] for v in rows),minimum_grade=min(v['grade'] for v in rows),max_dofs=max(v['dofs'] for v in rows),scope='3D nonlinear semiconductor equilibrium Poisson-Boltzmann with independent manufactured, dielectric interface and 1D junction references');(P/'summary.json').write_text(json.dumps(r,indent=2));print(r)
