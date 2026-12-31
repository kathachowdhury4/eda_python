import random,json
from pathlib import Path
from eda.upgrade064.reference import analytic,equilibrium
P=Path('reports/upgrade064');P.mkdir(exist_ok=True);rng=random.Random(64);rows=[]
for i in range(32):
    s=tuple(rng.randint(6,14) for _ in range(3));r=analytic(s,voltage=rng.uniform(-.08,.08),carrier='electron' if i%2 else 'hole',nleft=10**rng.uniform(16,19),nright=10**rng.uniform(16,19),mu=rng.uniform(.01,.1));rows.append(dict(case=f'ANALYTIC-{i}',**r))
for n in (8,16,24,32,40):
    for c in ('electron','hole'):rows.append(dict(case=f'EQUILIBRIUM-{n}-{c}',**equilibrium((n,n,n),c)))
(P/'validation.json').write_text(json.dumps(rows,indent=2));s=dict(cases=len(rows),passed=sum(r['passed'] for r in rows),minimum_grade=min(r['grade'] for r in rows),max_dofs=max(r['dofs'] for r in rows),scope='3D fixed-potential Scharfetter-Gummel electron/hole transport, analytic current and equilibrium reference');(P/'summary.json').write_text(json.dumps(s,indent=2));print(s)
