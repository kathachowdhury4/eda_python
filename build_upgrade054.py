import hashlib,inspect,json
from pathlib import Path
from eda.family_grid_extended import STRATEGIES
from eda.upgrade054 import unified
from eda.upgrade054.reference import KERNELS
out=Path('reports/upgrade054');out.mkdir(exist_ok=True)
stress={
'D07-F02':dict(early_leaves=511,late_leaves=512,late_arrival=20),
'D07-F05':dict(shared_literals=128,residual_literals=128,products=20),
'D16-F07':dict(width=32,lhs_a=-32,lhs_b=8,rhs_a=0,rhs_b=0,lhs_offset=4,rhs_offset=0),
'D20-F02':dict(input_width=5,output_width=16,a_coefficient=65535,b_coefficient=32767,offset=17),
'D20-F07':dict(budget=47,required_scope=36),
'D20-F09':dict(elapsed_ticks=61,requested_units=99,expiry_ticks=60,remaining_units=1,state='rejected',plan_hash='a'*64,approved_hash='b'*64,allowlisted=False)}
rows=[];admit={}
for f,s in STRATEGIES.items():
    cases=[unified.compare(f,p) for p in (s.defaults,stress[f])]
    for x in cases:x.pop('output',None)
    rows.extend(cases)
    if all(x['comparison'][1]['eligible'] for x in cases) and any(x['material_improvement'] for x in cases):admit[f]=dict(kernel=KERNELS[f].__name__,kernel_sha256=hashlib.sha256(inspect.getsource(KERNELS[f]).encode()).hexdigest(),scope='extended-v1')
    print(f,[x['comparison'][1]['eligible'] for x in cases],flush=True)
(out/'comparisons.json').write_text(json.dumps(rows,indent=2));(out/'admissions.json').write_text(json.dumps(admit,indent=2));(out/'summary.json').write_text(json.dumps(dict(extended_candidates=6,extended_admitted=len(admit),new_family_admissions=0,comparison_cases=len(rows)),indent=2))
