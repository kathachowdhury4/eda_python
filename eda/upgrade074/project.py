"""Multiport RF workflow, matrix transforms and Touchstone artifacts."""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import json,csv
from pathlib import Path
import numpy as np
from .network import multiport,metrics,mixed_mode,renormalize,cascade,deembed,req
from .touchstone import export,parse

@_eda_instrument("upgrade074.project.execute")
def execute(project: '_EDAAny',dest: '_EDAAny') -> 'dict[str, _EDAAny]':
    from ..workflow031 import seal
    req(type(project) is dict and set(project)=={'mode','parameters'} and project['mode'] in ('network','touchstone','deembed'),'RF workflow mode')
    mode=project['mode'];p=project['parameters']
    if mode=='network':
        req(type(p) is dict and set(p)=={'network','mixed_mode_pairs'},'Network project contract')
        result=multiport(p['network']);z=[x['reference_ohm'] for x in result['ports']];pairs=p['mixed_mode_pairs']
        if pairs:
            for row in result['rows']:
                S=np.array(row['s_real'])+1j*np.array(row['s_imag']);M,names,diag=mixed_mode(S,z,pairs)
                row['mixed_mode']={'order':names,'s_real':M.real.tolist(),'s_imag':M.imag.tolist(),**diag}
        common=z[0] if all(x==z[0] for x in z) else None;n=len(z)
    elif mode=='touchstone':
        req(type(p) is dict and set(p)=={'text','nports'},'Touchstone project contract')
        result=parse(p['text'],p['nports']);common=result['reference_ohm'];n=result['nports']
    else:
        req(type(p) is dict and set(p)=={'measured','left','right'},'Deembedding project contract')
        datasets=[parse(p[k],2) for k in ('measured','left','right')];common=datasets[0]['reference_ohm'];n=2
        req(all(x['reference_ohm']==common for x in datasets),'Fixture reference mismatch')
        freqs=[[r['frequency_hz'] for r in x['rows']] for x in datasets];req(freqs[0]==freqs[1]==freqs[2],'Fixture frequency grids must match exactly')
        rows=[]
        for a,b,c in zip(*(x['rows'] for x in datasets)):
            M,L,R=[np.array(x['s_real'])+1j*np.array(x['s_imag']) for x in (a,b,c)]
            S=deembed(M,L,R,common);closure=float(np.max(abs(cascade([L,S,R],common)-M)))
            req(closure<=1e-7,'Fixture closure validation')
            rows.append({'frequency_hz':a['frequency_hz'],'s_real':S.real.tolist(),'s_imag':S.imag.tolist(),'reembedding_error':closure,**metrics(S)})
        result={'status':'PASS','rows':rows,'scope':'Equal real reference two-port fixture removal; no physical calibration standard verification'}
    d=Path(dest);d.mkdir();(d/'project.json').write_text(json.dumps(project,indent=2,allow_nan=False));(d/'results.json').write_text(json.dumps(result,allow_nan=False))
    with (d/'scattering.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['frequency_hz','max_singular_value','reciprocity_error']+[f'S{i+1}{j+1}_{k}' for j in range(n) for i in range(n) for k in ('real','imag')])
        for r in result['rows']:w.writerow([r['frequency_hz'],r['max_singular_value'],r['reciprocity_error']]+[r[f's_{k}'][i][j] for j in range(n) for i in range(n) for k in ('real','imag')])
    if common is not None:(d/f'network.s{n}p').write_text(export(result['rows'],common))
    seal(d);return {'rows':len(result['rows']),'port_count':n,'passive_rows':sum(x['passive'] for x in result['rows']),'max_reciprocity_error':max(x['reciprocity_error'] for x in result['rows']),'common_reference_ohm':common,'scope':result['scope']}
