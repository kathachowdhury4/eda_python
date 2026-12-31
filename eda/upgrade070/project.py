"""Shared project execution for nonlinear compact device circuits."""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import csv,json
from pathlib import Path
from .mna import Circuit,require

@_eda_instrument("upgrade070.project.execute")
def execute(project: 'dict[_EDAAny, _EDAAny]',dest: '_EDAAny') -> 'dict[str, _EDAAny]':
    from ..workflow031 import seal
    require(type(project) is dict and set(project)=={'circuit','analyses'},'Nonlinear circuit project schema')
    c=Circuit(project['circuit']);analyses=project['analyses']
    require(type(analyses) is list and 1<=len(analyses)<=20,'Analysis count')
    outputs=[];names=set()
    for a in analyses:
        require(type(a) is dict and set(a)=={'name','kind','parameters'},'Analysis schema')
        name,kind,p=a['name'],a['kind'],a['parameters']
        from .mna import valid
        require(valid(name) and name not in names and kind in ('dc','ac','transient') and type(p) is dict,'Invalid analysis')
        names.add(name)
        keys={'dc':{'initial_node_voltages'},'ac':{'initial_node_voltages','frequencies_hz'},'transient':{'initial_node_voltages','duration_s','dt_s','adaptive','rtol','atol_v','atol_a','max_steps'}}[kind]
        mandatory={'dc':set(),'ac':{'frequencies_hz'},'transient':{'duration_s','dt_s'}}[kind]
        require(mandatory<=set(p)<=keys,'Analysis control schema')
        r=c.dc(**p)[2] if kind=='dc' else getattr(c,kind)(**p)
        outputs.append((name,kind,r))
    d=Path(dest);d.mkdir()
    (d/'project.json').write_text(json.dumps(project,indent=2,allow_nan=False))
    (d/'results.json').write_text(json.dumps({name:r for name,_,r in outputs},allow_nan=False))
    summary=[]
    for name,kind,r in outputs:
        file=d/f'{name}.csv'
        with file.open('w',newline='') as fp:
            w=csv.writer(fp)
            if kind=='ac':
                w.writerow(['frequency_hz']+[f'{n}_{k}' for n in c.nodes for k in ('real_v','imag_v','magnitude_v','phase_deg')]+['relative_residual'])
                for row in r['rows']:w.writerow([row['frequency_hz']]+[row['node_voltages'][n][k] for n in c.nodes for k in ('real_v','imag_v','magnitude_v','phase_deg')]+[row['relative_residual']])
            else:
                w.writerow(['time_s']+[f'{n}_v' for n in c.nodes]+[f'{b}_a' for b in c.branch])
                for row in r.get('rows',[r]):w.writerow([row.get('time_s',0.)]+[row['node_voltages_v'][n] for n in c.nodes]+[row['branch_currents_a'][b] for b in c.branch])
        summary.append({'name':name,'kind':kind,'status':r['status'],'rows':len(r.get('rows',[r])),'artifact':file.name})
    seal(d)
    return {'analyses':summary,'nodes':c.nodes,'device_count':len(c.devices),'scope':'Reduced 18-family charge-based MNA; numerical convergence is not foundry or external SPICE certification.'}
