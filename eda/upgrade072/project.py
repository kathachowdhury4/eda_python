"""Immutable hierarchical circuit netlist workflow."""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import csv,json
from pathlib import Path
from .netlist import parse
from .analysis import run_analyses
from ..upgrade070.mna import require

@_eda_instrument("upgrade072.project.execute")
def execute(project: 'dict[_EDAAny, _EDAAny]',dest: '_EDAAny') -> 'dict[str, _EDAAny]':
    from ..workflow031 import seal
    require(type(project) is dict and {'netlist'}<=set(project)<={'netlist','initial_node_voltages','temperature_k'},'SPICE-like project schema')
    p=parse(project['netlist']);r=run_analyses(p,project.get('initial_node_voltages'),project.get('temperature_k',300.))
    d=Path(dest);d.mkdir()
    (d/'netlist.cir').write_text(project['netlist']);(d/'elaborated.json').write_text(json.dumps(p,indent=2,allow_nan=False));(d/'results.json').write_text(json.dumps(r,allow_nan=False));summ=[]
    for a in p['analyses']:
        name=a['name'];value=r[name];rows=value.get('rows',[value]);kind=a['kind']
        with (d/f'{name}.csv').open('w',newline='') as f:
            w=csv.writer(f)
            if kind=='noise':
                w.writerow(['frequency_hz','output_noise_psd_v2_hz','input_referred_noise_psd','input_gain_magnitude'])
                for row in rows:w.writerow([row[k] for k in ('frequency_hz','output_noise_psd_v2_hz','input_referred_noise_psd','input_gain_magnitude')])
            elif kind=='ac':
                nodes=sorted(rows[0]['node_voltages']);w.writerow(['frequency_hz']+[f'{n}_{k}' for n in nodes for k in ('real_v','imag_v','magnitude_v','phase_deg')])
                for row in rows:w.writerow([row['frequency_hz']]+[row['node_voltages'][n][k] for n in nodes for k in ('real_v','imag_v','magnitude_v','phase_deg')])
            else:
                nodes=sorted(rows[0]['node_voltages_v']);branches=sorted(rows[0]['branch_currents_a']);w.writerow(['abscissa']+[f'{n}_v' for n in nodes]+[f'{b}_a' for b in branches])
                for row in rows:w.writerow([row.get('time_s',row.get('sweep_value',0.))]+[row['node_voltages_v'][n] for n in nodes]+[row['branch_currents_a'][k] for k in branches])
        summ.append({'name':name,'kind':kind,'status':value['status'],'rows':len(rows)})
    seal(d)
    return {'analyses':summ,'linear_elements':len(p['circuit']['elements']),'compact_devices':len(p['circuit']['devices']),'subcircuits':p['hierarchy'],'scope':'Bounded original SPICE-like subset with hierarchy, parameters, controlled sources, DC/AC/transient/sweep/thermal resistor noise; no general SPICE compatibility or proprietary device decks.'}
