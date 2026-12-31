"""Sealed capacitance extraction workflow with matrix and 3D potential export."""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import csv,json
from pathlib import Path
import numpy as np
from .capacitance import extract,require
from .geometry import compile_geometry,plate_stack
from .reference import stack_reference,grade

@_eda_instrument("upgrade071.project.execute")
def execute(project: 'dict[_EDAAny, _EDAAny]',dest: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    from ..workflow031 import seal
    from ..structured_viewer064 import html
    require(type(project) is dict and set(project)=={'mode','parameters'} and project['mode'] in ('custom','plate_stack'),'Capacitance extraction project schema')
    p=project['parameters']
    if project['mode']=='plate_stack':
        require(type(p) is dict and set(p)=={'shape','spacing','layers','electrodes'},'Layered plate project schema')
        spec=plate_stack(**p)
    else:spec=p
    labels,eps=compile_geometry(spec)
    result=extract(labels,eps,spec['spacing_m'],spec['ground_label'],boundary=spec['boundary'],voltages_v=spec['voltages_v'])
    reference=grade(result,stack_reference(**p)) if project['mode']=='plate_stack' else {'minimum_grade':None,'scope':'Custom geometry has no independent reference'}
    require(reference['minimum_grade'] is None or reference['minimum_grade']>=95,'Capacitance reference below grade 95')
    result['reference']=reference
    d=Path(dest);d.mkdir();(d/'project.json').write_text(json.dumps(project,indent=2,allow_nan=False));(d/'results.json').write_text(json.dumps(result,allow_nan=False))
    with (d/'maxwell_capacitance.csv').open('w',newline='') as fp:
        w=csv.writer(fp);w.writerow(['electrode']+result['electrode_order'])
        w.writerows([k]+row for k,row in zip(result['electrode_order'],result['maxwell_matrix_f']))
    fields={'Potential (V)':result['potential_v'],'Electric magnitude (V/m)':np.linalg.norm(result['electric_v_m'],axis=0),'Electrode label':labels,'Relative permittivity':eps}
    (d/'viewer.html').write_text(html(result['shape'],result['spacing_m'],fields,title='3D electrostatic parasitic extraction'))
    nx,ny,nz=result['shape'];dx,dy,dz=result['spacing_m'];extent=f'0 {nx} 0 {ny} 0 {nz}';arrays=[]
    for name,arr in [('potential_v',result['potential_v']),('electrode_label',labels),('relative_permittivity',eps)]:
        a=np.asarray(arr).transpose(2,1,0);arrays.append(f'<DataArray type="Float64" Name="{name}" format="ascii">'+' '.join(format(float(x),'.12g') for x in a.ravel())+'</DataArray>')
    (d/'fields.vti').write_text(f'<?xml version="1.0"?><VTKFile type="ImageData" version="0.1" byte_order="LittleEndian"><ImageData WholeExtent="{extent}" Origin="0 0 0" Spacing="{dx} {dy} {dz}"><Piece Extent="{extent}"><CellData>{"".join(arrays)}</CellData></Piece></ImageData></VTKFile>')
    seal(d);return {k:result[k] for k in ('status','reference','electrode_order','maxwell_matrix_f','ground_reduced_capacitance_f','energy_j','reciprocity_error','charge_conservation_error','dielectric_unknowns','scope')}
