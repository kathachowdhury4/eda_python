"""Sealed open-region Maxwell field and radiation-probe workflow."""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import csv,json
from pathlib import Path
import numpy as np
from .open_maxwell import solve
from .reference import grade
from ..spec import require

@_eda_instrument("upgrade073.project.execute")
def execute(project: 'dict[_EDAAny, _EDAAny]',dest: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    from ..workflow031 import seal
    from ..structured_viewer064 import html
    require(type(project) is dict and set(project)=={'mode','parameters','anchor_probe'} and project['mode'] in ('homogeneous_reference','custom'),'Open Maxwell project contract')
    p=project['parameters'];result=solve(**p)
    if project['mode']=='homogeneous_reference':
        er=p.get('background_er',1.);mr=p.get('background_mr',1.)
        require(np.all(np.asarray(p.get('epsilon_r',1.))==er) and np.all(np.asarray(p.get('mu_r',1.))==mr) and np.all(np.asarray(p.get('conductivity_s_m',0.))==0),'Homogeneous benchmark must not contain scatterers')
        require(project['anchor_probe'] in result['probe_transfer'],'Reference probe')
        ref=grade(result,project['anchor_probe'],er,mr)
        require(ref['minimum_grade']>=95,'Open Maxwell dipole reference grade below 95')
        require(max(result['late_probe_fraction'].values())<=.01,'Open Maxwell pulse insufficiently decayed')
    else:ref={'minimum_grade':None,'scope':'Custom geometry; no independent radiation reference'}
    result['reference']=ref;d=Path(dest);d.mkdir();(d/'project.json').write_text(json.dumps(project,indent=2,allow_nan=False));(d/'results.json').write_text(json.dumps(result,allow_nan=False))
    with (d/'probe_spectrum.csv').open('w',newline='') as fp:
        w=csv.writer(fp);names=list(result['probe_transfer']);w.writerow(['frequency_hz']+[f'{n}_{k}' for n in names for k in ('real','imag','magnitude')])
        for i,f in enumerate(result['frequencies_hz']):w.writerow([f]+[result['probe_transfer'][n][i][k] for n in names for k in ('real','imag','magnitude')])
    with (d/'probe_waveforms.csv').open('w',newline='') as fp:
        w=csv.writer(fp);names=list(result['probe_trace_v_m']);w.writerow(['time_s']+names)
        for i,t in enumerate(result['time_s']):w.writerow([t]+[result['probe_trace_v_m'][n][i] for n in names])
    fields={'Electric magnitude (V/m)':np.linalg.norm(result['electric_v_m'],axis=0),'Magnetic magnitude (A/m)':np.linalg.norm(result['magnetic_a_m'],axis=0)}
    for frame in result['frames'][:6]:fields[f'E magnitude step {frame["step"]}']=frame['electric_norm_v_m']
    (d/'viewer.html').write_text(html(result['shape'],result['spacing_m'],fields,title='Open-region 3D electromagnetic radiation'))
    nx,ny,nz=result['shape'];dx,dy,dz=result['spacing_m'];extent=f'0 {nx} 0 {ny} 0 {nz}';arr=[]
    for name in ('electric_v_m','magnetic_a_m'):
        a=np.asarray(result[name]).transpose(3,2,1,0);arr.append(f'<DataArray type="Float64" Name="{name}" NumberOfComponents="3" format="ascii">'+' '.join(format(float(x),'.12g') for x in a.ravel())+'</DataArray>')
    (d/'fields.vti').write_text(f'<?xml version="1.0"?><VTKFile type="ImageData" version="0.1" byte_order="LittleEndian"><ImageData WholeExtent="{extent}" Origin="0 0 0" Spacing="{dx} {dy} {dz}"><Piece Extent="{extent}"><CellData>{"".join(arr)}</CellData></Piece></ImageData></VTKFile>')
    seal(d);return {k:result[k] for k in ('status','shape','reference','frequencies_hz','late_probe_fraction','late_energy_fraction','scope')}
