"""Sealed scattering workflow with touchstone-like calibrated S-parameters, VTK and 3D field preview."""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import json,pathlib,csv
import numpy as np
from ..spec import require
from .scatter import solve
from .reference import transfer_matrix,grade_report
def stack(spec: 'dict[_EDAAny, _EDAAny]') -> 'tuple[_EDAAny, ...]':
    require(type(spec) is dict and set(spec)=={'shape','spacing_m','layers','start_plane','controls'},'Scattering stack schema')
    shape=tuple(spec['shape']);h=spec['spacing_m'];require(len(shape)==3 and len(h)==3 and all(type(n) is int and n>=4 for n in shape),'Stack grid')
    controls=dict(spec['controls']);er0=controls.get('background_er',1.);mr0=controls.get('background_mr',1.)
    er=np.full(shape,er0,dtype=float);mr=np.full(shape,mr0,dtype=float);sig=np.zeros(shape);start=spec['start_plane'];require(type(start) is int,'Stack start plane')
    reference=[]
    for layer in spec['layers']:
        require(type(layer) is dict and set(layer)=={'cells','epsilon_r','mu_r','conductivity_s_m'} and type(layer['cells']) is int and layer['cells']>=1,'Layer cells')
        stop=start+layer['cells'];require(0<=start<stop<=shape[2],'Layer bounds')
        er[:,:,start:stop]=layer['epsilon_r'];mr[:,:,start:stop]=layer['mu_r'];sig[:,:,start:stop]=layer['conductivity_s_m']
        reference.append({**{k:v for k,v in layer.items() if k!='cells'},'thickness_m':layer['cells']*h[2]})
        start=stop
    return dict(shape=list(shape),spacing_m=h,epsilon_r=er,mu_r=mr,conductivity_s_m=sig,**controls),reference
@_eda_instrument("upgrade069.project.execute")
def execute(project: 'dict[_EDAAny, _EDAAny]',dest: '_EDAAny') -> 'dict[str, _EDAAny]':
    from ..workflow031 import seal
    from ..structured_viewer064 import html
    require(type(project) is dict and set(project)=={'mode','parameters'} and project['mode'] in ('stack_reference','custom'),'Scattering project schema')
    if project['mode']=='stack_reference':
        spec,layers=stack(project['parameters']);result=solve(**spec)
        reference=transfer_matrix(result['frequencies_hz'],layers,spec.get('background_er',1.),spec.get('background_mr',1.))
        result['reference']=grade_report(result,reference)
        require(result['reference']['minimum_grade']>=95,'Scattering stack benchmark below 95; refine spatial/time discretization')
    else:
        result=solve(**project['parameters']);result['reference']={'minimum_grade':None,'scope':'custom geometry; no independent scattering reference'}
    d=pathlib.Path(dest);d.mkdir();(d/'project.json').write_text(json.dumps(project,indent=2,allow_nan=False));(d/'results.json').write_text(json.dumps(result,allow_nan=False))
    # Two measured complex channels; intentionally CSV rather than a fabricated complete 2-port Touchstone.
    with (d/'calibrated_scattering.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['frequency_hz','s11_real','s11_imag','s21_real','s21_imag','reflection_power','transmission_power','unaccounted_power'])
        keys=['frequencies_hz','s11_real','s11_imag','s21_real','s21_imag','reflection_power','transmission_power','unaccounted_power']
        w.writerows(zip(*(result[k] for k in keys)))
    fields={'Final electric magnitude (V/m)':np.linalg.norm(np.asarray(result['electric_v_m']),axis=0),'Final magnetic magnitude (A/m)':np.linalg.norm(np.asarray(result['magnetic_a_m']),axis=0)}
    for frame in result['frames'][:12]:fields[f'E magnitude at step {frame["step"]} (V/m)']=frame['electric_norm_v_m']
    (d/'viewer.html').write_text(html(result['shape'],result['spacing_m'],fields,title='Driven 3D Maxwell scattering fields'))
    nx,ny,nz=result['shape'];dx,dy,dz=result['spacing_m'];extent=f'0 {nx} 0 {ny} 0 {nz}';arrays=[]
    for name,value in [('electric_v_m',result['electric_v_m']),('magnetic_a_m',result['magnetic_a_m'])]:
        a=np.asarray(value).transpose(3,2,1,0);arrays.append(f'<DataArray type="Float64" Name="{name}" NumberOfComponents="3" format="ascii">'+' '.join(format(float(x),'.12g') for x in a.ravel())+'</DataArray>')
    (d/'fields.vti').write_text(f'<?xml version="1.0"?><VTKFile type="ImageData" version="0.1" byte_order="LittleEndian"><ImageData WholeExtent="{extent}" Origin="0 0 0" Spacing="{dx} {dy} {dz}"><Piece Extent="{extent}"><CellData>{"".join(arrays)}</CellData></Piece></ImageData></VTKFile>')
    seal(d);return {'reference':result['reference'],'frequencies_hz':result['frequencies_hz'],'late_signal_peak_fraction':result['late_signal_peak_fraction'],'scope':result['scope']}
