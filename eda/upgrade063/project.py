from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import json
from pathlib import Path
import numpy as np
from ..spec import require
from .poisson_boltzmann import solve,manufactured
@_eda_instrument("upgrade063.project.execute")
def execute(project: '_EDAAny',dest: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    from ..workflow031 import seal
    require(set(project)=={'mode','parameters'} and project['mode'] in ('manufactured','custom'),'TCAD project mode')
    p=project['parameters']
    if project['mode']=='manufactured':
        spec,ref=manufactured(**p);o=solve(**spec);err=float(np.linalg.norm(np.array(o['potential_v'])-ref)/max(np.linalg.norm(ref-p.get('offset',.1)*o['thermal_voltage_v']),1e-30));require(err<=.05,'Manufactured solution grade');o['reference']=dict(passed=True,grade=100*(1-err),potential_relative_l2=err)
    else:o=solve(**p);o['reference']=dict(passed=None,scope='custom case; nonlinear and Gauss checks only')
    d=Path(dest);d.mkdir();(d/'results.json').write_text(json.dumps(o,allow_nan=False));(d/'project.json').write_text(json.dumps(project,allow_nan=False))
    nx,ny,nz=o['shape'];dx,dy,dz=o['spacing_m'];extent=f'0 {nx} 0 {ny} 0 {nz}'
    arrays=[]
    for key in ('potential_v','electron_density_m3','hole_density_m3','charge_density_c_m3','electric_field_v_m'):
        a=np.array(o[key]);a=a.transpose(2,1,0,3) if a.ndim==4 else a.transpose(2,1,0);ncomp=3 if a.ndim==4 else 1;vals=' '.join(format(float(x),'.10g') for x in a.ravel());arrays.append(f'<DataArray type="Float64" Name="{key}" NumberOfComponents="{ncomp}" format="ascii">{vals}</DataArray>')
    (d/'device_fields.vti').write_text(f'<?xml version="1.0"?><VTKFile type="ImageData" version="0.1" byte_order="LittleEndian"><ImageData WholeExtent="{extent}" Origin="0 0 0" Spacing="{dx} {dy} {dz}"><Piece Extent="{extent}"><CellData>{"".join(arrays)}</CellData></Piece></ImageData></VTKFile>')
    from ..structured_viewer064 import html
    (d/'viewer.html').write_text(html(o['shape'],o['spacing_m'],{'Potential (V)':o['potential_v'],'Electron density (m⁻³)':o['electron_density_m3'],'Hole density (m⁻³)':o['hole_density_m3'],'Charge density (C/m³)':o['charge_density_c_m3'],'Electric field magnitude (V/m)':o['electric_field_v_m']},title='Computed 3D semiconductor equilibrium'))
    seal(d)
    return dict(cell_dofs=o['cell_dofs'],newton_iterations=o['newton_iterations'],gauss_relative_error=o['gauss_relative_error'],reference=o['reference'],scope=o['scope'])
