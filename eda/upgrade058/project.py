"""3D Yee project and standard VTK image-data export."""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import json
from pathlib import Path
import numpy as np
from ..spec import require
from .yee import solve,plane_wave
from .reference import wave_reference
@_eda_instrument("upgrade058.project.execute")
def execute(project: '_EDAAny',dest: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    from ..workflow031 import seal
    require(isinstance(project,dict) and set(project)=={'mode','parameters'} and project['mode'] in ('plane_wave','custom_periodic','split_pml'),'Maxwell project mode')
    p=project['parameters']
    if project['mode']=='plane_wave':
        r=plane_wave(**p);r['reference']=wave_reference(p,r);require(r['reference']['passed'],'Independent Maxwell reference failed')
    elif project['mode']=='split_pml':
        from ..upgrade060.pml import solve as absorbing
        r=absorbing(**p);r['reference']=dict(passed=None,scope='custom split-PML input, bounded stability only; see separate benchmark evidence')
        r['relative_energy_balance']=None
    else:r=solve(**p);r['reference']=dict(passed=None,scope='custom input, conservation checks only')
    d=Path(dest);d.mkdir();(d/'simulation.json').write_text(json.dumps(r,allow_nan=False));(d/'project.json').write_text(json.dumps(project,allow_nan=False))
    # Interpolate staggered electric and magnetic fields to common cell centres.
    E=np.array(r['electric_v_m']);H=np.array(r['magnetic_a_m']);ec=[];hc=[]
    for i in range(3):
        x=E[i]
        for j in range(3):
            if j!=i:x=(x+np.roll(x,-1,axis=j))/2
        ec.append(x);hc.append((H[i]+np.roll(H[i],-1,axis=i))/2)
    E=np.moveaxis(np.array(ec),0,-1);H=np.moveaxis(np.array(hc),0,-1);nx,ny,nz=r['shape'];dx,dy,dz=r['spacing_m'];extent=f'0 {nx} 0 {ny} 0 {nz}'
    def vals(a: '_EDAAny') -> '_EDAAny':return ' '.join(format(float(x),'.9g') for x in a.transpose(2,1,0,3).ravel())
    xml=f'<?xml version="1.0"?>\n<VTKFile type="ImageData" version="0.1" byte_order="LittleEndian"><ImageData WholeExtent="{extent}" Origin="0 0 0" Spacing="{dx} {dy} {dz}"><Piece Extent="{extent}"><CellData Vectors="Electric_V_m"><DataArray type="Float64" Name="Electric_V_m" NumberOfComponents="3" format="ascii">{vals(E)}</DataArray><DataArray type="Float64" Name="Magnetic_A_m_staggered_time" NumberOfComponents="3" format="ascii">{vals(H)}</DataArray></CellData></Piece></ImageData></VTKFile>'
    (d/'fields.vti').write_text(xml)
    from ..structured_viewer064 import html
    (d/'viewer.html').write_text(html(r['shape'],r['spacing_m'],{'Electric field magnitude (V/m)':E,'Magnetic field magnitude (A/m)':H},title='Computed 3D Maxwell field'))
    seal(d);return dict(shape=r['shape'],dt_s=r['dt_s'],steps=r['steps'],energy_balance=r['relative_energy_balance'],reference=r['reference'],field_file='fields.vti',scope=r['scope'])
