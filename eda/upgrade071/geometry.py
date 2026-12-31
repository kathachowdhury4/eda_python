"""Validated axis-aligned voxel geometry and multilayer dielectric stack."""
from typing import Any as _EDAAny
import numpy as np
from .capacitance import require,number

def compile_geometry(spec: 'dict[_EDAAny, _EDAAny]') -> 'tuple[_EDAAny, ...]':
    require(type(spec) is dict and set(spec)=={'shape','spacing_m','background_er','dielectric_boxes','electrode_boxes','ground_label','boundary','voltages_v'},'Voxel project schema')
    shape=spec['shape'];require(type(shape) is list and len(shape)==3 and all(type(n) is int and 3<=n<=160 for n in shape) and np.prod(shape)<=150000,'Voxel geometry budget')
    er=spec['background_er'];require(number(er) and .1<=er<=1e5,'Background permittivity')
    material=np.full(shape,er,dtype=float);labels=np.zeros(shape,dtype=np.int16)
    def box(b: 'dict[_EDAAny, _EDAAny]',field: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        require(type(b) is dict and set(b)=={'lower','upper',field},'Box schema')
        lo,hi=b['lower'],b['upper'];require(type(lo) is list and type(hi) is list and len(lo)==len(hi)==3 and all(type(a) is int and type(z) is int and 0<=a<z<=n for a,z,n in zip(lo,hi,shape)),'Box bounds')
        return tuple(slice(a,z) for a,z in zip(lo,hi)),b[field]
    require(type(spec['dielectric_boxes']) is list and len(spec['dielectric_boxes'])<=512,'Dielectric box budget')
    for b in spec['dielectric_boxes']:
        sl,v=box(b,'epsilon_r');require(number(v) and .1<=v<=1e5,'Dielectric box material');material[sl]=v
    require(type(spec['electrode_boxes']) is list and 2<=len(spec['electrode_boxes'])<=512,'Electrode box budget')
    for b in spec['electrode_boxes']:
        sl,v=box(b,'label');require(type(v) is int and 1<=v<=32 and np.all((labels[sl]==0)|(labels[sl]==v)),'Electrode overlap or label');labels[sl]=v
    return labels,material

def plate_stack(shape: 'list[_EDAAny]',spacing: 'list[_EDAAny]',layers: 'list[_EDAAny]',electrodes: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    """Construct full-cross-section electrodes and dielectric slabs.
    Each layer is [number of cells, permittivity]; electrodes list contains
    [z index, electrode label]. Analytical reference uses actual face spacing.
    """
    require(type(shape) is list and len(shape)==3 and all(type(n) is int and 3<=n<=160 for n in shape) and np.prod(shape)<=150000,'Stack shape')
    require(type(spacing) is list and len(spacing)==3 and all(number(x) and x>0 for x in spacing),'Stack spacing')
    require(type(layers) is list and 1<=len(layers)<=160 and all(type(x) is list and len(x)==2 and type(x[0]) is int and x[0]>0 and number(x[1]) and .1<=x[1]<=1e5 for x in layers),'Layer specification')
    nx,ny,nz=shape
    require(type(electrodes) is list and 2<=len(electrodes)<=12 and all(type(x) is list and len(x)==2 and type(x[0]) is int and 0<=x[0]<nz and type(x[1]) is int and 1<=x[1]<=32 for x in electrodes),'Electrode specification')
    require(len({x[1] for x in electrodes})==len(electrodes) and all(b[0]>=a[0]+2 for a,b in zip(electrodes,electrodes[1:])), 'Sorted, unique separated electrodes required')
    db=[];z=0
    for count,er in layers:
        db.append({'lower':[0,0,z],'upper':[nx,ny,z+count],'epsilon_r':er});z+=count
    require(z==nz,'Stack thickness mismatch')
    boxes=[{'lower':[0,0,k],'upper':[nx,ny,k+1],'label':label} for k,label in electrodes]
    from .capacitance import FACES
    return {'shape':shape,'spacing_m':spacing,'background_er':1.,'dielectric_boxes':db,'electrode_boxes':boxes,'ground_label':electrodes[0][1],'boundary':{k:'insulated' for k in FACES},'voltages_v':None}
