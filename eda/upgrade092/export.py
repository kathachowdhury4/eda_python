"""VTK rectilinear grid with cell-centered coordinates and binary cell data.
The physical domain boundaries are recovered from uniform cell centers.
"""
from typing import Any as _EDAAny
import base64,struct,xml.etree.ElementTree as ET
import numpy as np
from ..spec import require

def _array(parent: '_EDAAny',name: '_EDAAny',values: '_EDAAny',kind: 'str'='Float64') -> None:
    a=np.asarray(values,dtype={'Float64':'<f8','Int16':'<i2','UInt8':'u1'}[kind])
    payload=a.tobytes(order='C')
    el=ET.SubElement(parent,'DataArray',type=kind,Name=name,format='binary')
    el.text=base64.b64encode(struct.pack('<Q',len(payload))+payload).decode('ascii')

def vtk_cell_data(frame: '_EDAAny') -> '_EDAAny':
    with np.load(frame,allow_pickle=False) as f:
        axes=[f['axis_'+name] for name in 'xyz'];shape=tuple(len(a) for a in axes)
        edge=[]
        for a in axes:
            require(len(a)>=2 and np.isfinite(a).all(),"Finite axes")
            d=np.diff(a);require(d[0]>0 and np.allclose(d,d[0],rtol=1e-10,atol=0),"Uniform cell axis")
            edge.append(np.r_[a-d[0]/2,a[-1]+d[0]/2])
        extent=' '.join(f'0 {n}' for n in shape)
        root=ET.Element('VTKFile',type='RectilinearGrid',version='1.0',byte_order='LittleEndian',header_type='UInt64')
        grid=ET.SubElement(root,'RectilinearGrid',WholeExtent=extent);piece=ET.SubElement(grid,'Piece',Extent=extent)
        data=ET.SubElement(piece,'CellData')
        for name in f.files:
            if name.startswith('axis_'):continue
            a=f[name];require(a.shape==shape and np.isfinite(a).all(),"Finite field shape")
            _array(data,name,a.transpose(2,1,0),kind='Int16' if name=='material_id' else 'UInt8' if name=='active' else 'Float64')
        coords=ET.SubElement(piece,'Coordinates')
        for n,a in zip('xyz',edge):_array(coords,n+'_m',a)
        return ET.tostring(root,encoding='utf-8',xml_declaration=True)
