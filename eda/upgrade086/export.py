"""3D nodal and cell fields to VTK UnstructuredGrid, for existing 3D workflow."""
from typing import Any as _EDAAny
import numpy as np
from ..spec import require
from ..upgrade081.vtk import arr
from .fem import Tetra
def vtk(nodes: '_EDAAny',tets: '_EDAAny',point_fields: '_EDAAny',cell_fields: '_EDAAny') -> 'str':
    m=Tetra(nodes,tets)
    def blocks(fields: 'dict[_EDAAny, _EDAAny]',length: '_EDAAny') -> '_EDAAny':
        require(type(fields) is dict and len(fields)<=32,"Field limit");out=[]
        for name,data in fields.items():
            require(isinstance(name,str) and name.isidentifier(),"Field name")
            a=np.asarray(data,float)
            require(a.ndim in (1,2) and a.shape[0]==length and (a.ndim==1 or a.shape[1] in (2,3,6,9)) and np.isfinite(a).all(),"Field size")
            out.append(arr(name,a,1 if a.ndim==1 else a.shape[1]))
        return ''.join(out)
    return ('<VTKFile type="UnstructuredGrid" version="0.1" byte_order="LittleEndian"><UnstructuredGrid>'
            f'<Piece NumberOfPoints="{m.n}" NumberOfCells="{len(m.t)}"><Points>{arr("coordinates",m.x,3)}</Points><Cells>'
            f'{arr("connectivity",m.t,typ="Int64")}{arr("offsets",np.arange(1,len(m.t)+1)*4,typ="Int64")}{arr("types",np.full(len(m.t),10),typ="UInt8")}'
            f'</Cells><PointData>{blocks(point_fields,m.n)}</PointData><CellData>{blocks(cell_fields,len(m.t))}</CellData></Piece></UnstructuredGrid></VTKFile>')
