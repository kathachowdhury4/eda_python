"""Local CAD-to-curved-FEM-to-VTK pipeline with material and interface data."""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import base64,hashlib,json,struct
from pathlib import Path
import xml.etree.ElementTree as ET
import numpy as np
from ..spec import require
from ..artifacts import staged_directory,LocalArtifactStore,digest
from ..observability import instrument
from .mesh import csg_mesh
from .fem import solve,select_dirichlet

@_eda_instrument("upgrade093.workflow.calculate")
def calculate(mesh: '_EDAAny',conductivity: '_EDAAny',source: '_EDAAny',boundary: '_EDAAny',reaction: 'float'=0.,tolerance: 'float'=1e-9) -> '_EDAAny':
    fixed,values=select_dirichlet(mesh['nodes'],mesh['tets'],mesh['reference_nodes'],mesh['boundary'],boundary)
    return solve(mesh['nodes'],mesh['tets'],mesh['reference_nodes'],mesh['materials'],conductivity,source,fixed.tolist(),values.tolist(),reaction,tolerance)

def _arr(parent: '_EDAAny',name: '_EDAAny',a: '_EDAAny',typ: '_EDAAny',components: 'int'=1) -> None:
    dt={'Float64':'<f8','Int64':'<i8','Int32':'<i4','UInt8':'u1'}[typ];data=np.asarray(a,dtype=dt).tobytes(order='C')
    el=ET.SubElement(parent,'DataArray',type=typ,Name=name,NumberOfComponents=str(components),format='binary')
    el.text=base64.b64encode(struct.pack('<Q',len(data))+data).decode()

def vtk(mesh: '_EDAAny',solution: '_EDAAny') -> '_EDAAny':
    x=np.asarray(mesh['nodes']);t=np.asarray(mesh['tets']);ref=np.asarray(mesh['reference_nodes']);order=t.shape[1]
    if order==10:
        mapping=list(range(4))
        for a,b in ((0,1),(1,2),(2,0),(0,3),(1,3),(2,3)):
            d=np.linalg.norm(ref-(ref[a]+ref[b])/2,axis=1);j=int(d.argmin());require(j>=4 and d[j]<1e-10,"VTK quadratic ordering");mapping.append(j)
        t=t[:,mapping]
    root=ET.Element('VTKFile',type='UnstructuredGrid',version='1.0',byte_order='LittleEndian',header_type='UInt64')
    grid=ET.SubElement(root,'UnstructuredGrid');p=ET.SubElement(grid,'Piece',NumberOfPoints=str(len(x)),NumberOfCells=str(len(t)))
    pts=ET.SubElement(p,'Points');_arr(pts,'coordinates_m',x,'Float64',3)
    cells=ET.SubElement(p,'Cells');_arr(cells,'connectivity',t,'Int64');_arr(cells,'offsets',np.arange(1,len(t)+1)*order,'Int64');_arr(cells,'types',np.full(len(t),10 if order==4 else 24),'UInt8')
    cell=ET.SubElement(p,'CellData');_arr(cell,'material_id',mesh['materials'],'Int32')
    point=ET.SubElement(p,'PointData');_arr(point,'solution',solution['field'],'Float64')
    return ET.tostring(root,encoding='utf-8',xml_declaration=True)

@instrument("conformal_workflow")
def run(doc: 'dict[_EDAAny, _EDAAny]',destination: '_EDAAny',*,mesher: '_EDAAny'=csg_mesh,calculator: '_EDAAny'=calculate) -> 'dict[_EDAAny, _EDAAny]':
    require(type(doc) is dict and set(doc)=={'geometry','physics'},"Conformal project")
    with staged_directory(destination) as root:
        store=LocalArtifactStore(root)
        mesh=mesher(**doc['geometry']);solution=calculator(mesh,**doc['physics'])
        store.write_json('project.json',doc)
        np.savez_compressed(root/'mesh.npz',**{k:np.asarray(mesh[k]) for k in ('nodes','tets','reference_nodes','materials','boundary','interfaces','interface_materials')})
        np.savez_compressed(root/'solution.npz',field=np.asarray(solution['field']))
        store.write_bytes('solution.vtu',vtk(mesh,solution))
        report=dict(mesh=mesh['metrics'],physics={k:v for k,v in solution.items() if k!='field'})
        store.write_json('report.json',report)
        hashes={f.name:digest(f) for f in root.iterdir() if f.is_file()}
        store.write_json('manifest.json',hashes)
    return report
