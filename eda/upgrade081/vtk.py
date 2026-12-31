"""VTK XML export without geometric interpolation of solver samples."""
from typing import Any as _EDAAny
from pathlib import Path
import numpy as np
from xml.sax.saxutils import escape

def numbers(a: '_EDAAny') -> '_EDAAny':
    a=np.asarray(a)
    if a.dtype.kind in "iub":return " ".join(str(int(v)) for v in a.ravel())
    # Inactive CFD sample values are NaN; the active mask accompanies them.
    return " ".join(format(float(v),".16g") for v in a.ravel())
def arr(name: '_EDAAny',a: '_EDAAny',components: 'int'=1,typ: 'str'="Float64") -> 'str':
    return f'<DataArray type="{typ}" Name="{escape(name)}" NumberOfComponents="{components}" format="ascii">{numbers(a)}</DataArray>'

def export(frame: '_EDAAny',geometry: '_EDAAny'=None) -> 'tuple[_EDAAny, ...]':
    with np.load(frame,allow_pickle=False) as f:
        if geometry:
            with np.load(geometry,allow_pickle=False) as g:
                nodes=g["nodes_m"];tets=g["tets"]
                fields=[arr(k,f[k]) for k in f.files if k!="cell_centres_m"]
                text=f'<VTKFile type="UnstructuredGrid" version="0.1" byte_order="LittleEndian"><UnstructuredGrid><Piece NumberOfPoints="{len(nodes)}" NumberOfCells="{len(tets)}"><Points>{arr("coordinates_m",nodes,3)}</Points><Cells>{arr("connectivity",tets,typ="Int64")}{arr("offsets",np.arange(1,len(tets)+1)*4,typ="Int64")}{arr("types",np.full(len(tets),10),typ="UInt8")}</Cells><CellData>{"".join(fields)}</CellData></Piece></UnstructuredGrid></VTKFile>'
                return ".vtu",text.encode()
        if "material_id" in f.files:
            from ..upgrade092.export import vtk_cell_data
            return ".vtr",vtk_cell_data(frame)
        axes=[f[k] for k in ("axis_x","axis_y","axis_z")];extent=" ".join(f"0 {len(a)-1}" for a in axes)
        fields=[arr(k,f[k].transpose(2,1,0),typ="UInt8" if k=="active" else "Float64") for k in f.files if not k.startswith("axis_")]
        text=f'<VTKFile type="RectilinearGrid" version="0.1" byte_order="LittleEndian"><RectilinearGrid WholeExtent="{extent}"><Piece Extent="{extent}"><PointData>{"".join(fields)}</PointData><Coordinates>{"".join(arr(k,a) for k,a in zip(("x_m","y_m","z_m"),axes))}</Coordinates></Piece></RectilinearGrid></VTKFile>'
        return ".vtr",text.encode()
