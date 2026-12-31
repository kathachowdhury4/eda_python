"""Full-field isosurfaces and structured 3D texture data. VTK is optional."""
from typing import Any as _EDAAny
import json
import numpy as np
from ..spec import require

def grid(frame: '_EDAAny',geometry: '_EDAAny',field: '_EDAAny') -> '_EDAAny':
    import vtk
    from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray
    with np.load(frame,allow_pickle=False) as f:
        require(field in f.files and not field.startswith("axis_") and field not in ("active","cell_centres_m"),"Field unavailable")
        values=f[field]
        if geometry:
            with np.load(geometry,allow_pickle=False) as g:nodes=g["nodes_m"];tets=g["tets"]
            points=vtk.vtkPoints();points.SetData(numpy_to_vtk(nodes,deep=True));cells=vtk.vtkCellArray()
            cells.SetCells(len(tets),numpy_to_vtkIdTypeArray(np.column_stack([np.full(len(tets),4),tets]).astype(np.int64).ravel(),deep=True))
            data=vtk.vtkUnstructuredGrid();data.SetPoints(points);data.SetCells(vtk.VTK_TETRA,cells)
            arr=numpy_to_vtk(values,deep=True);arr.SetName("value");data.GetCellData().SetScalars(arr)
            conversion=vtk.vtkCellDataToPointData();conversion.SetInputData(data);conversion.Update();data=conversion.GetOutput()
        else:
            axes=[f[k] for k in ("axis_x","axis_y","axis_z")]
            data=vtk.vtkRectilinearGrid();data.SetDimensions(*map(len,axes));data.SetXCoordinates(numpy_to_vtk(axes[0],deep=True));data.SetYCoordinates(numpy_to_vtk(axes[1],deep=True));data.SetZCoordinates(numpy_to_vtk(axes[2],deep=True))
            vals=np.where(f["active"],values,np.nan)
            arr=numpy_to_vtk(vals.ravel(order="F"),deep=True);arr.SetName("value");data.GetPointData().SetScalars(arr)
        return data

def surface(frame: '_EDAAny',geometry: '_EDAAny',field: '_EDAAny',level: '_EDAAny') -> 'dict[str, _EDAAny]':
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy
    data=grid(frame,geometry,field);require(np.isfinite(level),"Finite contour level")
    contour=vtk.vtkContourFilter();contour.SetInputData(data);contour.SetValue(0,level);contour.Update()
    tri=vtk.vtkTriangleFilter();tri.SetInputConnection(contour.GetOutputPort());tri.Update();out=tri.GetOutput()
    require(out.GetNumberOfCells()<=150000,"Contour triangle budget")
    if not out.GetNumberOfPoints():return {"vertices":[],"triangles":[],"level":level}
    verts=vtk_to_numpy(out.GetPoints().GetData());faces=vtk_to_numpy(out.GetPolys().GetData()).reshape(-1,4)[:,1:]
    good=np.isfinite(verts[faces]).all(axis=(1,2))
    return {"vertices":verts.tolist(),"triangles":faces[good].tolist(),"level":level}

def texture(frame: '_EDAAny',geometry: '_EDAAny',field: '_EDAAny',resolution: 'int'=48) -> 'dict[str, _EDAAny]':
    import base64,vtk
    from vtk.util.numpy_support import vtk_to_numpy
    require(type(resolution) is int and 8<=resolution<=96,"Texture budget")
    data=grid(frame,geometry,field);bounds=np.asarray(data.GetBounds()).reshape(3,2)
    require(np.all(bounds[:,1]>bounds[:,0]),"Volume bounds")
    sample=vtk.vtkResampleToImage();sample.SetInputDataObject(data);sample.SetUseInputBounds(True);sample.SetSamplingDimensions(*([resolution]*3));sample.Update()
    image=sample.GetOutput();values=vtk_to_numpy(image.GetPointData().GetArray("value"));valid=vtk_to_numpy(image.GetPointData().GetArray("vtkValidPointMask")).astype(bool)&np.isfinite(values)
    require(valid.any(),"No active texture samples");lo=float(values[valid].min());hi=float(values[valid].max())
    rgba=np.zeros((len(values),2),np.uint8);rgba[valid,0]=np.rint((values[valid]-lo)/max(hi-lo,1e-30)*255).astype(np.uint8);rgba[valid,1]=255
    return {"dimension":resolution,"rg_base64":base64.b64encode(rgba.tobytes()).decode(),"minimum":lo,"maximum":hi,"bounds_m":bounds.tolist(),"scope":"resampled scalar volume, interpolated tetra cell values or rectilinear points"}
