"""Closed triangular CAD tessellation -> conforming voxel-tetra mesh.
The stair-step boundary is explicitly approximate, not a B-rep mesher.
Coordinates in metres; no external CAD file execution.
"""
from typing import Any as _EDAAny
import math
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from ..spec import require
from ..reuse_cfd.fv3d.mesh import box_tets,FVMesh,_FACES
def tessellate(vertices: '_EDAAny',triangles: '_EDAAny',counts: '_EDAAny',axis: 'int'=2) -> 'tuple[_EDAAny, ...]':
    import vtk
    from vtk.util.numpy_support import numpy_to_vtk
    v=np.asarray(vertices,float);raw=np.asarray(triangles);n=np.asarray(counts)
    require(v.ndim==2 and v.shape[1]==3 and 4<=len(v)<=100000 and np.isfinite(v).all(),"Surface vertices")
    require(raw.ndim==2 and raw.shape[1]==3 and raw.dtype.kind in 'iu' and 4<=len(raw)<=200000 and raw.min()>=0 and raw.max()<len(v),"Surface triangles")
    require(n.shape==(3,) and n.dtype.kind in 'iu' and np.all(n>=2) and math.prod(n.tolist())<=16000 and axis in (0,1,2),"Meshing budget")
    t=raw.astype(int);q=v[t];lo=v.min(0);size=v.max(0)-lo
    require(np.all(size>0) and np.all(np.linalg.norm(np.cross(q[:,1]-q[:,0],q[:,2]-q[:,0]),axis=1)>max(size)**2*1e-14),"Degenerate surface")
    oriented=np.vstack([t[:,[0,1]],t[:,[1,2]],t[:,[2,0]]]);edges,inv,cnt=np.unique(np.sort(oriented,axis=1),axis=0,return_inverse=True,return_counts=True)
    sense=np.bincount(inv,weights=np.where(oriented[:,0]<oriented[:,1],1.,-1.))
    require(np.all(cnt==2) and np.all(sense==0),"Closed consistently oriented manifold required")
    volume=abs(np.einsum('ij,ij->i',q[:,0]-lo,np.cross(q[:,1]-lo,q[:,2]-lo)).sum())/6
    require(volume>0,"Positive surface volume")
    points=vtk.vtkPoints();points.SetData(numpy_to_vtk(v,deep=True));cells=vtk.vtkCellArray()
    for a in t:cells.InsertNextCell(3);[cells.InsertCellPoint(int(i)) for i in a]
    surface=vtk.vtkPolyData();surface.SetPoints(points);surface.SetPolys(cells)
    xyz=np.stack(np.meshgrid(*[lo[i]+(np.arange(int(n[i]))+.5)*size[i]/n[i] for i in range(3)],indexing='ij'),axis=-1).reshape(-1,3)
    pp=vtk.vtkPoints();pp.SetData(numpy_to_vtk(xyz,deep=True));query=vtk.vtkPolyData();query.SetPoints(pp)
    select=vtk.vtkSelectEnclosedPoints();select.SetInputData(query);select.SetSurfaceData(surface);select.SetCheckSurface(True);select.SetTolerance(1e-8);select.Update()
    from vtk.util.numpy_support import vtk_to_numpy
    mask=vtk_to_numpy(select.GetOutput().GetPointData().GetArray("SelectedPoints")).astype(bool)
    require(mask.any(),"No interior voxel")
    nodes,tets=box_tets(tuple(n),tuple(size));nodes+=lo;tets=tets[np.tile(mask,6)]
    used,local=np.unique(tets,return_inverse=True);nodes=nodes[used];tets=local.reshape(-1,4)
    tol=1e-8*max(size)
    def tag(c: '_EDAAny') -> 'str':return "inlet" if abs(c[axis]-lo[axis])<tol else "outlet" if abs(c[axis]-(lo+size)[axis])<tol else "wall"
    mesh=FVMesh.from_tets(nodes,tets,tag)
    inner=mesh.neigh>=0
    g=coo_matrix((np.ones(inner.sum()),(mesh.owner[inner],mesh.neigh[inner])),shape=(mesh.n_cells,mesh.n_cells))
    require(connected_components(g,directed=False,return_labels=False)==1,"Disconnected voxel solid")
    faces,c=np.unique(np.vstack([np.sort(tets[:,list(f)],axis=1) for f in _FACES]),axis=0,return_counts=True)
    return {"nodes_m":nodes.tolist(),"tets":tets.tolist(),"boundary_faces":[{"vertices":face.tolist(),"patch":patch} for face,patch in zip(faces[c==1],mesh.patch[c==1])]}, {"surface_volume_m3":float(volume),"mesh_volume_m3":float(mesh.V.sum()),"relative_volume_error":float(abs(mesh.V.sum()-volume)/volume),"voxel_size_m":(size/n).tolist(),"cells":mesh.n_cells,"scope":"closed tessellated surface, stair-step voxel boundary"}

def refine(nodes: '_EDAAny',tets: '_EDAAny',indicator: '_EDAAny',fraction: 'float'=.15,max_cells: 'int'=60000) -> 'tuple[_EDAAny, ...]':
    """Conforming longest-edge bisection with closure across all incident tets.
    Returns parent index for conservative piecewise-constant transfer.
    Marks the high-indicator cells; chosen edges are split throughout the mesh.
    """
    v=np.asarray(nodes,float);raw=np.asarray(tets);eta=np.asarray(indicator,float)
    require(raw.dtype.kind in 'iu' and raw.ndim==2 and raw.shape[1]==4 and len(raw)==len(eta) and np.isfinite(eta).all() and 0<fraction<=1 and raw.min()>=0 and raw.max()<len(v),"Refinement input")
    t=raw.astype(int);parents=np.arange(len(t));vertices=v.tolist();edges=[]
    for i in np.argsort(-eta,kind='stable')[:max(1,int(np.ceil(len(t)*fraction)))]:
        tet=t[i];pairs=[(int(a),int(b)) for j,a in enumerate(tet) for b in tet[j+1:]]
        edge=tuple(sorted(max(pairs,key=lambda ab:np.linalg.norm(v[ab[0]]-v[ab[1]]))))
        if edge not in edges:edges.append(edge)
    for a,b in edges:
        select=np.any(t==a,axis=1)&np.any(t==b,axis=1)
        if not select.any():continue
        require(len(t)+int(select.sum())<=max_cells,"Adaptive refinement cell budget")
        mid=len(vertices);vertices.append(((np.asarray(vertices[a])+vertices[b])/2).tolist())
        left=t[select].copy();right=left.copy();left[left==a]=mid;right[right==b]=mid
        t=np.vstack([t[~select],left,right]);parents=np.r_[parents[~select],parents[select],parents[select]]
    v2=np.asarray(vertices)
    # Each parent volume must be preserved, independently of the orientation.
    def volumes(x: '_EDAAny',t: '_EDAAny') -> '_EDAAny':
        p=x[t];return np.abs(np.einsum('ij,ij->i',np.cross(p[:,1]-p[:,0],p[:,2]-p[:,0]),p[:,3]-p[:,0]))/6
    old=volumes(v,raw);new=volumes(v2,t)
    require(np.all(old>0) and np.all(new>0) and np.allclose(np.bincount(parents,weights=new,minlength=len(old)),old,rtol=1e-11,atol=0),"Conservative parent volumes")
    return v2,t,parents
