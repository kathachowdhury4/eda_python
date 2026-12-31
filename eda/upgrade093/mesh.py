"""Native nonconvex CAD/STEP conformal material meshing, linear/quadratic tets."""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import tempfile,math
import ctypes as C
from pathlib import Path
import numpy as np
from ..spec import require
from ..upgrade092.geometry import _evaluate
from ..upgrade092.brep import build
from .gmsh_native import Gmsh

def cad_regions(size: '_EDAAny',regions: 'list[_EDAAny]',directory: '_EDAAny',include_background: 'bool'=False) -> 'tuple[_EDAAny, ...]':
    import cadquery as cq
    L=np.asarray(size,float);require(L.shape==(3,) and np.isfinite(L).all() and (L>0).all(),"CAD size")
    require(type(regions) is list and 1<=len(regions)<=32,"CAD region budget")
    domain=cq.Solid.makeBox(*(L*1000));seen=set();occupied=None;files=[];volumes={}
    for row in reversed(regions):
        require(type(row) is dict and set(row)=={'material','solid'} and type(row['material']) is int and 1<=row['material']<=32767 and row['material'] not in seen,"Unique material ID")
        material=row['material'];seen.add(material)
        _evaluate(row['solid'],np.zeros((1,3))) # strict geometry schema
        solid=build(row['solid']).intersect(domain)
        effective=solid if occupied is None else solid.cut(occupied)
        occupied=solid if occupied is None else occupied.fuse(solid)
        require(effective.isValid() and effective.Volume()>0,"Empty or invalid material")
        path=Path(directory)/f'material_{material}.step';cq.exporters.export(effective,str(path))
        files.append((material,path));volumes[material]=effective.Volume()*1e-9
    if include_background:
        b=domain.cut(occupied)
        if b.Volume()>1e-12*domain.Volume():
            require(b.isValid(),"Background CAD invalid")
            path=Path(directory)/'material_0.step';cq.exporters.export(b,str(path));files.append((0,path));volumes[0]=b.Volume()*1e-9
    return files,volumes

def topology(t: '_EDAAny',materials: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    corners=t[:,:4];faces=np.concatenate([corners[:,[j for j in range(4) if j!=i]] for i in range(4)])
    owners=np.tile(np.arange(len(corners)),4);keys=np.sort(faces,axis=1)
    order=np.lexsort(keys.T[::-1]);keys=keys[order];owners=owners[order]
    first=np.r_[True,np.any(keys[1:]!=keys[:-1],axis=1)]
    idx=np.flatnonzero(first);count=np.diff(np.r_[idx,len(keys)])
    require(count.max()<=2,"Nonmanifold tetrahedral interface")
    b=idx[count==1];i=idx[count==2];interfaces=i[materials[owners[i]]!=materials[owners[i+1]]]
    return keys[b],keys[interfaces],np.column_stack([materials[owners[interfaces]],materials[owners[interfaces+1]]])

@_eda_instrument("upgrade093.mesh.mesh_step")
def mesh_step(files: '_EDAAny',mesh_size: 'float | int',order: 'int'=1,threads: 'int'=1,element_budget: 'int'=400000,size_fields: 'list[_EDAAny]'=None) -> 'dict[_EDAAny, _EDAAny]':
    require(type(mesh_size) in (int,float) and math.isfinite(mesh_size) and mesh_size>0,"Mesh size SI")
    require(order in (1,2) and type(threads) is int and 1<=threads<=16 and type(element_budget) is int and 1<=element_budget<=1000000,"Meshing controls")
    require(1<=len(files)<=33 and len({int(m) for m,_ in files})==len(files),"Material STEP inputs")
    size_fields=[] if size_fields is None else size_fields
    require(type(size_fields) is list and len(size_fields)<=32,"Local sizing field budget")
    for z in size_fields:
        require(type(z) is dict and set(z)=={'minimum','maximum','size','transition'},"Box size field schema")
        a=np.asarray(z['minimum'],float);b=np.asarray(z['maximum'],float)
        require(a.shape==b.shape==(3,) and np.isfinite(a).all() and np.isfinite(b).all() and (b>a).all() and type(z['size']) in (float,int) and 0<z['size']<=mesh_size and type(z['transition']) in (float,int) and math.isfinite(z['transition']) and z['transition']>=0,"Valid local sizing")
        require(float(np.prod(b-a))/z['size']**3<=2*element_budget,"Local sizing exceeds mesh budget")
    with Gmsh() as g:
        volumes=[];labels=[]
        for material,path in files:
            require(Path(path).is_file() and Path(path).suffix.lower() in ('.step','.stp') and Path(path).stat().st_size<=100_000_000,"STEP input")
            for d,t in g.import_step(path):
                if d==3:volumes.append([int(d),int(t)]);labels.append(int(material))
        require(1<=len(volumes)<=1000,"STEP volume count")
        maps=g.fragment(volumes);require(len(maps)==len(labels),"Fragment map")
        partition={}
        for material,vol in zip(labels,maps):
            for d,t in vol:
                if d==3:
                    require(int(t) not in partition or partition[int(t)]==material,"Overlapping material volume")
                    partition[int(t)]=material
        require(partition,"No CAD volumes")
        exact={}
        for tag,mat in partition.items():exact[mat]=exact.get(mat,0)+g.mass(tag)*1e-9
        require(sum(exact.values())/(mesh_size**3)<=element_budget*2, 'Requested CAD size exceeds conservative mesh budget')
        g.call('ModelOccSynchronize',[])
        g.option('General.NumThreads',threads);g.option('Mesh.MeshSizeMin',min([mesh_size*.30]+[z['size']*.5 for z in size_fields])*1000);g.option('Mesh.MeshSizeMax',mesh_size*1000)
        g.option('Mesh.Algorithm3D',10);g.option('Mesh.Optimize',1);g.option('Mesh.MeshSizeFromCurvature',12)
        fields=[]
        for z in size_fields:
            tag=g.field_add('Box');fields.append(tag)
            for label,a,b in zip('XYZ',z['minimum'],z['maximum']):
                g.field_number(tag,label+'Min',a*1000);g.field_number(tag,label+'Max',b*1000)
            g.field_number(tag,'VIn',z['size']*1000);g.field_number(tag,'VOut',mesh_size*1000);g.field_number(tag,'Thickness',z['transition']*1000)
        if fields:
            if len(fields)>1:
                tag=g.field_add('Min');g.field_numbers(tag,'FieldsList',fields)
            else:tag=fields[0]
            g.background(tag)
        g.call('ModelMeshGenerate',[C.c_int],3)
        if order==2:
            g.option('Mesh.SecondOrderLinear',0)
            g.call('ModelMeshSetOrder',[C.c_int],2)
            g.call('ModelMeshOptimize',[C.c_char_p,C.c_int,C.c_int,C.POINTER(C.c_int),C.c_size_t],b'HighOrder',0,1,None,0)
        ids,x=g.nodes();parts=[];mats=[]
        for tag,mat in sorted(partition.items()):
            t=g.elements(tag,4 if order==1 else 11);require(len(t)>0,"Unmeshed volume")
            parts.append(t);mats.append(np.full(len(t),mat,int))
        t=np.vstack(parts);m=np.concatenate(mats);require(len(t)<=element_budget,"Element budget exceeded")
        ref=g.refs(4 if order==1 else 11)
    # Remove unused CAD entity nodes, compact stable tag indexing.
    order_ids=np.argsort(ids);idx=np.searchsorted(ids[order_ids],t);require(np.array_equal(ids[order_ids][idx],t),"Missing mesh node")
    t=order_ids[idx];used,rev=np.unique(t,return_inverse=True);x=x[used]*.001;t=rev.reshape(t.shape)
    require(len(np.unique(np.sort(t[:,:4],axis=1),axis=0))==len(t),"Duplicate tetrahedra")
    p=x[t[:,:4]];det=np.linalg.det(p[:,1:]-p[:,:1]);require((det>0).all(),"Inverted tetrahedron corners")
    edge=np.stack([np.linalg.norm(p[:,i]-p[:,j],axis=1) for i in range(4) for j in range(i)],axis=1)
    quality=12*(det/2)**(2/3)/np.sum(edge**2,axis=1) # 1 for equilateral
    if order==2:
        # Shared corner edge must have exactly one shared quadratic midpoint ID.
        pairs=[];mid=[]
        for local,pt in enumerate(ref[4:],4):
            distance=np.linalg.norm((ref[:4,None,:]+ref[None,:4,:])/2-pt,axis=-1)
            a,b=np.unravel_index(distance.argmin(),distance.shape)
            require(a!=b and distance[a,b]<1e-10,"Quadratic edge mapping")
            pairs.append(np.sort(t[:,[a,b]],axis=1));mid.append(t[:,local])
        pairs=np.vstack(pairs);mid=np.concatenate(mid);ix=np.lexsort(pairs.T[::-1])
        p=pairs[ix];q=mid[ix];same=np.all(p[1:]==p[:-1],axis=1)
        require(np.all(q[1:][same]==q[:-1][same]),"Nonconforming quadratic edge connectivity")
    b,i,im=topology(t,m)
    from .fem import measure
    measures=measure(x,t,ref,m)
    require(measures['minimum_sampled_jacobian']>0,"Inverted curved element")
    return dict(nodes=x,tets=t,reference_nodes=ref,materials=m,boundary=b,interfaces=i,interface_materials=im,
                metrics=dict(elements=len(t),nodes=len(x),order=order,minimum_mean_ratio=float(quality.min()),mean_mean_ratio=float(quality.mean()),boundary_faces=len(b),interface_faces=len(i),brep_volume_m3=exact,**measures))

@_eda_instrument("upgrade093.mesh.csg_mesh")
def csg_mesh(size: '_EDAAny',regions: '_EDAAny',mesh_size: '_EDAAny',order: 'int'=1,include_background: 'bool'=False,threads: 'int'=1,element_budget: 'int'=400000,include_arrays: 'bool'=True,size_fields: '_EDAAny'=None) -> 'dict[_EDAAny, _EDAAny] | dict[str, _EDAAny]':
    with tempfile.TemporaryDirectory() as d:
        files,reference=cad_regions(size,regions,d,include_background);m=mesh_step(files,mesh_size,order,threads,element_budget,size_fields)
    errors={str(k):abs(m['metrics']['material_volume_m3'][str(k)]-v)/v for k,v in reference.items()}
    m['metrics']['cad_volume_relative_error']=errors
    if not include_arrays:return {'metrics':m['metrics'],'scope':'Conformal CAD-based tetrahedral mesh'}
    return {**{k:v.tolist() if isinstance(v,np.ndarray) else v for k,v in m.items()},'scope':'Conformal CAD-based tetrahedral mesh'}
