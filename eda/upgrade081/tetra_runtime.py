"""Unstructured tetrahedral SIMPLE/Rhie-Chow pressure-velocity runtime.

User's original CFD 2.1 solver is ported with relative imports only.
Steady SIMPLE frames are labeled iterations, not physical transient time.
"""
from typing import Any as _EDAAny
import math
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from ..spec import require
from ..reuse_cfd.fv3d.mesh import FVMesh,box_tets,cylinder_tets
from ..reuse_cfd.fv3d.solver import FVCase,Solver,_friction
DEFAULT={"geometry":"square_duct","size_m":[1.,1.,6.],"subdivisions":[6,6,24],"radius_m":.5,"mesh_h_m":.15,"rho_kg_m3":1.,"nu_m2_s":.05,"inlet_velocity_m_s":1.,"max_iter":300,"tolerance":1e-6,"second_order":True,"turbulent":False,"frames":12,"imported_mesh":None}
def validate(c: 'dict[_EDAAny, _EDAAny]') -> None:
    require(type(c) is dict and set(c)==set(DEFAULT),"Tetra CFD request schema")
    require(c["geometry"] in ("square_duct","pipe","imported_tets"),"Tetra geometry")
    require(type(c["size_m"]) is list and len(c["size_m"])==3 and all(type(v) in (int,float) and math.isfinite(v) and .001<=v<=10 for v in c["size_m"]),"Tetra dimensions")
    n=c["subdivisions"];require(type(n) is list and len(n)==3 and all(type(x) is int and 2<=x<=80 for x in n) and math.prod(n)*6<=60000,"Tetra grid budget")
    for k,lo,hi in (("radius_m",.001,5.),("mesh_h_m",.005,1.),("rho_kg_m3",.01,2000),("nu_m2_s",1e-7,2.),("inlet_velocity_m_s",.001,5.),("tolerance",1e-9,1e-3)):
        v=c[k];require(type(v) in (int,float) and math.isfinite(v) and lo<=v<=hi,"Tetra "+k)
    require(type(c["max_iter"]) is int and 10<=c["max_iter"]<=800 and type(c["frames"]) is int and 2<=c["frames"]<=20,"Iteration/frame budget")
    require(type(c["second_order"]) is bool and type(c["turbulent"]) is bool,"Solver flags")
    require((c["imported_mesh"] is not None)==(c["geometry"]=="imported_tets"),"Imported mesh selection")
def build(c: '_EDAAny') -> '_EDAAny':
    validate(c);L=c["size_m"][2]
    if c["geometry"]=="square_duct":
        nodes,tets=box_tets(tuple(c["subdivisions"]),tuple(c["size_m"]))
    elif c["geometry"]=="pipe":
        require((c["radius_m"]/c["mesh_h_m"])**2*(L/c["mesh_h_m"])<50000,"Pipe mesh preflight")
        nodes,tets=cylinder_tets(c["radius_m"],L,c["mesh_h_m"])
    else:
        m=c["imported_mesh"];require(type(m) is dict and set(m)=={"nodes_m","tets","boundary_faces"},"Imported tetra schema")
        nodes=np.asarray(m["nodes_m"],float);raw=np.asarray(m["tets"]);require(raw.dtype.kind in "iu","Integer tetra indices");tets=raw.astype(int)
        require(nodes.ndim==2 and nodes.shape[1]==3 and 4<=len(nodes)<=60000 and np.isfinite(nodes).all() and tets.ndim==2 and tets.shape[1]==4 and 1<=len(tets)<=60000 and np.min(tets)>=0 and np.max(tets)<len(nodes),"Imported tetra budget/connectivity")
    require(len(tets)<=60000 and len(np.unique(np.sort(tets,axis=1),axis=0))==len(tets),"Tetra mesh duplicate/budget")
    def tag(p: '_EDAAny') -> 'str':
        return "inlet" if abs(p[2])<1e-8*L else "outlet" if abs(p[2]-L)<1e-8*L else "wall"
    mesh=FVMesh.from_tets(nodes,tets,tag)
    if c["geometry"]=="imported_tets":
        from ..reuse_cfd.fv3d.mesh import _FACES
        faces,counts=np.unique(np.vstack([np.sort(tets[:,list(f)],axis=1) for f in _FACES]),axis=0,return_counts=True)
        lookup={}
        for item in c["imported_mesh"]["boundary_faces"]:
            require(type(item) is dict and set(item)=={"vertices","patch"} and type(item["vertices"]) is list and len(item["vertices"])==3 and all(type(i) is int for i in item["vertices"]) and item["patch"] in ("inlet","outlet","wall"),"Boundary patch schema")
            key=tuple(sorted(item["vertices"]));require(key not in lookup,"Duplicate patch");lookup[key]=item["patch"]
        require(set(lookup)=={tuple(x) for x in faces[counts==1]},"Exact boundary-face coverage")
        mesh.patch[counts==1]=[lookup[tuple(x)] for x in faces[counts==1]]
    inner=mesh.neigh>=0;i=mesh.owner[inner];j=mesh.neigh[inner]
    require(np.all(np.einsum("ij,ij->i",mesh.S[inner],mesh.C[j]-mesh.C[i])>0),"Nonpositive nonorthogonal face geometry")
    g=coo_matrix((np.ones(len(i)),(i,j)),shape=(mesh.n_cells,mesh.n_cells))
    require(connected_components(g,directed=False,return_labels=False)==1 and all(np.any(mesh.patch==k) for k in ("inlet","outlet","wall")),"Connected fluid with named boundary patches")
    return mesh
def run(c: '_EDAAny',emit: '_EDAAny',check: '_EDAAny') -> 'dict[str, _EDAAny]':
    mesh=build(c);case=FVCase(nu=c["nu_m2_s"],rho=c["rho_kg_m3"],u_inlet=(0.,0.,c["inlet_velocity_m_s"]),turbulent=c["turbulent"],max_iter=c["max_iter"],tol=c["tolerance"],second_order=c["second_order"])
    interval=max(1,math.ceil(c["max_iter"]/c["frames"]));last=0
    def snapshot(it: '_EDAAny',r: '_EDAAny',du: '_EDAAny') -> None:
        nonlocal last
        emit(it,{"velocity_m_s":np.linalg.norm(solver.u,axis=1),"velocity_x_m_s":solver.u[:,0],"velocity_y_m_s":solver.u[:,1],"velocity_z_m_s":solver.u[:,2],"pressure_Pa":solver.p,"eddy_viscosity_m2_s":solver.nu_eff()-case.nu},{"iteration":it,"continuity":r,"relative_velocity_change":du},mesh);last=it
    def progress(it: '_EDAAny',r: '_EDAAny',du: '_EDAAny') -> None:
        check()
        if it==1 or it%interval==0:snapshot(it,r,du)
    case.progress=progress;solver=Solver(mesh,case);r=solver.run();check()
    require(r["continuity"]<case.tol and r["du"]<case.tol*10,"Unstructured momentum/continuity not converged")
    if last!=r["iterations"]:snapshot(r["iterations"],r["continuity"],r["du"])
    ref=None
    if c["geometry"]=="square_duct" and not c["turbulent"] and math.isclose(c["size_m"][0],c["size_m"][1]):
        D=c["size_m"][0];U=c["inlet_velocity_m_s"];L=c["size_m"][2];Re=U*D/c["nu_m2_s"];fRe=_friction(mesh,r,U,D,c["rho_kg_m3"],.5*L,.85*L)*Re
        error=abs(fRe-56.91)/56.91;ref={"fRe":fRe,"analytic_fRe":56.91,"relative_error":error,"grade":100*max(0.,1-error)}
    return {"status":"completed","cells":mesh.n_cells,"iterations":r["iterations"],"continuity":r["continuity"],"relative_velocity_change":r["du"],"reference":ref,"history":r["history"],"scope":"Steady tetrahedral SIMPLE/Rhie-Chow, nonorthogonal diffusion, bounded upwind/deferred correction, optional Spalart-Allmaras; iteration animation, not transient time"}
