"""Reproducible numerical acceptance campaign for Checkpoint 082."""
import copy,json,time,sys
from pathlib import Path
import numpy as np
from scipy import sparse
from eda.upgrade082 import geometry,mhd,parallel,visual
from eda.upgrade081.runtime import execute
from eda.upgrade081.tetra_runtime import build
from eda.upgrade081.audit import audit

def save(root,name,d):
    (root/(name+".json")).write_text(json.dumps(d,indent=2,allow_nan=False));print(name,json.dumps(d,allow_nan=False),flush=True)
def run(root):
    root=Path(root);root.mkdir(exist_ok=True,parents=True)
    v=[[0,0,0],[1,0,0],[1,1,0],[0,1,0],[0,0,1],[1,0,1],[1,1,1],[0,1,1]]
    t=[[0,2,1],[0,3,2],[4,5,6],[4,6,7],[0,1,5],[0,5,4],[1,2,6],[1,6,5],[2,3,7],[2,7,6],[3,0,4],[3,4,7]]
    mesh,stats=geometry.tessellate(v,t,[5,5,5]);stats["grade"]=100*(1-stats["relative_volume_error"]);save(root,"cad",stats)
    v2,t2,parents=geometry.refine(mesh["nodes_m"],mesh["tets"],np.linspace(0,1,len(mesh["tets"])),.12)
    from eda.reuse_cfd.fv3d.mesh import FVMesh
    refined=FVMesh.from_tets(v2,t2,lambda p:"wall");err=abs(refined.V.sum()-stats["mesh_volume_m3"])/stats["mesh_volume_m3"]
    save(root,"adaptive",{"coarse_cells":len(mesh["tets"]),"refined_cells":len(t2),"volume_error":float(err),"grade":100*(1-err),"parent_count":int(len(np.unique(parents)))})
    # independent analytic voltage + Joule dissipation in a uniform rectangular conductor
    p=copy.deepcopy(mhd.DEFAULT);m=build(p["mesh"]);elect=mhd.Electrical(m)
    sig=p["sigma_S_m"];V=p["voltage_V"];L=p["mesh"]["size_m"][2];A=np.prod(p["mesh"]["size_m"][:2]);phi,J,Q,diag=elect.solve(np.full(m.n_cells,sig),np.zeros((m.n_cells,3)),np.zeros(3),V)
    err=max(np.max(abs(phi-V*(1-m.nodes[:,2]/L)))/abs(V),abs(diag["current_A"]-sig*A*V/L)/(sig*A*V/L),np.max(abs(Q-sig*(V/L)**2))/(sig*(V/L)**2))
    save(root,"electrical",{"cells":m.n_cells,"relative_error":float(err),"grade":100*(1-float(err)),"theoretical_current_A":float(sig*A*V/L),**diag})
    # final actual transient run, including independent verification of persisted frames
    start=time.monotonic();status=execute({"engine":"mhd","parameters":p},root/"coupled")
    save(root,"coupled_summary",{"status":status,"elapsed_s":time.monotonic()-start})
    if status["status"]=="completed":save(root,"coupled_audit",audit(root/"coupled"))
    # 3-D distributed Poisson, manufactured nonconstant exact solution.
    n=30;D=sparse.diags([-1,2,-1],[-1,0,1],shape=(n,n));I=sparse.eye(n);A3=sparse.kronsum(sparse.kronsum(D,D),D).tocsr();x,y,z=np.meshgrid(*[np.arange(1,n+1)/(n+1)]*3,indexing="ij");exact=(np.sin(np.pi*x)*np.sin(2*np.pi*y)*np.sin(3*np.pi*z)).ravel()
    b=A3@exact+.02*np.sin(np.arange(n**3));truth=sparse.linalg.spsolve(A3,b)
    outcomes=[]
    for backend,ranks in [("cpu",1),("mpi",2),("mpi",4),("cuda",1)]:
        try:
            start=time.monotonic();sol,details=parallel.solve(A3,b,backend,ranks);err=np.linalg.norm(sol-truth)/np.linalg.norm(truth);outcomes.append({**details,"unknowns":n**3,"nnz":A3.nnz,"rank_requested":ranks,"elapsed_s":time.monotonic()-start,"error":float(err),"grade":100*(1-float(err))})
        except Exception as exc:outcomes.append({"backend":backend,"rank_requested":ranks,"status":"unavailable_or_failed","error":str(exc)})
    save(root,"parallel",{"results":outcomes})
    q=np.linspace(0,1,11);x,y,z=np.meshgrid(q,q,q,indexing="ij");np.savez_compressed(root/"analytic_frame.npz",axis_x=q,axis_y=q,axis_z=q,active=np.ones_like(x,dtype=bool),linear=x)
    iso=visual.surface(root/"analytic_frame.npz",None,"linear",.42);err=np.max(abs(np.asarray(iso["vertices"])[:,0]-.42));texture=visual.texture(root/"analytic_frame.npz",None,"linear",24)
    save(root,"visual",{"triangles":len(iso["triangles"]),"plane_error":float(err),"grade":100*(1-float(err)),"volume_texture":{k:v for k,v in texture.items() if k!="rg_base64"}})
if __name__=="__main__":run(sys.argv[1])
