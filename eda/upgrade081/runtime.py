"""Incremental 3D simulation journal, pause/resume/cancel and full field export."""
from __future__ import annotations
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import hashlib,json,math,threading,time,uuid
from pathlib import Path
import numpy as np
from ..spec import require
from ..artifacts import atomic_json as _atomic_json
from ..errors import public_error, OperationCancelled, ValidationError
from ..observability import instrument, contextual_target, context, emit as log_event
from dataclasses import dataclass
from types import MappingProxyType
import logging
from . import electrothermal as et
from . import maxwell_runtime as em
from . import tetra_runtime as tet
from ..upgrade082 import mhd
from ..upgrade083 import rf_runtime
from ..upgrade091 import runtime as diffusion_runtime
from ..upgrade092 import runtime as material_runtime

CFD_DEFAULT={"geometry":"duct","length_m":.006,"width_m":.002,"height_m":.002,"throat_m":.001,"cells":1500,"duration_s":.06,"speed_m_s":.01,"wall_temperature_C":35.,"inlet_temperature_C":20.,"walls":"cut","scheme":"second","turbulence":"none","frames":8}
def validate_cfd(c: dict[_EDAAny, _EDAAny]) -> None:
    require(type(c) is dict and set(c)==set(CFD_DEFAULT),"CFD runtime request schema")
    require(c["geometry"] in ("duct","pipe","venturi") and c["walls"] in ("cut","stepped") and c["scheme"] in ("first","second") and c["turbulence"] in ("none","mixing","one_equation"),"CFD selection")
    require(type(c["cells"]) is int and 1000<=c["cells"]<=18000 and type(c["frames"]) is int and 2<=c["frames"]<=40,"CFD runtime budget")
    for k,lo,hi in (("length_m",.0001,1.),("width_m",.00005,.2),("height_m",.00005,.2),("throat_m",.00001,.2),("duration_s",.001,2.),("speed_m_s",.0001,.5),("wall_temperature_C",-20,100),("inlet_temperature_C",-20,100)):
        require(et._number(c[k],lo,hi),"CFD "+k)
    require(c["throat_m"]<=c["width_m"],"Venturi throat")

def cfd_run(c: _EDAAny,emit: _EDAAny,check: _EDAAny) -> dict[str, _EDAAny]:
    """Use the user's ported CFD 2.1 pressure-correction solver with actual fields."""
    from ..reuse_cfd.flow3d import FlowCase,shapes
    from ..reuse_cfd.flow3d.grid import make_grid
    from ..reuse_cfd.flow3d.solver import Solver
    validate_cfd(c)
    if c["geometry"]=="duct":part=shapes.duct(c["length_m"],c["width_m"],c["height_m"])
    elif c["geometry"]=="pipe":part=shapes.pipe(c["width_m"],c["length_m"])
    else:part=shapes.venturi(c["width_m"],c["throat_m"],c["length_m"])
    faces={"inlet":{"type":"inlet","speed":c["speed_m_s"],"temperature":c["inlet_temperature_C"]},"outlet":{"type":"outlet"}}
    for f in part.names:
        if f not in faces:faces[f]={"type":"wall","temperature":c["wall_temperature_C"]}
    case=FlowCase.from_dict(dict(fluid="water",faces=faces,cells=c["cells"],heat=True,steady=False,end_time=c["duration_s"],frames=c["frames"],max_steps=2000,tolerance=.005))
    grid=make_grid(part,case);axes=[grid.centres(a) for a in range(3)]
    wet=(grid.centre_phi()>0)&(grid.zone[1::2,1::2,1::2]==0)
    interval=c["duration_s"]/c["frames"];last=-math.inf
    def snapshot(t: _EDAAny,fields: _EDAAny,metrics: _EDAAny) -> None:
        u,p,T=fields
        data={"velocity_m_s":np.linalg.norm(u,axis=0),"velocity_x_m_s":u[0],"velocity_y_m_s":u[1],"velocity_z_m_s":u[2],"pressure_Pa":p}
        if T is not None:data["temperature_C"]=T
        emit(t,data,metrics,axes=axes,mask=wet)
    def progress(step: _EDAAny,info: _EDAAny) -> None:
        nonlocal last
        check();now=info["time"]
        if last<0 or now-last>=interval or now>=c["duration_s"]*(1-1e-9):
            snapshot(now,solver.fields(),info);last=now
    solver=Solver(grid,case,c["walls"],c["scheme"],c["turbulence"],progress)
    result=solver.run();check()
    require(abs(result.report["time"]-c["duration_s"])<=max(1e-9,c["duration_s"]*1e-6),"CFD did not reach end time")
    require(result.report["volume_balance"]<.01,"CFD continuity gate")
    if last<result.report["time"]-1e-12:snapshot(result.report["time"],(result.speed,result.pressure,result.temperature),result.report)
    return {"status":"completed","cells":result.report["cells"],"time_s":result.report["time"],"report":result.report,"history":result.history,"scope":"CFD 2.1 source reuse: cut/stepped-wall pressure-corrected finite volume water flow with transported temperature; no independent full CHT validation"}

def clean(x: _EDAAny) -> _EDAAny:
    if isinstance(x,np.ndarray):return x.tolist()
    if isinstance(x,np.generic):return x.item()
    if isinstance(x,dict):return {k:clean(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)):return [clean(v) for v in x]
    return x

def atomic_json(path: _EDAAny,obj: _EDAAny) -> None:
    _atomic_json(path,clean(obj))

class Cancelled(OperationCancelled):pass
class Journal:
    def __init__(self: Journal,root: _EDAAny,request: _EDAAny,registry: _EDAAny=None) -> None:
        self.root=Path(root);self.root.mkdir(parents=True,exist_ok=False);self.request=request;self.registry=registry if registry is not None else ENGINES;self.frames=[];self.lock=threading.RLock();self.condition=threading.Condition(self.lock);self.paused=False;self.cancelled=False;self.status="queued";self.error=None;self.summary=None
        atomic_json(self.root/"project.json",request);self.write_status()
    def write_status(self: Journal) -> None:
        atomic_json(self.root/"status.json",self.snapshot())
    def snapshot(self: Journal) -> dict[str, _EDAAny]:
        with self.lock:return {"status":self.status,"frames":len(self.frames),"latest":self.frames[-1] if self.frames else None,"error":self.error,"summary":self.summary}
    def check(self: Journal) -> None:
        with self.condition:
            if self.cancelled:raise Cancelled()
            while self.paused and not self.cancelled:self.condition.wait()
            if self.cancelled:raise Cancelled()
    @instrument("runtime_control")
    def control(self: Journal,action: _EDAAny) -> _EDAAny:
        with self.condition:
            require(self.status in ("queued","running","paused"),"Run is terminal")
            if action=="pause":self.paused=True;self.status="paused"
            elif action=="resume":self.paused=False;self.status="running"
            elif action=="cancel":self.cancelled=True;self.paused=False;self.condition.notify_all();self.status="cancelling"
            else:raise ValidationError("Invalid runtime action")
            self.condition.notify_all();self.write_status();return self.snapshot()
    def emit(self: Journal,t: _EDAAny,fields: _EDAAny,metrics: _EDAAny,axes: _EDAAny=None,mask: _EDAAny=None) -> None:
        self.check();shape=tuple(np.asarray(next(iter(fields.values()))).shape)
        require(len(shape)==3 and math.prod(shape)<=(2_000_000 if self.request["engine"]=="material_diffusion" else 350000),"Runtime field shape budget")
        if axes is None:axes=[(np.arange(n)+.5)*L/n for n,L in zip(shape,self.request["parameters"]["size_m"])]
        mask=np.ones(shape,bool) if mask is None else np.asarray(mask,dtype=bool)
        arrays={k:np.asarray(v,float) for k,v in fields.items()}
        require(mask.shape==shape and mask.any() and all(v.shape==shape and np.isfinite(v[mask]).all() for v in arrays.values()),"Finite active fields")
        n=len(self.frames);require(n<80,"Runtime frame budget")
        # full resolution NPZ includes physical axes, active mask and all field arrays.
        dest=self.root/f"frame_{n:04}.npz";tmp=self.root/f"frame_{n:04}.npz.tmp"
        with tmp.open("wb") as f:np.savez_compressed(f,axis_x=axes[0],axis_y=axes[1],axis_z=axes[2],active=mask,**arrays)
        tmp.replace(dest)
        stride=max(1,math.ceil((math.prod(shape)/11000)**(1/3)))
        ids=np.stack(np.meshgrid(*[np.arange(0,x,stride) for x in shape],indexing="ij"),axis=-1).reshape(-1,3);ids=ids[mask[tuple(ids.T)]]
        require(len(ids)>0,"Preview sampling coverage");xyz=np.array([axes[a][ids[:,a]] for a in range(3)]).T
        origin=np.array([float(np.min(x)) for x in axes]);extent=np.array([float(np.max(x)-np.min(x)) for x in axes]);scale=max(extent)
        points=(xyz-origin-extent/2)/max(scale,1e-30)
        preview={"index":n,"time_s":float(t),"shape":shape,"stride":stride,"points":points,"indices":ids,"coordinates_m":xyz,"fields":{k:{"values":v[tuple(ids.T)],"minimum":float(v[mask].min()),"maximum":float(v[mask].max())} for k,v in arrays.items()},"metrics":clean(metrics),"sample_count":len(ids)}
        fname=f"frame_{n:04}.json";atomic_json(self.root/fname,preview)
        with self.lock:
            self.frames.append({"index":n,"time_s":float(t),"file":fname,"full_field":dest.name,"sha256":material_runtime.digest(dest),"sample_count":len(ids),"metrics":clean(metrics)});self.write_status()
    def emit_tetra(self: Journal,iteration: _EDAAny,fields: _EDAAny,metrics: _EDAAny,mesh: _EDAAny) -> None:
        self.check()
        arrays={k:np.asarray(v,float) for k,v in fields.items()}
        require(all(v.shape==(mesh.n_cells,) and np.isfinite(v).all() for v in arrays.values()),"Finite tetra fields")
        geometry=self.root/"tetra_mesh.npz"
        if not geometry.exists():
            with geometry.open("wb") as f:np.savez_compressed(f,nodes_m=mesh.nodes,tets=mesh.tets,cell_centres_m=mesh.C,cell_volume_m3=mesh.V)
        n=len(self.frames);require(n<80,"Runtime frame budget")
        dest=self.root/f"frame_{n:04}.npz";tmp=self.root/f"frame_{n:04}.npz.tmp"
        with tmp.open("wb") as f:np.savez_compressed(f,cell_centres_m=mesh.C,**arrays)
        tmp.replace(dest)
        stride=max(1,math.ceil(mesh.n_cells/11000));ids=np.arange(0,mesh.n_cells,stride);xyz=mesh.C[ids]
        lo=mesh.nodes.min(axis=0);extent=mesh.nodes.max(axis=0)-lo
        points=(xyz-lo-extent/2)/max(extent);sections=(xyz-lo)/np.maximum(extent,1e-30)
        preview={"index":n,"time_s":float(iteration),"parameter_kind":"time" if self.request["engine"] in ("mhd","edge_rf") else "iteration","geometry":"tetra","shape":[101]*3,"stride":1,"points":points,"indices":ids[:,None],"slice_coordinates":sections,"coordinates_m":xyz,"fields":{k:{"values":v[ids],"minimum":float(v.min()),"maximum":float(v.max())} for k,v in arrays.items()},"metrics":clean(metrics),"sample_count":len(ids)}
        fname=f"frame_{n:04}.json";atomic_json(self.root/fname,preview)
        with self.lock:
            self.frames.append({"index":n,("time_s" if self.request["engine"] in ("mhd","edge_rf") else "iteration"):iteration,"file":fname,"full_field":dest.name,"sha256":material_runtime.digest(dest),"sample_count":len(ids),"metrics":clean(metrics)});self.write_status()
    def run(self: Journal) -> _EDAAny:
        with context(run_id=self.root.name):return self._run()
    @instrument("runtime_journal_run")
    def _run(self: Journal) -> _EDAAny:
        try:
            with self.lock:
                if not self.paused:self.status="running"
                self.write_status()
            self.check()
            p=self.request["parameters"]
            engine=self.registry[self.request["engine"]]
            result=engine.run(p,self.emit_tetra if engine.tetra else self.emit,self.check)
            self.check()
            # full final fields already persisted in NPZ, keep scalar diagnostics in summary.
            result={k:v for k,v in result.items() if k not in ("final_temperature_K","final_potential_V")}
            atomic_json(self.root/"results.json",result)
            from .viewer import html
            (self.root/"viewer.html").write_text(html(offline=[json.loads((self.root/f["file"]).read_text()) for f in self.frames]))
            with self.lock:
                self.summary={k:v for k,v in result.items() if k!="history"};self.status="completed";self.write_status()
                atomic_json(self.root/"manifest.json",{p.name:material_runtime.digest(p) for p in self.root.iterdir() if p.is_file() and p.name!="manifest.json"})
        except Cancelled:
            with self.lock:self.status="cancelled";self.write_status()
        except Exception as exc:
            problem=public_error(exc)
            log_event(logging.ERROR,"runtime_failed",error_code=problem["code"],error_type=type(exc).__name__)
            with self.lock:self.status="failed";self.error=problem["code"]+": "+problem["error"];self.write_status()
        return self.snapshot()

@dataclass(frozen=True)
class RuntimeEngine:
    validate: object
    run: object
    tetra: bool=False

ENGINES=MappingProxyType({
    "electrothermal":RuntimeEngine(et.validate,et.run),
    "cfd":RuntimeEngine(validate_cfd,cfd_run),
    "maxwell":RuntimeEngine(em.validate,em.run),
    "tetra_cfd":RuntimeEngine(tet.validate,tet.run,True),
    "mhd":RuntimeEngine(mhd.validate,mhd.run,True),
    "edge_rf":RuntimeEngine(rf_runtime.validate,rf_runtime.run,True),
    "fv_diffusion":RuntimeEngine(diffusion_runtime.validate,diffusion_runtime.run),
    "material_diffusion":RuntimeEngine(material_runtime.validate,material_runtime.run),
})

def validate_request(r: dict[_EDAAny, _EDAAny],registry: _EDAAny=ENGINES) -> None:
    require(type(r) is dict and set(r)=={"engine","parameters"},"Runtime project request")
    require(type(r["engine"]) is str and r["engine"] in registry,"Runtime engine")
    registry[r["engine"]].validate(r["parameters"])

class Manager:
    def __init__(self: Manager,root: _EDAAny,registry: _EDAAny=ENGINES) -> None:
        self.registry=registry;self.root=Path(root);self.root.mkdir(parents=True,exist_ok=True);self.jobs={};self.lock=threading.Lock()
    @instrument("runtime_start")
    def start(self: Manager,r: _EDAAny) -> _EDAAny:
        validate_request(r,self.registry)
        with self.lock:
            require(len(self.jobs)<24,"Runtime session job limit")
            require(sum(j.status in ("queued","running","paused","cancelling") for j in self.jobs.values())<2,"Two active job limit")
            ident=uuid.uuid4().hex;j=Journal(self.root/ident,r,self.registry);self.jobs[ident]=j
            threading.Thread(target=contextual_target(j.run),name="eda-runtime-"+ident[:7],daemon=True).start()
        return ident
    def get(self: Manager,ident: _EDAAny) -> _EDAAny:
        with self.lock:return self.jobs[ident]

@_eda_instrument("upgrade081.runtime.execute")
def execute(request: _EDAAny,destination: _EDAAny) -> _EDAAny:
    validate_request(request);j=Journal(destination,request);return j.run()
