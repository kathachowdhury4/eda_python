"""Material-aware 3D simulation and durable checkpoint restart.
All outputs contain computed cell fields, not interpolated display values.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
from pathlib import Path
import hashlib,json,math,os
import numpy as np
from ..spec import require
from ..artifacts import digest,atomic_bytes as atomic
from ..errors import IntegrityError
from ..observability import instrument
from ..upgrade091.fv3d import solve
from .geometry import raster

def canonical(x: '_EDAAny') -> '_EDAAny':
    return json.dumps(x,sort_keys=True,separators=(',',':'),allow_nan=False).encode()

def validate(p: 'dict[_EDAAny, _EDAAny]') -> None:
    require(type(p) is dict and set(p)=={'shape','size','regions','materials','boundary','memory_bytes','tolerance','max_iter','initial','dt','steps'},"Material runtime schema")
    require(type(p['shape']) is list and len(p['shape'])==3 and all(type(n) is int and 2<=n<=200 for n in p['shape']) and math.prod(p['shape'])<=2_000_000,"Runtime grid budget")
    require(type(p['steps']) is int and 1<=p['steps']<=60,"Runtime steps")
    require(type(p['memory_bytes']) is int and 0<p['memory_bytes']<=1_500_000_000,"Runtime memory policy")
    require(math.prod(p['shape'])*8*58+2_000_000<=p['memory_bytes'],"Integrated material runtime memory budget")
    require(type(p['materials']) is dict and type(p['regions']) is list and all(type(r) is dict and type(r.get('material')) is int for r in p['regions']),"Material schema")
    require(set(p['materials'])=={'0'}|{str(r['material']) for r in p['regions']},"All region materials plus background")
    for m in p['materials'].values():
        require(type(m) is dict and set(m)=={'conductivity','capacity','source'},"Material coefficients")
        require(all(type(x) in (int,float) and math.isfinite(x) for x in m.values()) and m['conductivity']>0 and m['capacity']>0,"Physical coefficients")
    require(type(p['initial']) in (int,float) and math.isfinite(p['initial']),"Initial temperature")

def fields(p: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    validate(p);labels,axes,h=raster(p['shape'],p['size'],p['regions']);data={}
    for name in ('conductivity','capacity','source'):
        a=np.empty(labels.shape,float)
        for label,m in p['materials'].items():a[labels==int(label)]=m[name]
        data[name]=a
    return labels,axes,data

def _solve(p: '_EDAAny',data: '_EDAAny',initial: '_EDAAny',steps: '_EDAAny',progress: '_EDAAny',check: '_EDAAny') -> '_EDAAny':
    return solve(p['shape'],p['size'],data['conductivity'],data['source'],p['boundary'],p['memory_bytes'],
                 tolerance=p['tolerance'],max_iter=p['max_iter'],capacity=data['capacity'],
                 initial=initial,dt=p['dt'],steps=steps,return_field=False,
                 _progress=progress,_check=check,preconditioner='spectral')

@_eda_instrument("upgrade092.runtime.run")
def run(p: '_EDAAny',emit: '_EDAAny',check: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    labels,axes,data=fields(p)
    def progress(t: '_EDAAny',a: '_EDAAny',m: '_EDAAny') -> None:emit(t,{'temperature_K':a,'material_id':labels},m,axes=axes)
    r=_solve(p,data,p['initial'],p['steps'],progress,check)
    r.pop('field');return dict(status='completed',time_s=p['dt']*p['steps'],**r)

@instrument("material_checkpoint_restart")
def restartable(p: '_EDAAny',destination: '_EDAAny',stop_after: '_EDAAny'=None,check: '_EDAAny'=None) -> '_EDAAny':
    """Deterministic restart at a committed step; fail closed on tampered fields.
    Single writer only; stop_after counts newly committed steps in this call.
    """
    validate(p);root=Path(destination);root.mkdir(parents=True,exist_ok=True)
    lock=root/'.writer'
    fd=os.open(lock,os.O_CREAT|os.O_EXCL|os.O_WRONLY,0o600)
    os.close(fd)
    try:
        return _restart(p,root,stop_after,check)
    finally:lock.unlink(missing_ok=True)

def _restart(p: '_EDAAny',root: '_EDAAny',stop_after: '_EDAAny',check: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(stop_after is None or (type(stop_after) is int and stop_after>0),"Stop step count")
    identity=hashlib.sha256(canonical(p)).hexdigest();statefile=root/'checkpoint.json';project=root/'project.json'
    if statefile.exists():
        state=json.loads(statefile.read_text());require(state['project_sha256']==identity and digest(project)==identity,"Project identity drift")
    else:
        require(not project.exists() or digest(project)==identity,"Project identity drift")
        atomic(project,canonical(p));state=dict(project_sha256=identity,frames=[]);atomic(statefile,canonical(state))
    labels,axes,data=fields(p);frames=state['frames'];require(len(frames)<=p['steps'],"Checkpoint step budget")
    initial=p['initial']
    for i,entry in enumerate(frames,1):
        require(entry['step']==i and entry['file']==f'field_{i:04}.npz',"Checkpoint sequence")
        f=root/entry['file']
        if digest(f)!=entry['sha256']:raise IntegrityError("Checkpoint field digest mismatch")
        if i==len(frames):
            with np.load(f,allow_pickle=False) as z:
                initial=z['temperature_K'];require(initial.shape==tuple(p['shape']) and np.isfinite(initial).all() and np.array_equal(labels,z['material_id']),"Checkpoint field shape/material identity")
    start=len(frames);count=min(p['steps']-start,stop_after if stop_after is not None else p['steps'])
    def commit(t: '_EDAAny',a: '_EDAAny',m: '_EDAAny') -> None:
        i=len(frames)+1;name=f'field_{i:04}.npz';dest=root/name;tmp=root/(name+'.tmp')
        with tmp.open('wb') as f:
            np.savez_compressed(f,temperature_K=a,material_id=labels,axis_x=axes[0],axis_y=axes[1],axis_z=axes[2]);f.flush();os.fsync(f.fileno())
        os.replace(tmp,dest)
        metrics=dict(m,step=i,time=i*p['dt'])
        frames.append(dict(step=i,file=name,sha256=digest(dest),metrics=metrics))
        atomic(statefile,canonical(state))
    if count:_solve(p,data,initial,count,commit,check)
    return dict(status='completed' if len(frames)==p['steps'] else 'checkpointed',steps=len(frames),cells=math.prod(p['shape']),frames=frames,resumed_from=start,project_sha256=identity,scope="Single-process checkpoint; stale writer lock requires operator recovery")
