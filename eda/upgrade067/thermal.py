"""3D cell-centred finite-volume heat conduction, driven by routed RC losses.
All six exterior faces are fixed at ambient; thermal material layers supplied explicitly.
"""
from typing import Any as _EDAAny
import math
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import cg,LinearOperator
from ..errors import ValidationError

MAX_CELLS=100000
def required(ok: '_EDAAny',msg: '_EDAAny') -> None:
    if not ok:raise ValidationError(msg)

def solve(shape: '_EDAAny',spacing_m: '_EDAAny',conductivity_w_mk: '_EDAAny',power_w: '_EDAAny',ambient_k: 'float'=300.,rtol: 'float'=1e-10) -> 'dict[str, _EDAAny]':
    required(type(shape) in (tuple,list) and len(shape)==3 and all(type(n) is int and 1<=n<=150 for n in shape) and 1<=math.prod(shape)<=MAX_CELLS,'3D thermal grid budget')
    required(type(spacing_m) in (tuple,list) and len(spacing_m)==3 and all(type(x) in (float,int) and math.isfinite(x) and x>0 for x in spacing_m),'Invalid cell spacing')
    required(type(ambient_k) in (float,int) and math.isfinite(ambient_k) and ambient_k>0 and type(rtol) in (float,int) and 1e-13<=rtol<=1e-6,'Invalid thermal controls')
    N=tuple(shape);h=np.asarray(spacing_m,dtype=float);Q=np.asarray(power_w,dtype=float)
    required(Q.shape==N and np.all(np.isfinite(Q)) and np.all(Q>=0),'Power must be a nonnegative finite cell array')
    K=np.asarray(conductivity_w_mk,dtype=float)
    if K.ndim==0:K=np.full(N,float(K))
    if K.shape==(N[2],):K=np.broadcast_to(K[None,None,:],N).copy()
    required(K.shape==N and np.all(np.isfinite(K)) and np.all(K>0),'Conductivity must be positive scalar, z-layer array or full grid')
    # Solve temperature rise to avoid catastrophic cancellation at small heating levels.
    ids=np.arange(math.prod(N)).reshape(N);diag=np.zeros(N);boundary=np.zeros(N);rows=[];cols=[];vals=[]
    for axis in range(3):
        area=float(np.prod(h)/h[axis]);dist=h[axis]
        left=[slice(None)]*3;right=left.copy();left[axis]=slice(0,-1);right[axis]=slice(1,None)
        a,b=tuple(left),tuple(right)
        kh=2*K[a]*K[b]/(K[a]+K[b]);g=kh*area/dist
        diag[a]+=g;diag[b]+=g
        rows.extend([ids[a].ravel(),ids[b].ravel()]);cols.extend([ids[b].ravel(),ids[a].ravel()]);vals.extend([-g.ravel(),-g.ravel()])
        for edge in (0,-1):
            s=[slice(None)]*3;s[axis]=edge;s=tuple(s);g=2*K[s]*area/dist
            boundary[s]+=g;diag[s]+=g
    rows.append(ids.ravel());cols.append(ids.ravel());vals.append(diag.ravel())
    A=coo_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(ids.size,ids.size)).tocsr()
    pre=LinearOperator(A.shape,matvec=lambda v:v/diag.ravel());iterations=0
    def cb(_: '_EDAAny') -> None:
        nonlocal iterations;iterations+=1
    if Q.sum()==0:rise=np.zeros(ids.size);info=0
    else:rise,info=cg(A,Q.ravel(),M=pre,rtol=rtol,atol=0,maxiter=5000,callback=cb)
    required(info==0 and np.all(np.isfinite(rise)),'3D thermal solver did not converge')
    residual=A@rise-Q.ravel();err=float(np.linalg.norm(residual)/max(np.linalg.norm(Q),1e-30))
    theta=rise.reshape(N);heat_out=float(np.sum(boundary*theta));total=float(Q.sum());balance=abs(heat_out-total)/max(total,1e-30)
    required(err<=max(10*rtol,1e-9) and balance<=max(100*rtol,1e-7),'Thermal residual or conservation failure')
    required(float(theta.min())>=-max(1e-12,float(theta.max())*1e-8),'Nonnegative temperature rise violated')
    return {'status':'PASS','shape':list(N),'spacing_m':h.tolist(),'temperature_k':(theta+ambient_k).tolist(),'temperature_rise_k':theta.tolist(),'power_w':Q.tolist(),'conductivity_w_mk':K.tolist(),'maximum_temperature_k':float(theta.max()+ambient_k),'maximum_rise_k':float(theta.max()),'input_power_w':total,'boundary_heat_w':heat_out,'energy_balance_relative':balance,'residual_relative_l2':err,'iterations':iterations,'scope':'3D conservative cell-centred finite-volume steady conduction with six isothermal boundaries and explicit conductivity; no package calibration or full electrothermal feedback'}

def from_interconnect(routed: '_EDAAny',rc: '_EDAAny',*,switching_events_per_s: '_EDAAny',conductivity_w_mk: 'float'=0.5,ambient_k: 'float'=300.) -> '_EDAAny':
    required(routed.get('status')=='PASS' and rc.get('status')=='PASS','Verified route and RC solution required')
    required(type(switching_events_per_s) in (float,int) and math.isfinite(switching_events_per_s) and switching_events_per_s>0,'Explicit positive switching-event rate required')
    project=routed['project'];rules=project['rules'];N=tuple(project['routing_spec']['shape']);q=np.zeros(N);total=0.
    for name,result in rc['nets'].items():
        network=result['extraction'];energy=result['transient']['edge_joule_energy_j']
        required(len(energy)==len(network['resistors']),'RC loss-to-edge mapping mismatch')
        for (a,b,res),e in zip(network['resistors'],energy):
            a=tuple(network['nodes'][a]);b=tuple(network['nodes'][b]);power=e*switching_events_per_s
            required(math.isfinite(power) and power>=0 and all(0<=a[i]<N[i] and 0<=b[i]<N[i] for i in range(3)),'Invalid heat mapping')
            q[a]+=power/2;q[b]+=power/2;total+=power
    required(abs(float(q.sum())-total)<=max(1e-30,total*1e-12),'Heat-source mapping conservation failed')
    out=solve(N,(rules['pitch_m'],rules['pitch_m'],rules['layer_height_m']),conductivity_w_mk,q,ambient_k)
    out['switching_events_per_s']=switching_events_per_s;out['mapped_joule_power_w']=total
    out['scope']+='; one-way RC Joule heat mapped conservatively to adjacent grid cells, driver/receiver dissipation excluded'
    return out

def viewer(result: '_EDAAny') -> '_EDAAny':
    from ..structured_viewer064 import html
    return html(result['shape'],result['spacing_m'],{'Temperature (K)':result['temperature_k'],'Temperature rise (K)':result['temperature_rise_k'],'Cell Joule power (W)':result['power_w']},title='Routed interconnect 3D thermal field')
