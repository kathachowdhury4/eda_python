"""Bounded digital/PCB/vehicle/reliability functions; explicit engineering contracts."""
from typing import Any as _EDAAny
import math
import numpy as np
from scipy.stats import norm
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from ..spec import require

def timing_covariance(delays: '_EDAAny',covariance: '_EDAAny',deadline: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    d=np.asarray(delays,float);C=np.asarray(covariance,float)
    require(d.ndim==1 and len(d)>0 and C.shape==(len(d),len(d)) and np.isfinite(d).all() and np.isfinite(C).all() and np.allclose(C,C.T) and np.min(np.linalg.eigvalsh(C))>=-1e-14,"Timing covariance")
    mean=float(d.sum());s=math.sqrt(max(0,float(C.sum())));return dict(mean=mean,sigma=s,yield_probability=float(norm.cdf((deadline-mean)/s)) if s>0 else float(mean<=deadline))
def aocv(depth: '_EDAAny',distance: '_EDAAny',depth_grid: '_EDAAny',distance_grid: '_EDAAny',derate: '_EDAAny') -> 'float':
    from scipy.interpolate import RegularGridInterpolator
    x=np.asarray(depth_grid,float);y=np.asarray(distance_grid,float);D=np.asarray(derate,float)
    require(len(x)>=2 and len(y)>=2 and np.all(np.diff(x)>0) and np.all(np.diff(y)>0) and D.shape==(len(x),len(y)) and np.isfinite(D).all() and np.all(D>0),"AOCV table")
    return float(RegularGridInterpolator((x,y),D,bounds_error=True)([[depth,distance]])[0])
def color_graph(vertices: '_EDAAny',edges: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    n=int(vertices);require(1<=n<=100000,"Graph budget")
    adj=[[] for _ in range(n)]
    for a,b in edges:
        require(type(a) is int and type(b) is int and 0<=a<n and 0<=b<n and a!=b,"Graph edge");adj[a].append(b);adj[b].append(a)
    c=[-1]*n
    for i in range(n):
        if c[i]>=0:continue
        c[i]=0;q=[i]
        for a in q:
            for b in adj[a]:
                if c[b]<0:c[b]=1-c[a];q.append(b)
                elif c[b]==c[a]:return dict(colorable=False,conflict=[a,b],colors=c)
    return dict(colorable=True,colors=c)
def antenna_ratio(gates: '_EDAAny',metal: '_EDAAny',limit: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    g=np.asarray(gates,float);m=np.asarray(metal,float);require(g.ndim==1 and m.shape==g.shape and np.all(g>0) and np.all(m>=0) and limit>0,"Antenna rule")
    r=np.cumsum(m)/g;return dict(ratios=r.tolist(),violations=np.flatnonzero(r>limit).tolist())
def sliding_density(mask: '_EDAAny',window: 'int',minimum: '_EDAAny',maximum: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    a=np.asarray(mask);require(a.ndim==2 and all(x in (0,1) for x in np.unique(a)) and type(window) is int and 1<=window<=min(a.shape) and 0<=minimum<=maximum<=1,"Density rule")
    p=np.pad(a.astype(float),((1,0),(1,0))).cumsum(0).cumsum(1);d=(p[window:,window:]-p[:-window,window:]-p[window:,:-window]+p[:-window,:-window])/window**2
    return dict(densities=d.tolist(),violations=np.argwhere((d<minimum)|(d>maximum)).tolist())
def network_schedule(frames: '_EDAAny',rate_bps: '_EDAAny',capacity_bytes: 'int') -> 'list[_EDAAny]':
    """FIFO nonpreemptive link; deterministic arrival ordering, byte queue drop."""
    require(rate_bps>0 and type(capacity_bytes) is int and capacity_bytes>0 and len(frames)<=100000,"Link parameters")
    queue=[];finish=0.;out=[];used=0
    last=-1.
    for arrival,size in frames:
        require(arrival>=last and type(size) is int and size>0,"Ordered arrivals and packet size");last=arrival
        queue=[(t,b) for t,b in queue if t>arrival];used=sum(b for t,b in queue)
        if used+size>capacity_bytes:out.append(dict(dropped=True,arrival=arrival));continue
        finish=max(finish,arrival)+8*size/rate_bps;queue.append((finish,size));out.append(dict(dropped=False,arrival=arrival,departure=finish,latency=finish-arrival))
    return out
def tsc_gate(arrival: '_EDAAny',length_bits: '_EDAAny',rate: '_EDAAny',cycle: '_EDAAny',windows: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(arrival>=0 and length_bits>0 and rate>0 and cycle>0 and len(windows)>0,"TSN gate parameters")
    t=length_bits/rate;base=math.floor(arrival/cycle)*cycle
    last=0.
    for lo,hi in windows:require(0<=last<=lo<hi<=cycle,"Sorted nonoverlapping gates");last=hi
    for lap in range(2):
        for lo,hi in windows:
            start=max(arrival,base+lap*cycle+lo)
            if start+t<=base+lap*cycle+hi:return dict(start=start,finish=start+t,wait=start-arrival)
    raise ValueError("No gate window large enough")
def com_pack(signals: '_EDAAny',size_bytes: 'int') -> 'list[_EDAAny]':
    require(type(size_bytes) is int and 1<=size_bytes<=64,"PDU size")
    out=mask=0
    for start,width,value in signals:
        require(type(start) is int and type(width) is int and type(value) is int and 0<=start and 1<=width<=64 and start+width<=8*size_bytes and 0<=value<1<<width,"Little-endian signal")
        m=((1<<width)-1)<<start;require(not(m&mask),"Overlapping signals");mask|=m;out|=value<<start
    return list(out.to_bytes(size_bytes,'little'))
def march_c(memory: 'int',stuck_zero: '_EDAAny'=None,stuck_one: '_EDAAny'=None) -> 'dict[_EDAAny, _EDAAny]':
    require(type(memory) is int and 1<=memory<=100000,"Memory budget")
    a=np.zeros(memory,dtype=np.uint8);faults=[]
    if stuck_zero is not None:require(0<=stuck_zero<memory,"Stuck zero address")
    if stuck_one is not None:require(0<=stuck_one<memory,"Stuck one address")
    def wr(i: '_EDAAny',b: '_EDAAny') -> None:a[i]=0 if i==stuck_zero else 1 if i==stuck_one else b
    def rd(i: '_EDAAny',b: '_EDAAny') -> None:
        if a[i]!=b:faults.append([i,b,int(a[i])])
    for i in range(memory):wr(i,0)
    for sequence in (range(memory),range(memory-1,-1,-1)):
        for i in sequence:rd(i,0);wr(i,1)
        for i in sequence:rd(i,1);wr(i,0)
    for i in range(memory):rd(i,0)
    return dict(faults=faults,detected=bool(faults))
def timing_deadlines(period: '_EDAAny',execution: '_EDAAny',deadline: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    p=np.asarray(period,float);c=np.asarray(execution,float);d=np.asarray(deadline,float)
    require(p.ndim==1 and 1<=len(p)<=100 and c.shape==p.shape==d.shape and np.all(c>0) and np.all(p>0) and np.all(d>0) and np.all(d<=p),"Constrained periodic tasks")
    order=np.argsort(p,kind='stable');response=np.zeros(len(p));ok=np.zeros(len(p),dtype=bool)
    for idx,i in enumerate(order):
        r=c[i]
        for _ in range(1000):
            new=c[i]+np.ceil(r/p[order[:idx]])@c[order[:idx]]
            if new>d[i] or abs(new-r)<1e-12:break
            r=new
        response[i]=new;ok[i]=new<=d[i]
    return dict(response=response.tolist(),schedulable=ok.tolist())
def fmeda(rates: '_EDAAny',detected_fraction: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    a=np.asarray(rates,float);p=np.asarray(detected_fraction,float);require(a.ndim==1 and a.shape==p.shape and np.all(a>=0) and np.all((p>=0)&(p<=1)) and a.sum()>0,"Failure mode input")
    detected=float(a@p);return dict(detected_rate=detected,undetected_rate=float(a.sum()-detected),diagnostic_coverage=detected/float(a.sum()))
def uncertainty(jacobian: '_EDAAny',covariance: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    J=np.asarray(jacobian,float);C=np.asarray(covariance,float);require(J.ndim==2 and C.shape==(J.shape[1],J.shape[1]) and np.allclose(C,C.T) and np.linalg.eigvalsh(C).min()>=-1e-12,"Uncertainty covariance")
    S=J@C@J.T;return dict(output_covariance=S.tolist(),standard_uncertainty=np.sqrt(np.maximum(0,S.diagonal())).tolist())
def moisture_slab(diffusivity: '_EDAAny',length: '_EDAAny',time: '_EDAAny',terms: 'int'=100) -> 'float':
    require(diffusivity>0 and length>0 and time>0 and type(terms) is int and 1<=terms<=10000,"Fick slab parameters")
    n=np.arange(1,2*terms,2);return float(1-8/np.pi**2*np.sum(np.exp(-n*n*np.pi**2*diffusivity*time/length**2)/(n*n)))
def td_modes(index: '_EDAAny',spacing: '_EDAAny',wavelength: '_EDAAny',modes: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    """Scalar weak-guidance 2D finite difference optical modes (Dirichlet boundary)."""
    n=np.asarray(index,float);require(n.ndim==2 and min(n.shape)>=4 and n.size<=40000 and np.all(n>0) and wavelength>0 and spacing>0 and 1<=modes<min(20,n.size),"Mode solver parameters")
    nx,ny=n.shape;q=np.arange(n.size).reshape(n.shape);a=np.r_[q[:-1].ravel(),q[:,:-1].ravel()];b=np.r_[q[1:].ravel(),q[:,1:].ravel()]
    from scipy.sparse import diags
    A=diags((2*np.pi/wavelength*n.ravel())**2-4/spacing**2)+coo_matrix((np.full(2*len(a),1/spacing**2),(np.r_[a,b],np.r_[b,a])),shape=(n.size,n.size)).tocsr()
    val,vec=eigsh(A,k=modes,which='LA');order=np.argsort(val)[::-1];val=val[order];vec=vec[:,order]
    require(np.all(val>0),"No propagating mode in requested set")
    res=np.linalg.norm(A@vec-vec*val,axis=0)/val
    require(np.max(res)<1e-7,"Optical eigenpair residual")
    return dict(effective_index=(np.sqrt(val)*wavelength/(2*np.pi)).tolist(),residual=res.tolist())
