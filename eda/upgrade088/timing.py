"""EDA clock-domain, timing exception and statistical analysis kernels."""
from typing import Any as _EDAAny
import math
import numpy as np
from ..spec import require

def cdc_reconvergence(nodes: '_EDAAny',edges: '_EDAAny',domains: '_EDAAny',synchronizers: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    """DAG propagation of unsynchronized source-domain identities."""
    require(len(nodes)==len(set(nodes)) and len(nodes)<=100000 and set(domains)<=set(nodes) and set(synchronizers)<=set(nodes),"CDC graph")
    ind={n:0 for n in nodes};parents={n:[] for n in nodes};children={n:[] for n in nodes}
    for a,b in edges:
        require(a in ind and b in ind and a!=b,"CDC edge");ind[b]+=1;parents[b].append(a);children[a].append(b)
    q=[n for n in nodes if ind[n]==0];tags={};viol=[];reconv=[]
    for n in q:
        inherited=set().union(*(tags[a] for a in parents[n])) if parents[n] else set()
        if n in domains:
            foreign=inherited-{domains[n]}
            if foreign and n not in synchronizers:viol.append(dict(node=n,source_domains=sorted(foreign),destination=domains[n]))
            tags[n]={domains[n]}
        else:
            tags[n]=inherited
            if len(inherited)>1:reconv.append(dict(node=n,domains=sorted(inherited)))
        for c in children[n]:
            ind[c]-=1
            if not ind[c]:q.append(c)
    require(len(q)==len(nodes),"CDC graph cycle")
    return dict(crossings=viol,reconvergence=reconv)
def exceptions(paths: '_EDAAny',async_groups: '_EDAAny',false_paths: '_EDAAny',multicycle: '_EDAAny') -> 'list[_EDAAny]':
    """Resolve explicit endpoint exceptions; no wildcard/SDC Tcl evaluation.
    Multicycle setup N implies hold N-1 unless explicit hold is supplied."""
    groups=[set(g) for g in async_groups];require(all(groups[i].isdisjoint(groups[j]) for i in range(len(groups)) for j in range(i)),"Overlapping async groups")
    result=[]
    for p in paths:
        a,b=p['from'],p['to'];lc,cc=p['launch_clock'],p['capture_clock']
        asynchronous=any(lc in g and cc in h for g in groups for h in groups if g is not h)
        false=[i for i,x in enumerate(false_paths) if x['from']==a and x['to']==b]
        multi=[x for x in multicycle if x['from']==a and x['to']==b];require(len(multi)<=1,"Conflicting multicycle")
        N=1 if not multi else multi[0]['setup'];hold=0 if not multi else multi[0].get('hold',N-1)
        require(type(N) is int and N>=1 and type(hold) is int and hold>=0,"Cycle semantics")
        result.append(dict(path=[a,b],excluded=bool(asynchronous or false),async_clock=asynchronous,false_path_indices=false,setup_cycles=N,hold_cycles=hold))
    return result
def latch_borrow(arrival: '_EDAAny',open_time: '_EDAAny',close_time: '_EDAAny',setup: '_EDAAny',next_deadline: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(open_time<close_time and setup>=0 and next_deadline>=close_time,"Latch constraints")
    latest=close_time-setup;borrow=max(0,arrival-open_time);return dict(borrow=borrow,slack=latest-arrival,downstream_budget=next_deadline-max(open_time,arrival),valid=arrival<=latest)
def delay_tail(samples: '_EDAAny',quantile: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    x=np.asarray(samples,float);require(x.ndim==1 and len(x)>=10 and np.isfinite(x).all() and 0<quantile<1,"Empirical timing sample")
    return dict(quantile=float(np.quantile(x,quantile,method='higher')),mean=float(x.mean()),std=float(x.std(ddof=1)),observations=len(x),scope="empirical non-Gaussian quantile; no extrapolation beyond sample")
def spatial_delay(voltage: '_EDAAny',temperature: '_EDAAny',nominal: '_EDAAny',reference_voltage: '_EDAAny',reference_temperature: '_EDAAny',voltage_coefficient: '_EDAAny',temperature_coefficient: '_EDAAny') -> '_EDAAny':
    v=np.asarray(voltage,float);t=np.asarray(temperature,float);d=np.asarray(nominal,float)
    require(v.shape==t.shape==d.shape and np.all(v>0) and np.all(t>0) and np.all(d>=0) and reference_voltage>0 and reference_temperature>0,"Spatial timing fields")
    r=d*(1+voltage_coefficient*(reference_voltage-v)+temperature_coefficient*(t-reference_temperature))
    require(np.all(r>=0) and np.isfinite(r).all(),"Nonphysical derate")
    return r.tolist()
def matched_timing(reference: '_EDAAny',actual: '_EDAAny',tolerance: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(set(reference)==set(actual) and len(reference)>0 and tolerance>=0,"Timing endpoint identity")
    diffs={k:actual[k]-v for k,v in reference.items()};return dict(maximum_absolute_error=max(abs(v) for v in diffs.values()),violations=sorted(k for k,v in diffs.items() if abs(v)>tolerance),differences=diffs)
def balanced_clock_tree(points: '_EDAAny',source: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    """Recursive median-split H-style tree with Manhattan branch locations."""
    p=np.asarray(points,float);s=np.asarray(source,float);require(p.ndim==2 and p.shape[1]==2 and 1<=len(p)<=10000 and s.shape==(2,) and np.isfinite(p).all() and np.isfinite(s).all(),"CTS points")
    lengths=np.zeros(len(p));edges=[]
    def split(ids: '_EDAAny',parent: '_EDAAny',distance: '_EDAAny') -> None:
        if len(ids)==1:
            i=ids[0];d=float(np.sum(abs(p[i]-parent)));edges.append([parent.tolist(),p[i].tolist()]);lengths[i]=distance+d;return
        axis=int(np.argmax(np.ptp(p[ids],axis=0)));order=ids[np.argsort(p[ids,axis],kind='stable')];mid=len(ids)//2
        center=np.median(p[ids],axis=0);dist=float(np.sum(abs(center-parent)));edges.append([parent.tolist(),center.tolist()])
        split(order[:mid],center,distance+dist);split(order[mid:],center,distance+dist)
    split(np.arange(len(p)),s,0.)
    return dict(edges=edges,leaf_length=lengths.tolist(),skew_length=float(np.ptp(lengths)),scope="geometric balanced clock tree; no buffer library or electrical skew signoff")
