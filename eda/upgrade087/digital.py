"""Bounded timing/verification, vehicle data and reliability algorithms."""
from typing import Any as _EDAAny
import numpy as np
import math
from ..spec import require

def generated_clock(period: '_EDAAny',divide: 'int',multiply: 'int',phase: '_EDAAny',latency: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(period>0 and type(divide) is int and divide>0 and type(multiply) is int and multiply>0 and math.isfinite(phase) and math.isfinite(latency),"Clock definition")
    p=period*divide/multiply
    return dict(period=p,phase=(phase+latency)%p,absolute_phase=phase+latency)
def crosstalk_windows(victim: '_EDAAny',aggressors: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(len(victim)==2 and victim[0]<=victim[1],"Victim interval")
    out=[]
    for start,end,delta in aggressors:
        require(start<=end and delta>=0,"Aggressor interval")
        o=max(0,min(victim[1],end)-max(victim[0],start));out.append([o,delta if o>0 else 0.])
    return dict(overlap=out,worst_aligned_delay=sum(x[1] for x in out))
def recovery_removal(clock_edges: '_EDAAny',release_edges: '_EDAAny',recovery: '_EDAAny',removal: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    c=np.asarray(clock_edges,float);r=np.asarray(release_edges,float)
    require(c.ndim==r.ndim==1 and len(c)>=2 and np.all(np.diff(c)>0) and recovery>=0 and removal>=0,"Timing arcs")
    out=[]
    for t in r:
        k=np.searchsorted(c,t,side='right')
        require(0<k<len(c),"Release outside clock coverage")
        out.append([float(c[k]-t-recovery),float(t-c[k-1]-removal)])
    return dict(margins=out,violations=[i for i,r in enumerate(out) if min(r)<0])
def gate_enable(clock_rising: '_EDAAny',clock_falling: '_EDAAny',transitions: '_EDAAny',setup: '_EDAAny',hold: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(len(clock_rising)==len(clock_falling) and all(a<b for a,b in zip(clock_rising,clock_falling)) and setup>=0 and hold>=0,"Clock high intervals")
    out=[]
    for t in transitions:
        if any(a-setup<=t<=b+hold for a,b in zip(clock_rising,clock_falling)):out.append(t)
    return dict(unsafe_transitions=out)
def sva_eventually(trigger: '_EDAAny',response: '_EDAAny',min_delay: 'int',max_delay: 'int') -> 'dict[_EDAAny, _EDAAny]':
    require(len(trigger)==len(response) and all(x in (0,1) for x in trigger+response) and type(min_delay) is int and type(max_delay) is int and 0<=min_delay<=max_delay<=100000,"Bounded temporal assertion")
    fail=[];pending=[]
    for i,a in enumerate(trigger):
        if a and not any(response[i+min_delay:min(len(response),i+max_delay+1)]):
            (pending if i+max_delay>=len(response) else fail).append(i)
    return dict(failures=fail,pending=pending,passed=not fail and not pending)
def lbist(bits: '_EDAAny',width: 'int',polynomial: 'int',seed: 'int') -> '_EDAAny':
    require(type(width) is int and 2<=width<=64 and type(polynomial) is int and 0<polynomial<1<<width and type(seed) is int and 0<=seed<1<<width and len(bits)<=1000000,"Signature analyzer")
    mask=(1<<width)-1;r=seed
    for x in bits:
        require(x in (0,1),"Binary signature stream");feedback=((r>>(width-1))&1)^x;r=(r<<1)&mask
        if feedback:r^=polynomial
    return r
def scan_partition(cells: '_EDAAny',chains_per_domain: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(len(cells)<=100000 and len({c[0] for c in cells})==len(cells),"Scan IDs")
    out={}
    for d,k in chains_per_domain.items():require(type(k) is int and k>0,"Clock-domain chain count");out[d]=[[] for _ in range(k)]
    for name,d in cells:
        require(d in out,"Unknown scan clock");min(out[d],key=len).append(name)
    return out
def nvm_regions(capacity: 'int',regions: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(type(capacity) is int and capacity>0 and len(regions)<=100000,"NVM capacity")
    a=sorted(regions,key=lambda x:x[1]);end=0
    for name,start,size in a:
        require(type(start) is int and type(size) is int and size>0 and start>=end and start+size<=capacity,"Overlapping/out-of-range NVM blocks");end=start+size
    require(len({x[0] for x in a})==len(a),"Unique block IDs")
    return dict(valid=True,used=sum(x[2] for x in a),remaining=capacity-sum(x[2] for x in a))
def someip(service: '_EDAAny',method: '_EDAAny',client: '_EDAAny',session: '_EDAAny',payload: 'list[_EDAAny]',interface: 'int'=1,message_type: 'int'=0,return_code: 'int'=0) -> 'list[_EDAAny]':
    import struct
    for v in (service,method,client,session):require(type(v) is int and 0<=v<=65535,"SOME/IP uint16")
    for v in (interface,message_type,return_code):require(type(v) is int and 0<=v<=255,"SOME/IP uint8")
    require(type(payload) is list and len(payload)<=1000000 and all(type(x) is int and 0<=x<=255 for x in payload),"Payload bytes")
    raw=struct.pack('!HHIHHBBBB',service,method,len(payload)+8,client,session,1,interface,message_type,return_code)+bytes(payload)
    return list(raw)
def fault_tree_probability(probabilities: 'dict[_EDAAny, _EDAAny]',cutsets: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    """Exact independent-event union over minimal cut sets by inclusion-exclusion."""
    require(type(probabilities) is dict and all(0<=v<=1 for v in probabilities.values()) and 1<=len(cutsets)<=20,"Fault tree budget")
    import itertools
    sets=[set(x) for x in cutsets];require(all(s and s<=set(probabilities) for s in sets),"Cut-set references")
    sets=[s for i,s in enumerate(sets) if not any(t<s or (t==s and j<i) for j,t in enumerate(sets))]
    result=0.
    for k in range(1,len(sets)+1):
        for selection in itertools.combinations(sets,k):result+=(-1)**(k+1)*math.prod(probabilities[x] for x in set.union(*selection))
    return dict(probability=min(1,max(0,result)),minimal_cutsets=[sorted(s) for s in sets])
def weibull_fit(times: '_EDAAny',failures: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    from scipy.optimize import minimize
    t=np.asarray(times,float);f=np.asarray(failures,bool)
    require(t.ndim==1 and len(t)>=3 and f.shape==t.shape and np.all(np.isfinite(t)) and np.all(t>0) and f.sum()>=2,"Censored lifetime data")
    def nll(x: '_EDAAny') -> 'float':
        eta,beta=np.exp(x);z=np.log(t/eta);return float(np.sum(np.exp(np.clip(beta*z,-100,100)))-np.sum((math.log(beta)-math.log(eta)+(beta-1)*z)[f]))
    r=minimize(nll,[math.log(np.median(t)),0],method='L-BFGS-B',bounds=[(math.log(t.min())-10,math.log(t.max())+10),(-5,5)])
    require(r.success and np.isfinite(r.fun),"Weibull fit convergence");eta,beta=np.exp(r.x);return dict(scale=float(eta),shape=float(beta),negative_log_likelihood=float(r.fun),failures=int(f.sum()))
