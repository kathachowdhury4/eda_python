"""Numerically robust engineering kernels and exact bounded verification routines."""
from typing import Any as _EDAAny
import math,re,heapq
from fractions import Fraction
from collections import defaultdict,deque,Counter
import numpy as np
import mpmath as mp
from scipy.optimize import linear_sum_assignment
from ..spec import result,require,positive,nonnegative
from ..digital import GATES
from ..ai import tokens
from .digital import order

def free_flight(particles: '_EDAAny',tau: '_EDAAny',speed: '_EDAAny',seed: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(tau=tau);nonnegative(speed=speed);require(1<=particles<=100000,'particle bound')
    z=np.random.default_rng(seed).standard_exponential(particles)
    scale=np.longdouble(tau)*np.longdouble(speed)
    return result(dict(mean_displacement_m=float(z.mean()*scale),mean_time_s=float(z.mean()*np.longdouble(tau)),standard_error_m=float(z.std()*scale/math.sqrt(particles))))

def va(source: '_EDAAny',g: '_EDAAny',c: '_EDAAny',vp: '_EDAAny',vn: '_EDAAny',dvdt: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(g=g,c=c);require(re.sub(r'\s+','',source)=='I(p,n)<+g*V(p,n)+ddt(c*V(p,n));','restricted Verilog-A statement')
    G,C,Vp,Vn,D=map(Fraction,(g,c,vp,vn,dvdt));v=Vp-Vn;i=float(G*v+C*D);q=float(C*v)
    return result(dict(current_a=i,charge_balance_c=0.),terminal_current_a=[i,-i],terminal_charge_c=[q,-q],conductance_jacobian=[[g,-g],[-g,g]],charge_jacobian=[[c,-c],[-c,c]])

def ccs(times: '_EDAAny',currents: '_EDAAny',capacitance: '_EDAAny',threshold: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(capacitance=capacitance,threshold=threshold);require(2<=len(times)==len(currents)<=10000 and min(currents)>=0 and all(a<b for a,b in zip(times,times[1:])),'waveform')
    t=np.asarray(times,dtype=np.longdouble);i=np.asarray(currents,dtype=np.longdouble);dt=np.diff(t);charge=(i[:-1]+i[1:])*dt/2
    cum=np.r_[np.longdouble(0),np.cumsum(charge)];q=np.longdouble(capacitance)*threshold
    require(cum[-1]>=q,'threshold not reached');j=max(0,int(np.searchsorted(cum,q,side='left'))-1)
    w=(q-cum[j])/dt[j];a=i[j];d=i[j+1]-a
    z=2*w/(a+np.sqrt(max(np.longdouble(0),a*a+2*d*w))) if w else 0.
    return result(dict(crossing_s=float(t[j]+z*dt[j]),final_v=float(cum[-1]/capacitance)))

def ocv(delays: '_EDAAny',early: '_EDAAny',late: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(early=early,late=late);require(early<=late and 1<=len(delays)<=10000 and min(delays)>=0,'derating')
    a=sum(map(Fraction,delays),Fraction(0));return result(dict(early_ns=float(Fraction(early)*a),late_ns=float(Fraction(late)*a)))

def timing(edges: '_EDAAny',endpoint: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(0<len(edges)<=10000,'timing graph');nodes=set();out=defaultdict(list);indegree=Counter()
    for a,b,d in edges:
        nonnegative(delay=d);nodes.update((a,b));out[a].append((b,Fraction(d)));indegree[b]+=1
    require(endpoint in nodes,'timing endpoint');q=deque(sorted(n for n in nodes if indegree[n]==0));arrival={n:Fraction(0) for n in q};visited=0
    while q:
        a=q.popleft();visited+=1
        for b,d in out[a]:
            v=arrival[a]+d
            if b not in arrival or v>arrival[b]:arrival[b]=v
            indegree[b]-=1
            if not indegree[b]:q.append(b)
    require(visited==len(nodes),'timing cycle');v={k:float(w) for k,w in arrival.items()}
    return result(dict(arrival_ns=v[endpoint]),arrivals_ns=v)

def clocks(parent_period: '_EDAAny',divide: '_EDAAny',multiply: '_EDAAny',phase_ns: '_EDAAny',edges: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(parent_period=parent_period,divide=divide,multiply=multiply);require(1<=edges<=10000,'edges')
    T=Fraction(parent_period)*Fraction(divide)/Fraction(multiply);P=Fraction(phase_ns);y=[float(P+i*T) for i in range(edges)]
    return result(dict(period_ns=float(T),last_edge_ns=y[-1]),edges_ns=y)

def decap(current: '_EDAAny',duration: '_EDAAny',max_droop: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(current=current,duration=duration);positive(max_droop=max_droop)
    return result(dict(required_cap_f=float(np.longdouble(current)*np.longdouble(duration)/np.longdouble(max_droop))))

def _debye(es: '_EDAAny',ei: '_EDAAny',t: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    d=np.longdouble(es)-np.longdouble(ei);t=np.longdouble(t)
    if t<=1:r=d/(1+t*t);loss=r*t
    else:q=1/t;loss=d*q/(1+q*q);r=loss*q
    return float(np.longdouble(ei)+r),float(loss)
def debye(eps_static: '_EDAAny',eps_infinity: '_EDAAny',tau: '_EDAAny',omega: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(eps_infinity=eps_infinity,tau=tau);nonnegative(omega=omega);require(eps_static>=eps_infinity,'passive Debye')
    r,l=_debye(eps_static,eps_infinity,np.longdouble(tau)*np.longdouble(omega))
    return result(dict(real=r,loss=l))
def dielectric(es: '_EDAAny',einf: '_EDAAny',tau: '_EDAAny',f: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(es=es,einf=einf,tau=tau,f=f);require(es>=einf,'passive Debye')
    r,l=_debye(es,einf,2*np.longdouble(math.pi)*np.longdouble(f)*np.longdouble(tau))
    return result(dict(real_epsilon=r,imag_epsilon=-l))

def farfield(weights: '_EDAAny',spacing: '_EDAAny',wavelength: '_EDAAny',angle_deg: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(spacing=spacing,wavelength=wavelength);require(1<=len(weights)<=10000 and any(w!=0 for w in weights),'array weights')
    scale=max(map(abs,weights));a=np.asarray(weights,dtype=np.longdouble)/np.longdouble(scale)
    # Exact quadrature axes; arbitrary precision reduction for electrically huge spacings.
    angle=Fraction(angle_deg)%360
    if angle in (90,270):p=0.
    else:
        mag=max(0,int(math.log10(spacing))-int(math.log10(wavelength)));prec=max(80,mag+90)
        with mp.workdps(prec):
            theta=mp.mpf(angle.numerator)/angle.denominator*mp.pi/180
            p=float(mp.fmod(2*mp.pi*mp.mpf(spacing)/wavelength*mp.cos(theta),2*mp.pi))
    if p==0.:real=math.fsum(float(x) for x in a);imag=0.
    else:
        phi=np.remainder(np.arange(len(a),dtype=np.longdouble)*np.longdouble(p),np.longdouble(2*math.pi))
        real=math.fsum(float(x) for x in a*np.cos(phi));imag=math.fsum(float(x) for x in a*np.sin(phi))
    norm=math.fsum(float(abs(x)) for x in a)
    return result(dict(normalized_power=(math.hypot(real,imag)/norm)**2))

def dme(sink_a: '_EDAAny',sink_b: '_EDAAny',arrival_a: '_EDAAny',arrival_b: '_EDAAny',delay_per_length: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(delay_per_length=delay_per_length);require(len(sink_a)==len(sink_b)==2,'sinks')
    a=list(map(Fraction,sink_a));b=list(map(Fraction,sink_b));A,B,D=map(Fraction,(arrival_a,arrival_b,delay_per_length))
    d=sum(abs(x-y) for x,y in zip(a,b));x=(d+(B-A)/D)/2;require(0<=x<=d,'no shortest-path zero-skew merge')
    m=a.copy();remain=x
    for i in range(2):
        s=min(remain,abs(b[i]-m[i]));m[i]+=s if b[i]>=m[i] else -s;remain-=s
    return result(dict(skew=float(abs(A+x*D-B-(d-x)*D)),total_length=float(d)),merge=list(map(float,m)))

def vt(fast_delay: '_EDAAny',slow_delay: '_EDAAny',fast_leak: '_EDAAny',slow_leak: '_EDAAny',budget: '_EDAAny') -> 'dict[str, _EDAAny]':
    n=len(fast_delay);require(1<=n<=15 and all(len(x)==n and min(x)>=0 for x in (fast_delay,slow_delay,fast_leak,slow_leak)),'cell library');positive(budget=budget)
    q=(np.arange(1<<n)[:,None]>>np.arange(n-1,-1,-1))&1
    d=np.sum(np.where(q,slow_delay,fast_delay),axis=1);l=np.sum(np.where(q,slow_leak,fast_leak),axis=1);ids=np.flatnonzero(d<=budget);require(len(ids)>0,'infeasible delay')
    i=int(ids[np.argmin(l[ids])]);return result(dict(leakage=l[i],delay=d[i]),assignment=q[i])

def regions(anchors: '_EDAAny',sites: '_EDAAny',cell_regions: '_EDAAny',site_regions: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(anchors)==len(cell_regions)<=len(sites)==len(site_regions)<=200 and all(len(p)==2 for p in anchors+sites) and len({tuple(p) for p in sites})==len(sites),'region bounds')
    A=np.asarray(anchors);S=np.asarray(sites);cells=defaultdict(list);loc=defaultdict(list)
    for i,r in enumerate(cell_regions):cells[r].append(i)
    for i,r in enumerate(site_regions):loc[r].append(i)
    assignment=np.empty(len(A),dtype=int)
    for r,ix in cells.items():
        j=loc[r];require(len(j)>=len(ix),'region capacity')
        if len(ix)==len(j)==1:assignment[ix[0]]=j[0];continue
        cost=np.abs(A[ix,None,:]-S[None,j,:]).sum(2);ii,jj=linear_sum_assignment(cost);assignment[np.asarray(ix)[ii]]=np.asarray(j)[jj]
    return result(dict(cost=np.abs(A-S[assignment]).sum(),placed=len(A)),assignment=assignment,positions=S[assignment])

def bitvector(width: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=width<=8,'exhaustive width limit');n=1<<width;x=np.arange(n,dtype=np.uint16)
    # Every ordered input pair evaluated using vectorized fixed-width modular addition.
    a=(x[:,None]+x[None,:])&(n-1);b=(x[None,:]+x[:,None])&(n-1)
    return result(dict(equivalent=bool(np.array_equal(a,b)),checked=n*n))

def transition(net: '_EDAAny',first: '_EDAAny',second: '_EDAAny',fault_node: '_EDAAny',direction: '_EDAAny') -> 'dict[str, _EDAAny]':
    seq=order(net);require(direction in ('rise','fall'),'fault direction');require(set(first)==set(second)==set(net['inputs']) and all(v in (0,1) for v in list(first.values())+list(second.values())),'binary inputs')
    a=dict(first);b=dict(second)
    for g in seq:
        f=GATES[g['op']];a[g['id']]=int(f([a[i] for i in g['args']]));b[g['id']]=int(f([b[i] for i in g['args']]))
    require(fault_node in a,'unknown fault node');active=(a[fault_node],b[fault_node])==((0,1) if direction=='rise' else (1,0));good={o:b[o] for o in net['outputs']};bad=b.copy()
    if active:
        bad[fault_node]=a[fault_node];changed={fault_node}
        for g in seq:
            if g['id']==fault_node:continue
            if any(i in changed for i in g['args']):
                v=int(GATES[g['op']]([bad[i] for i in g['args']]))
                if v!=b[g['id']]:bad[g['id']]=v;changed.add(g['id'])
    faulty={o:bad[o] for o in net['outputs']}
    return result(dict(detected=good!=faulty,activated=active),good=good,faulty=faulty)

def _retrieve(query: '_EDAAny',docs: '_EDAAny',limit: '_EDAAny') -> 'list[_EDAAny]':
    require(isinstance(query,str) and 0<len(query)<=1000 and 1<=limit<=10,'query bounds')
    qs=Counter(tokens(query));require(qs,'empty query tokens');wanted=set(qs);df=Counter();counts=[]
    for d in docs:
        t=Counter(w for w in tokens(d['text']) if w in wanted);counts.append(t);df.update(t.keys())
    w={k:c*math.log((len(docs)+1)/(df[k]+1)+1) for k,c in qs.items()}
    # Preserve original summation order and deterministic ranking.
    scored=[]
    for d,t in zip(docs,counts):
        score=sum(min(3,t.get(k,0))*c*math.log((len(docs)+1)/(df[k]+1)+1) for k,c in qs.items())
        if score>0:scored.append((score,d))
    return [{**d,'score':round(v,4)} for v,d in heapq.nsmallest(limit,scored,key=lambda q:(-q[0],q[1]['id']))]
def rag(query: '_EDAAny',documents: '_EDAAny',revision: '_EDAAny') -> 'dict[str, _EDAAny]':
    docs=[dict(id=d['id'],text=d['text']) for d in documents if d['allowed'] is True and d['revision']==revision];require(len(docs)<=1000 and len({d['id'] for d in docs})==len(docs),'document scope');hits=_retrieve(query,docs,5)
    return result(dict(sources=len(hits),abstained=not hits),citations=[d['id'] for d in hits],answer='\n'.join(f"[{d['id']}] {d['text']}" for d in hits) if hits else 'No authorized evidence.')
def diagnostics(query: '_EDAAny',records: '_EDAAny',limit: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(records)<=1000 and all(isinstance(r,dict) and set(r)=={'id','text'} and isinstance(r['id'],str) and isinstance(r['text'],str) and 1<=len(r['text'])<=5000 for r in records) and len({r['id'] for r in records})==len(records),'record schema')
    hits=_retrieve(query,records,limit);return result(dict(top_id=hits[0]['id'] if hits else None,matches=len(hits)),sources=hits)
