"""Independent digital, layout, timing and RC original-profile reference cases."""
from typing import Any as _EDAAny
import math, itertools, hashlib, random
RECIPES={}
def add(f: '_EDAAny',p: '_EDAAny',fn: '_EDAAny',rtol: 'float'=1e-8,atol: 'float'=1e-14) -> None: RECIPES[f,p]=fn,rtol,atol
def cache(m: '_EDAAny',s: '_EDAAny',p: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    n=100
    k={'P02':s-1,'P03':80+s,'P04':39+s,'P07':30+s,'P10':60+s}[p]
    ids=list(range(n));selected=set(random.Random(570+s).sample(ids,k)) if p=='P07' else set(ids[:k])
    def digest(i: '_EDAAny',rev: '_EDAAny') -> '_EDAAny':return hashlib.sha256(f'partition {i}: compiled logic revision {rev}'.encode()).hexdigest()
    previous={str(i):digest(i,0) for i in ids}
    current={str(i):digest(i,0 if i in selected else 1) for i in ids}
    if p=='P10':
        for i in range(95,100):del current[str(i)]
        for i in range(100,107):current[str(i)]=digest(i,1)
    return dict(previous=previous,current=current),dict(reused=len(selected&set(map(int,current))),changed=len(current)-len(selected&set(map(int,current))))
for p in ('P02','P03','P04','P07','P10'):add('D08-F14',p,lambda m,s,p=p:cache(m,s,p))
def lut(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    combinations=[(n,k) for n in range(4,9) for k in range(2,n-1)]+[(n,1) for n in range(4,9)]
    n,k=combinations[s-1];ins=[f'x{i}' for i in range(n)]
    gates=[dict(id='a',op='AND' if k>1 else 'BUF',args=ins[:k]),dict(id='b',op='XOR',args=ins[k:]),dict(id='y',op='OR',args=['a','b'])]
    mask=sum(int(all(bits[:k]) or sum(bits[k:])%2==1)<<i for i,bits in enumerate(itertools.product((0,1),repeat=n)))
    return dict(net=dict(inputs=ins,gates=gates,outputs=['y']),k=n),dict(mask=mask,inputs=n,luts=1)
add('D08-F01','P05',lut)
def pack(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    n=10+s;ids=[f'm{i}' for i in range(n)];sz={k:[1.+i/10,2.+i%5] for i,k in enumerate(ids)}
    return dict(sizes=sz,positive_seq=ids,negative_seq=ids),dict(width=sum(v[0] for v in sz.values()),height=max(v[1] for v in sz.values()))
add('D09-F02','P05',pack)
def placement(m: '_EDAAny',s: '_EDAAny',composed: 'bool'=False) -> 'tuple[_EDAAny, ...]':
    n=10+s if not composed else 3;nodes=['L']+[f'm{i}' for i in range(n)]+['R']
    w=[1.]*(n+1) if not composed else [1.1,2.2,3.3+s*.1,4.4]
    total=sum(1/v for v in w);ratio=1/w[0]/total
    return dict(anchors={'L':[0.,0.],'R':[13.,2.]},free=nodes[1:-1],edges=[[a,b,v] for a,b,v in zip(nodes,nodes[1:],w)]),dict(first_x=13*ratio,first_y=2*ratio)
add('D09-F06','P05',placement);add('D09-F06','P09',lambda m,s:placement(m,s,True))
def wire(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    n=10+s;pts={f'p{i}':[float(i),2.*i] for i in range(n)}
    return dict(points=pts,nets=[list(pts)]),dict(hpwl=float(3*(n-1)))
add('D09-F11','P05',wire)
def swaps(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    return dict(positions=[[0.,0.],[2.7,0.],[1.35,0.]],nets=[[0,1]],passes=s),dict(hpwl=1.35)
add('D09-F19','P06',swaps)
def ladder(m: '_EDAAny',s: '_EDAAny',composed: 'bool'=False) -> 'tuple[_EDAAny, ...]':
    n=20+s if not composed else 4;r=[112.]*n if not composed else [53.,91.,112.+s,147.]
    c=[1.13e-12]*n if not composed else [2e-12,3e-12,1e-12,5e-12]
    return dict(resistances=r,capacitances=c),dict(delay_s=sum(c[i]*sum(r[:i+1]) for i in range(n)))
for f in ('D10-F16','D11-F10'):
    add(f,'P05',ladder);add(f,'P09',lambda m,s:ladder(m,s,True))
def timing(m: '_EDAAny',s: '_EDAAny',composed: 'bool'=False) -> 'tuple[_EDAAny, ...]':
    n=10+s
    if composed:
        edges=[['a','b',1.4],['a','c',2.6],['b','d',3.1],['c','d',3.7],['d','e',1.3+s*.1],['d','f',.3],['e','y',2.9],['f','y',1.1]]
        expect=max(1.4+3.1,2.6+3.7)+max(1.3+s*.1+2.9,.3+1.1)
    else:
        nodes=['a']+[f'n{i}' for i in range(n-1)]+['y'];edges=[[a,b,1.7] for a,b in zip(nodes,nodes[1:])]+[['a','y',1.3]];expect=n*1.7
    return dict(edges=edges,endpoint='y'),dict(arrival_ns=expect)
add('D11-F01','P05',timing);add('D11-F01','P09',lambda m,s:timing(m,s,True))
def jitter(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    n=20+s
    return dict(sigmas=[.137]*n,deterministic=.31,multiplier=2.7),dict(uncertainty_ns=.31+2.7*.137*math.sqrt(n))
add('D11-F05','P05',jitter)
def clock(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    n=250+10*s;period=13.1*3/2
    return dict(parent_period=13.1,divide=3,multiply=2,phase_ns=.71,edges=n),dict(period_ns=period,last_edge_ns=.71+(n-1)*period)
add('D11-F06','P06',clock)
def lookup(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    n=5+s;xs=[1+3*i/(n-1) for i in range(n)];ys=[2+7*i/(n-1) for i in range(n)]
    def f(x: '_EDAAny',y: '_EDAAny') -> '_EDAAny':return 1.3+.7*x+1.1*y+.31*x*y
    x,y=2.371,5.781
    return dict(slew=xs,load=ys,table=[[f(a,b) for b in ys] for a in xs],query=[x,y]),dict(delay=f(x,y))
add('D11-F08','P06',lookup)
def waveform(m: '_EDAAny',s: '_EDAAny',p: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    n=20+s if p=='P05' else 50+s if p=='P06' else 12+s
    duration=3.1 if p!='P10' else 2.9;I=1.31 if p!='P10' else 1.71;S=.43 if p!='P10' else .56;C=2.3;th=.41
    t=[duration*i/(n-1) for i in range(n)]
    return dict(times=t,currents=[I+S*x for x in t],capacitance=C,threshold=th),dict(crossing_s=2*C*th/(I+math.sqrt(I**2+2*S*C*th)),final_v=(I*duration+S*duration**2/2)/C)
for p in ('P05','P06','P10'):add('D11-F09',p,lambda m,s,p=p:waveform(m,s,p))
def scenarios(m: '_EDAAny',s: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    n=10+s;cases=[dict(name=f'corner{i}',arrival=1.7+i/10,required=2.1+i/20) for i in range(n)]
    val=.4-(n-1)/20
    return dict(scenarios=cases),dict(worst_slack=val,all_pass=val>=0)
add('D11-F12','P05',scenarios)
def ocv(m: '_EDAAny',s: '_EDAAny',p: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    n=20+s if p=='P05' else 10+s;d=1.27 if p=='P05' else 2.31;early=.81 if p=='P05' else .73;late=1.18 if p=='P05' else 1.29
    return dict(delays=[d]*n,early=early,late=late),dict(early_ns=n*d*early,late_ns=n*d*late)
for p in ('P05','P10'):add('D11-F13',p,lambda m,s,p=p:ocv(m,s,p))
def probability(m: '_EDAAny',s: '_EDAAny',composed: 'bool'=False) -> 'tuple[_EDAAny, ...]':
    n=5+s%8 if not composed else 6;ins=[f'x{i}' for i in range(n)];p=.17+.013*s
    if composed:
        gates=[dict(id='a',op='AND',args=ins[:3]),dict(id='b',op='AND',args=ins[3:]),dict(id='y',op='OR',args=['a','b'])]
        expected=1-(1-p**3)**2
    else:
        gates=[dict(id='y',op='OR',args=ins)];expected=1-(1-p)**n
    return dict(net=dict(inputs=ins,gates=gates,outputs=['y']),probabilities={i:p for i in ins}),dict(first_output_probability=expected)
add('D12-F07','P05',probability);add('D12-F07','P09',lambda m,s:probability(m,s,True))
