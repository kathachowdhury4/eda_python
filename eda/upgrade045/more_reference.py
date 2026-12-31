"""Independent exact arithmetic, graph and lexical evidence oracles."""
from typing import Any as _EDAAny
import math,itertools
from collections import defaultdict,deque
from decimal import Decimal,localcontext
import numpy as np
import mpmath as mp
from scipy.optimize import linear_sum_assignment
from ..digital import eval_net,order
from ..ai import retrieve
from . import more as k
from .digital_reference import chain
def records(n: 'int'=1000) -> 'list[_EDAAny]':
    return [dict(id=f'R{i:04}',text=('clock thermal ' if i%2 else 'voltage timing ')+(' '.join(f'word{j}' for j in range(500)))) for i in range(n)]
def docs() -> 'list[_EDAAny]':
    return [dict(**d,allowed=i%3!=0,revision='r1' if i%5 else 'r0') for i,d in enumerate(records())]
NET=chain(256)
D={
'D01-F07':(k.free_flight,dict(particles=100000,tau=1e150,speed=1e150,seed=11),'Dimensionless seeded free-flight statistics'),
'D03-F25':(k.va,dict(g=1e150,c=1e150,vp=1e150,vn=1e-150,dvdt=-1e150),'Exact charge-conserving linear device stamp'),
'D11-F09':(k.ccs,dict(times=[0.,1.,2.],currents=[1.,1.,1.],capacitance=1.,threshold=1e-100),'Analytic monotone piecewise quadratic crossing'),
'D11-F13':(k.ocv,dict(delays=[1e16]+[1.]*9999,early=.9,late=1.1),'Accurate path-delay accumulation and derating'),
'D11-F01':(k.timing,dict(edges=[['n0','n1',1e16]]+[[f'n{i}',f'n{i+1}',1.] for i in range(1,9999)],endpoint='n9999'),'Exact rational critical-path propagation'),
'D11-F06':(k.clocks,dict(parent_period=1e-200,divide=1e-200,multiply=1e-300,phase_ns=0.,edges=10),'Exact generated-clock ratio and edge times'),
'D12-F17':(k.decap,dict(current=1e-200,duration=1e-200,max_droop=1e-300),'Wide-exponent decoupling-capacitance balance'),
'D13-F10':(k.debye,dict(eps_static=1e150,eps_infinity=1.,tau=1e-200,omega=1e-200),'Wide-exponent passive Debye transfer'),
'D14-F15':(k.dielectric,dict(es=1e150,einf=1.,tau=1e-200,f=1e-200),'Wide-exponent dielectric relaxation'),
'D14-F20':(k.farfield,dict(weights=[1e150,1.,-1e150],spacing=.5,wavelength=1.,angle_deg=90.),'Compensated coherent array sum and exact quadrature phase'),
'D10-F17':(k.dme,dict(arrival_a=1e150,arrival_b=1e150),'Cancellation-free two-sink zero-skew embedding'),
'D07-F18':(k.vt,dict(fast_delay=[1.]*15,slow_delay=[2.]*15,fast_leak=[3.]*15,slow_leak=[1.]*15,budget=21.),'Vectorized exact multi-Vt constrained assignment'),
'D09-F14':(k.regions,dict(anchors=[[float(i),0.] for i in range(200)],sites=[[float(i),0.] for i in range(200)],cell_regions=[str(i//10) for i in range(200)],site_regions=[str(i//10) for i in range(200)]),'Independent regional minimum-cost assignment decomposition'),
'D16-F07':(k.bitvector,dict(width=8),'Vectorized exhaustive modular arithmetic verification'),
'D16-F15':(k.transition,dict(net=NET,first={a:0 for a in NET['inputs']},second={a:1 for a in NET['inputs']},fault_node='n0',direction='rise'),'Two-vector fault propagation on incremental fanout'),
'D20-F01':(k.rag,dict(query='clock thermal',documents=docs(),revision='r1'),'Permission-filtered query-term inverted retrieval'),
'D20-F05':(k.diagnostics,dict(query='clock thermal',records=records(),limit=10),'Indexed query-term retrieval and bounded ranking'),
}
def close(a: '_EDAAny',b: '_EDAAny',rtol: 'float'=1e-9,atol: 'float'=0.) -> '_EDAAny':return np.asarray(a).shape==np.asarray(b).shape and bool(np.allclose(a,b,rtol=rtol,atol=atol))
def certify(fid: '_EDAAny',p: '_EDAAny',o: '_EDAAny') -> '_EDAAny':
    m=o['metrics']
    if fid=='D01-F07':
        # Seeded independent sampling of original exponential random variables.
        t=np.random.default_rng(p['seed']).exponential(p['tau'],p['particles']);scale=max(float(t.max()),np.finfo(float).tiny);z=t/scale
        mean=float(np.longdouble(z.mean())*np.longdouble(scale));disp=float(np.longdouble(mean)*p['speed']);se=float(np.longdouble(z.std())*scale*p['speed']/math.sqrt(len(t)))
        return close([m['mean_time_s'],m['mean_displacement_m'],m['standard_error_m']],[mean,disp,se],rtol=1e-10)
    if fid in ('D03-F25','D11-F13','D11-F01','D11-F06','D12-F17','D10-F17'):
        with localcontext() as ctx:
            ctx.prec=1000
            d=lambda x:Decimal.from_float(x) if type(x)is float else Decimal(x)
            if fid=='D03-F25':
                g,c,vp,vn,dvdt=[d(p[x]) for x in ('g','c','vp','vn','dvdt')];v=vp-vn;I=float(g*v+c*dvdt);q=float(c*v)
                return m['current_a']==I and m['charge_balance_c']==0 and o['terminal_current_a']==[I,-I] and o['terminal_charge_c']==[q,-q] and o['conductance_jacobian']==[[p['g'],-p['g']],[-p['g'],p['g']]] and o['charge_jacobian']==[[p['c'],-p['c']],[-p['c'],p['c']]]
            if fid=='D11-F13':
                z=sum(map(d,p['delays']),Decimal(0));return close([m['early_ns'],m['late_ns']],[float(z*d(p['early'])),float(z*d(p['late']))],rtol=2e-16)
            if fid=='D11-F01':
                edges=p['edges'];adj=defaultdict(list);indeg=defaultdict(int);nodes=set()
                for a,b,w in edges:adj[a].append((b,d(w)));indeg[b]+=1;nodes|={a,b}
                q=deque(a for a in nodes if indeg[a]==0);arr={a:Decimal(0) for a in q}
                while q:
                    a=q.popleft()
                    for b,w in adj[a]:
                        arr[b]=max(arr.get(b,Decimal('-Infinity')),arr[a]+w);indeg[b]-=1
                        if indeg[b]==0:q.append(b)
                return set(arr)==set(o['arrivals_ns']) and all(close(o['arrivals_ns'][a],float(v),rtol=2e-16) for a,v in arr.items()) and close(m['arrival_ns'],float(arr[p['endpoint']]),rtol=2e-16)
            if fid=='D11-F06':
                T=d(p['parent_period'])*d(p['divide'])/d(p['multiply']);v=[float(d(p['phase_ns'])+i*T) for i in range(p['edges'])]
                return close(m['period_ns'],float(T),rtol=1e-12) and close(o['edges_ns'],v,rtol=1e-12) and m['last_edge_ns']==o['edges_ns'][-1]
            if fid=='D12-F17':
                return close(m['required_cap_f'],float(d(p['current'])*d(p['duration'])/d(p['max_droop'])),rtol=1e-12)
            if fid=='D10-F17':
                a=list(map(d,p['sink_a']));b=list(map(d,p['sink_b']));q=list(map(d,o['merge']));A=d(p['arrival_a']);B=d(p['arrival_b']);D=d(p['delay_per_length']);u=sum(abs(x-y) for x,y in zip(a,q));v=sum(abs(x-y) for x,y in zip(b,q));dist=sum(abs(x-y) for x,y in zip(a,b))
                # Geometry must realize the exact shortest-path delay to rounding tolerance.
                return close(m['total_length'],float(dist)) and close(float(u+v),float(dist)) and abs(float(A-B+(u-v)*D))<=1e-8*max(1.,float(dist*D)) and m['skew']<=1e-8*max(1.,float(dist*D))
    if fid=='D11-F09':
        with mp.workdps(90):
            q=mp.mpf(p['capacitance'])*p['threshold'];times=list(map(mp.mpf,p['times']));I=list(map(mp.mpf,p['currents']));charge=mp.mpf(0);cross=None
            for a,b,i,j in zip(times,times[1:],I,I[1:]):
                dt=b-a;delta=(i+j)*dt/2
                if cross is None and charge+delta>=q:
                    w=q-charge
                    # Direct quadratic root via independent high precision formula.
                    if i==j:root=w/i
                    else:root=2*w/(i+mp.sqrt(i*i+2*(j-i)*w/dt))
                    cross=a+root
                charge+=delta
            return cross is not None and close(m['crossing_s'],float(cross),rtol=1e-8) and close(m['final_v'],float(charge/p['capacitance']),rtol=1e-9)
    if fid in ('D13-F10','D14-F15'):
        with mp.workdps(100):
            if fid=='D13-F10':es,ei,tau,omega=[mp.mpf(p[x]) for x in ('eps_static','eps_infinity','tau','omega')];z=ei+(es-ei)/(1+mp.j*tau*omega);a,b=m['real'],-m['loss']
            else:es,ei,tau,f=[mp.mpf(p[x]) for x in ('es','einf','tau','f')];z=ei+(es-ei)/(1+2*mp.j*mp.pi*tau*f);a,b=m['real_epsilon'],m['imag_epsilon']
            return close([a,b],[float(z.real),float(z.imag)],rtol=1e-9)
    if fid=='D14-F20':
        # Arbitrary-precision coherent sum, exact quadrature angles.
        with mp.workdps(400+max(0,int(math.log10(p['spacing']))-int(math.log10(p['wavelength'])))):
            angle=mp.mpf(p['angle_deg'])%360;c=mp.mpf(0) if angle in (90,270) else mp.cos(angle*mp.pi/180);phase=2*mp.pi*mp.mpf(p['spacing'])/p['wavelength']*c
            a=mp.fsum(mp.mpf(w)*mp.exp(mp.j*phase*i) for i,w in enumerate(p['weights']));tot=mp.fsum(abs(mp.mpf(w)) for w in p['weights']);ref=float((abs(a)/tot)**2)
            return close(m['normalized_power'],ref,rtol=1e-7,atol=0)
    if fid=='D07-F18':
        def val(q: '_EDAAny') -> 'tuple[_EDAAny, ...]':
            d=sum((p['slow_delay'] if v else p['fast_delay'])[i] for i,v in enumerate(q));l=sum((p['slow_leak'] if v else p['fast_leak'])[i] for i,v in enumerate(q));return l,d
        q=o['assignment'];l,d=val(q);ref=min((val(q)[0] for q in itertools.product((0,1),repeat=len(q)) if val(q)[1]<=p['budget']),default=math.inf)
        return len(q)==len(p['fast_delay']) and all(v in (0,1) for v in q) and d<=p['budget'] and math.isclose(m['delay'],d,rel_tol=1e-9) and math.isclose(m['leakage'],l,rel_tol=1e-9) and math.isclose(l,ref,rel_tol=1e-9)
    if fid=='D09-F14':
        A=np.asarray(p['anchors']);S=np.asarray(p['sites']);q=o['assignment'];cost=abs(A[:,None,:]-S[None,:,:]).sum(2);cost[np.not_equal.outer(p['cell_regions'],p['site_regions'])]=np.inf;ii,jj=linear_sum_assignment(cost)
        return len(q)==len(A)==len(set(q)) and all(p['cell_regions'][i]==p['site_regions'][j] for i,j in enumerate(q)) and close(o['positions'],S[q]) and math.isclose(m['cost'],cost[ii,jj].sum(),abs_tol=1e-9,rel_tol=1e-9)
    if fid=='D16-F07':
        n=1<<p['width'];return m['checked']==n*n and m['equivalent']==all((a+b)%n==(b+a)%n for a in range(n) for b in range(n))
    if fid=='D16-F15':
        net=p['net'];target=dict(net,outputs=[p['fault_node']]);v0=eval_net(target,p['first'])[p['fault_node']];v1=eval_net(target,p['second'])[p['fault_node']];a=(v0,v1)==((0,1) if p['direction']=='rise' else (1,0));good=eval_net(net,p['second']);bad=eval_net(net,p['second'],fault=(p['fault_node'],v0)) if a else good
        return m['activated']==a and m['detected']==(good!=bad) and o['good']==good and o['faulty']==bad
    if fid=='D20-F01':
        docs=[dict(id=d['id'],text=d['text']) for d in p['documents'] if d['allowed'] is True and d['revision']==p['revision']];hit=retrieve(p['query'],docs);ref='\n'.join(f"[{d['id']}] {d['text']}" for d in hit) if hit else 'No authorized evidence.'
        return m['sources']==len(hit) and m['abstained']==(not hit) and o['citations']==[d['id'] for d in hit] and o['answer']==ref
    if fid=='D20-F05':
        hit=retrieve(p['query'],p['records'],p['limit']);return m['top_id']==(hit[0]['id'] if hit else None) and m['matches']==len(hit) and o['sources']==hit
    raise KeyError(fid)
