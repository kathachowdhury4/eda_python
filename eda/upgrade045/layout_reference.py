"""Independent feasibility, geometry and optimality oracles for physical design."""
from typing import Any as _EDAAny
import math,itertools
from collections import Counter,deque
from decimal import Decimal,localcontext
from fractions import Fraction
import numpy as np
from scipy.optimize import linprog
from ..wave5_layout import pack,anneal as core_anneal,force as core_force,wirelength,overlap
from ..wave5_extra import hierarchy as core_hierarchy
from ..asic_fpga_advanced import clb as core_clb
from . import layout as k
def hier() -> 'dict[_EDAAny, _EDAAny]':
    c={f'C{i}':dict(rects=[],instances=[dict(cell=f'C{i+1}',offset=[0,0])]*2) for i in range(15)}
    c['C15']=dict(rects=[],instances=[]);c['C0']['rects']=[dict(layer=2,box=[0,0,1,1])]
    return c
N=50
EDGES=[[i,i+1,20.,1.] for i in range(N-1)]+[[i,(i+2)%N,20.,3.] for i in range(N)]+[[i,(i+3)%N,20.,4.] for i in range(N)]
SIZES=[[3+i%4,2+i%5] for i in range(20)]
D={
'D08-F03':(k.clb,dict(luts=[dict(name=f'L{i}',inputs=[f'p{i}']) for i in range(1000)],luts_per_clb=1,pins_per_clb=1),'Bitset pin budgets and indexed first-fit clustering'),
'D09-F03':(k.bstar,dict(sizes=[[3,1]]*20,left=[-1]*20,right=list(range(1,20))+[-1]),'Sorted contour interval gap sweep'),
'D09-F04':(k.anneal,dict(sizes=SIZES,columns=50,steps=100,seed=3),'Memoized bitset bottom-left annealing'),
'D09-F05':(k.analytic,dict(positions=[[i%8+1.,i//8+1.] for i in range(24)],sizes=[[1.,1.]]*24,nets=[[i,i+1] for i in range(23)],width=10.,height=8.,steps=50),'Analytic Jacobian mixed-size analytical placement'),
'D09-F07':(k.force,dict(positions=[[i%10+1.,i//10+1.] for i in range(100)],edges=[[i,i+1] for i in range(99)],width=12.,height=12.,steps=40,spring=.2,repulsion=.05),'Vectorized pair-force integration'),
'D09-F08':(k.density_field,dict(density=[[1e150]*128 for _ in range(128)]),'Scaled real FFT electrostatic Poisson solve'),
'D09-F15':(k.spectral,dict(adjacency=[[0.,1e-200,0.,0.],[1e-200,0.,1e-200,0.],[0.,1e-200,0.,1e-200],[0.,0.,1e-200,0.]]),'Scale-invariant Fiedler eigensolve'),
'D09-F20':(k.multirow,dict(sizes=SIZES,columns=50,rows=50),'Bitset multi-row legalizer'),
'D10-F06':(k.flow,dict(vertices=N,edge_specs=EDGES,commodities=[[0,N-1,1.]]*20),'Sparse multi-commodity flow LP'),
'D10-F07':(k.negotiate,dict(rows=80,cols=80,nets=[[[i,0],[i,79]] for i in range(20)],capacity=1,iterations=5,history_weight=2.),'A-star historical congestion negotiation'),
'D08-F11':(k.negotiate,dict(rows=80,cols=80,nets=[[[i,0],[i,79]] for i in range(20)],capacity=1,iterations=5,history_weight=2.),'A-star negotiated FPGA resource routing'),
'D10-F08':(k.ripup,dict(rows=80,cols=80,start=[0,0],goal=[79,79],old_path=[[0,0],[79,79]],blocked=[]),'Heuristic shortest-path transactional reroute'),
'D10-F15':(k.layers,dict(allowed=[list(range(10))]*1000,costs=[[float(x+1) for x in range(10)]]*1000,via_cost=3.),'Ranked backpointer min-plus layer assignment'),
'D10-F19':(k.useful_skew,dict(clocks=100,lower=[-1.]*99,upper=[1.]*99,edges_spec=[[i,i+1] for i in range(99)]),'Sparse clock-skew LP and zero-skew certificate'),
'D18-F01':(k.hierarchy,dict(cells=hier(),top='C0'),'Memoized hierarchy expansion with recursion and size guards'),
'D18-F18':(k.panel,dict(panel_w=1.,panel_h=1.,board_w=.1,board_h=.1,gap=0.,margin=0.),'Exact binary-rational panel and kerf constraints'),
'D18-F25':(k.bga,dict(pitch=1e150,diameter=1e-150,min_clearance=1e150),'Exact clearance threshold predicate'),
'D12-F18':(k.straps,dict(current=1e150,length=1e150,rho=1e150,thickness=1e150,width=1e150,max_drop=1e150,max_j=1e150,max_straps=100),'Exact minimum parallel-strap count and scaled drop'),
'D12-F19':(k.islands,dict(cost_low=[1.]*12,cost_high=[2.]*12,edges_spec=[[i,j] for i in range(12) for j in range(i)],crossing_penalty=.5),'Vectorized exact binary voltage-domain enumeration'),
'D12-F20':(k.power_pareto,dict(points=[[i,2000-i,1.] for i in range(2000)],max_delay=2001.),'Fenwick-tree three-objective Pareto frontier'),
}
def close(a: '_EDAAny',b: '_EDAAny',rtol: 'float'=1e-8,atol: 'float'=1e-10) -> '_EDAAny':return np.asarray(a).shape==np.asarray(b).shape and bool(np.allclose(a,b,rtol=rtol,atol=atol))
def geometry(p: '_EDAAny',placements: '_EDAAny',cols: '_EDAAny'=None,rows: '_EDAAny'=None) -> 'bool':
    if len(placements)!=len(p['sizes']):return False
    for (x,y,w,h),(a,b) in zip(placements,p['sizes']):
        if (w,h)!=(a,b) or min(x,y)<0 or (cols is not None and x+w>cols) or (rows is not None and y+h>rows):return False
    return not any(overlap(a,b) for a,b in itertools.combinations(placements,2))
def hpwl(pos: '_EDAAny',nets: '_EDAAny') -> '_EDAAny':return sum(sum(max(pos[i][d] for i in net)-min(pos[i][d] for i in net) for d in (0,1)) for net in nets)
def certify(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]') -> '_EDAAny':
    m=o['metrics']
    handler = _REFERENCE_STRATEGIES.get(fid)
    if handler is not None:
        return handler(fid, p, o, m)
    raise KeyError(fid)


def _certify_d08_f03(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    ref=core_clb(**p);return o['groups']==ref['groups'] and m['clbs']==ref['metrics']['clbs']


def _certify_d09_f03_d09_f04_d09_f20(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    q=o['placements'];n=len(q);width=p.get('columns')
    if not geometry(p,q,width,p.get('rows')):return False
    h=max(y+d for x,y,w,d in q)
    if fid=='D09-F04':
        # Independent reproduction of seeded optimization with scalar packing.
        ref=core_anneal(**p);return m['height']==h and m['area']==h*width and h<=ref['metrics']['height']
    if fid=='D09-F20':return m['legal'] and m['occupied_area']==sum(w*h for w,h in p['sizes']) and q==pack(p['sizes'],sorted(range(n),key=lambda i:-p['sizes'][i][1]),width)
    # B-star parent x and minimal feasible y against already placed nodes.
    todo=[(0,0)];seen=[]
    while todo:
        i,x=todo.pop();a,b,w,d=q[i]
        if a!=x:return False
        y=0
        while True:
            hit=[s for s in seen if overlap([x,y,w,d],s)]
            if not hit:break
            y=max(t[1]+t[3] for t in hit)
        if b!=y:return False
        seen.append(q[i])
        if p['right'][i]!=-1:todo.append((p['right'][i],x))
        if p['left'][i]!=-1:todo.append((p['left'][i],x+w))
    return m['area']==max(a+w for a,b,w,d in q)*h


def _certify_d09_f05(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    q=np.asarray(o['positions']);s=np.asarray(p['sizes']);W=np.array([p['width'],p['height']]);bounds=(s/2,W-s/2)
    if not (m['in_bounds'] and np.all(q>=bounds[0]-1e-8) and np.all(q<=bounds[1]+1e-8)):return False
    def energy(a: '_EDAAny') -> '_EDAAny':
        e=sum(sum((a[i]-a[j])**2) for net in p['nets'] for i,j in zip(net,net[1:]))
        for i in range(len(a)):
            for j in range(i):
                d=np.maximum(0,(s[i]+s[j])/2-np.abs(a[i]-a[j]));e+=50*(d[0]*d[1])**2
        return e
    return math.isclose(m['energy'],energy(q),rel_tol=1e-8,abs_tol=1e-10) and energy(q)<=energy(np.clip(p['positions'],*bounds))+1e-8 and math.isclose(m['hpwl'],hpwl(q,p['nets']),rel_tol=1e-8,abs_tol=1e-10)


def _certify_d09_f07(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    ref=core_force(**p);return m['in_bounds'] and close(o['positions'],ref['positions'],rtol=1e-7) and math.isclose(m['hpwl'],hpwl(o['positions'],p['edges']),rel_tol=1e-8,abs_tol=1e-10)


def _certify_d09_f08(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    q=np.asarray(p['density'],float);scale=max(float(q.max()),np.finfo(float).tiny);q=q/scale;q-=q.mean();ky=2*math.pi*np.fft.fftfreq(q.shape[0]);kx=2*math.pi*np.fft.fftfreq(q.shape[1]);K=ky[:,None]**2+kx[None,:]**2;F=np.fft.fft2(q);P=np.zeros_like(F);np.divide(F,K,out=P,where=K>0)
    phi=np.fft.ifft2(P).real;fx=np.fft.ifft2(-1j*kx[None,:]*P).real;fy=np.fft.ifft2(-1j*ky[:,None]*P).real
    return close(np.asarray(o['potential'])/scale,phi) and close(np.asarray(o['force_x'])/scale,fx) and close(np.asarray(o['force_y'])/scale,fy) and math.isclose(m['max_force']/scale,np.max(np.hypot(fx,fy)),rel_tol=1e-8,abs_tol=1e-12)


def _certify_d09_f15(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    a=np.asarray(p['adjacency']);scale=a.max();q=a/scale;L=np.diag(q.sum(axis=1))-q;w,v=np.linalg.eigh(L);left,right=o['partitions'];n=len(q)
    if len(left)!=n//2 or sorted(left+right)!=list(range(n)) or not math.isclose(m['lambda2']/scale,w[1],rel_tol=1e-7):return False
    if not math.isclose(m['cut_weight']/scale,q[np.ix_(left,right)].sum(),rel_tol=1e-8):return False
    if 'fiedler' in o:
        z=np.asarray(o['fiedler']);return np.linalg.norm(L@z-w[1]*z)<1e-7 and abs(z.sum())<1e-7 and (max(z[left])<=min(z[right])+1e-10 or max(z[right])<=min(z[left])+1e-10)
    return True


def _certify_d10_f07_d08_f11_d10_f08(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    R,C=p['rows'],p['cols']
    def path_ok(path: '_EDAAny',a: '_EDAAny',b: '_EDAAny',blocked: 'tuple[_EDAAny, ...]'=()) -> 'bool':
        return bool(path and path[0]==a and path[-1]==b and len({tuple(x) for x in path})==len(path) and all(0<=i<R and 0<=j<C and [i,j] not in blocked for i,j in path) and all(abs(a[0]-b[0])+abs(a[1]-b[1])==1 for a,b in zip(path,path[1:])))
    if fid=='D10-F08':
        path=o['path'];a=p['start'];b=p['goal'];blk=set(map(tuple,p['blocked']));q=deque([(tuple(a),0)]);seen={tuple(a)}
        while q:
            (i,j),d=q.popleft()
            if [i,j]==b:break
            for x,y in ((i-1,j),(i+1,j),(i,j-1),(i,j+1)):
                if 0<=x<R and 0<=y<C and (x,y) not in blk and (x,y) not in seen:seen.add((x,y));q.append(((x,y),d+1))
        else:return False
        return path_ok(path,a,b,p['blocked']) and m['length']==len(path)-1==d and m['rerouted']==(path!=p['old_path']) and o['old_path']==p['old_path']
    paths=o['paths'];usage=Counter()
    if len(paths)!=len(p['nets']):return False
    for path,(a,b) in zip(paths,p['nets']):
        if not path_ok(path,a,b):return False
        usage.update(tuple(sorted((tuple(x),tuple(y)))) for x,y in zip(path,path[1:]))
    over=sum(max(0,n-p['capacity']) for n in usage.values())
    return m['overflow']==over==0 and m['legal']


def _certify_d10_f06(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    q=np.asarray(o['flows']);edges=p['edge_specs'];commod=p['commodities'];n=p['vertices'];B=np.zeros((n,len(edges)));cap=[];cost=[]
    for j,(u,v,c,w) in enumerate(edges):B[u,j]=1;B[v,j]=-1;cap.append(c);cost.append(w)
    target=np.zeros((len(commod),n))
    for i,(u,v,d) in enumerate(commod):target[i,u]=d;target[i,v]=-d
    if q.shape!=(len(commod),len(edges)) or np.any(q<-1e-9) or np.any(q.sum(axis=0)>np.asarray(cap)+1e-8) or not close(q@B.T,target):return False
    # Independent dense equality/inequality assembly, compare optimal objective.
    A=np.kron(np.eye(len(commod)),B);U=np.tile(np.eye(len(edges)),(1,len(commod)))
    r=linprog(np.tile(cost,len(commod)),A_ub=U,b_ub=cap,A_eq=A,b_eq=target.ravel(),bounds=(0,None),method='highs')
    return r.success and math.isclose(m['cost'],r.fun,rel_tol=1e-8,abs_tol=1e-9) and math.isclose(m['cost'],float(np.sum(q*cost)),rel_tol=1e-8,abs_tol=1e-9)


def _certify_d10_f15(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    q=o['layer_assignment'];a=p['allowed'];c=p['costs'];v=p['via_cost']
    if len(q)!=len(a) or any(j not in x for j,x in zip(q,a)):return False
    dp={j:c[0][j] for j in a[0]}
    for x,w in zip(a[1:],c[1:]):dp={j:min(z+w[j]+v*(i!=j) for i,z in dp.items()) for j in x}
    return math.isclose(min(dp.values()),m['cost'],rel_tol=1e-8) and m['vias']==sum(i!=j for i,j in zip(q,q[1:])) and math.isclose(m['cost'],sum(w[j] for w,j in zip(c,q))+v*m['vias'],rel_tol=1e-8)


def _certify_d10_f19(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    n=p['clocks'];q=np.asarray(o['skew']);A=[];b=[]
    if len(q)!=n or q[0]!=0 or not math.isclose(max(abs(q)),m['max_skew'],abs_tol=1e-9,rel_tol=1e-8):return False
    for (i,j),l,u in zip(p['edges_spec'],p['lower'],p['upper']):
        z=q[j]-q[i]
        if not l-1e-8<=z<=u+1e-8:return False
        row=np.zeros(n+1);row[i]=-1;row[j]=1;A.extend([row,-row]);b.extend([u,-l])
    if m['max_skew']==0:return True
    for i in range(n):
        row=np.zeros(n+1);row[i]=1;row[-1]=-1;A.append(row);row=row.copy();row[i]=-1;A.append(row);b.extend([0,0])
    r=linprog(np.r_[np.zeros(n),1.],A_ub=A,b_ub=b,bounds=[(0,0)]+[(None,None)]*(n-1)+[(0,None)],method='highs')
    return r.success and math.isclose(r.fun,m['max_skew'],rel_tol=1e-8,abs_tol=1e-9)


def _certify_d18_f01(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    r=core_hierarchy(**p);return m==r['metrics'] and o['flat']==r['flat']


def _certify_d18_f18_d18_f25_d12_f18(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    with localcontext() as ctx:
        ctx.prec=1500
        d=lambda x:Decimal.from_float(x) if type(x)is float else Decimal(x)
        if fid=='D18-F18':
            P,Q,w,h,g,b=[d(p[x]) for x in ('panel_w','panel_h','board_w','board_h','gap','margin')]
            a=max(0,int((P-2*b+g)//(w+g)));c=max(0,int((Q-2*b+g)//(h+g)))
            return m['count']==a*c and m['columns']==a and m['rows']==c
        if fid=='D18-F25':
            c=d(p['pitch'])-d(p['diameter']);return m['minimum_clearance_m']==float(c) and m['passes']==(c>=d(p['min_clearance'])) and m['balls']==p['rows']*p['cols']
        I,L,r,t,w,V,J=[d(p[x]) for x in ('current','length','rho','thickness','width','max_drop','max_j')]
        n=m['straps'];ok=lambda n:n*w*t*V>=I*r*L and n*w*t*J>=I
        return m['feasible'] and 1<=n<=p['max_straps'] and ok(n) and (n==1 or not ok(n-1)) and math.isclose(m['drop'],float(I*r*L/(n*w*t)),rel_tol=1e-12) and math.isclose(m['area'],float(n*w*L),rel_tol=1e-12)


def _certify_d12_f19(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    def cost(q: '_EDAAny') -> '_EDAAny':return sum((p['cost_high'] if v else p['cost_low'])[i] for i,v in enumerate(q))+p['crossing_penalty']*sum(q[i]!=q[j] for i,j in p['edges_spec'])
    q=o['islands'];ref=min(cost(q) for q in itertools.product((0,1),repeat=len(p['cost_low'])))
    return len(q)==len(p['cost_low']) and all(v in (0,1) for v in q) and math.isclose(m['cost'],ref,rel_tol=1e-9,abs_tol=1e-12) and math.isclose(m['cost'],cost(q),rel_tol=1e-9,abs_tol=1e-12)


def _certify_d12_f20(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    pts=np.asarray(p['points']);ids=np.flatnonzero(pts[:,1]<=p['max_delay']);front=[]
    for i in ids:
        if not np.any(np.all(pts[ids]<=pts[i],axis=1)&np.any(pts[ids]<pts[i],axis=1)):front.append(int(i))
    return o['indices']==front and m['pareto_count']==len(front) and o['points']==[p['points'][i] for i in front]

from types import MappingProxyType as _ReferenceMappingProxy
_REFERENCE_STRATEGIES = _ReferenceMappingProxy({
    'D08-F03': _certify_d08_f03,
    'D09-F03': _certify_d09_f03_d09_f04_d09_f20,
    'D09-F04': _certify_d09_f03_d09_f04_d09_f20,
    'D09-F20': _certify_d09_f03_d09_f04_d09_f20,
    'D09-F05': _certify_d09_f05,
    'D09-F07': _certify_d09_f07,
    'D09-F08': _certify_d09_f08,
    'D09-F15': _certify_d09_f15,
    'D10-F07': _certify_d10_f07_d08_f11_d10_f08,
    'D08-F11': _certify_d10_f07_d08_f11_d10_f08,
    'D10-F08': _certify_d10_f07_d08_f11_d10_f08,
    'D10-F06': _certify_d10_f06,
    'D10-F15': _certify_d10_f15,
    'D10-F19': _certify_d10_f19,
    'D18-F01': _certify_d18_f01,
    'D18-F18': _certify_d18_f18_d18_f25_d12_f18,
    'D18-F25': _certify_d18_f18_d18_f25_d12_f18,
    'D12-F18': _certify_d18_f18_d18_f25_d12_f18,
    'D12-F19': _certify_d12_f19,
    'D12-F20': _certify_d12_f20,
})
