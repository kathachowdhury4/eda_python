"""Independent geometry, exact optimization and physical field verification."""
from typing import Any as _EDAAny
from collections import defaultdict
from decimal import Decimal,localcontext
from fractions import Fraction as F
import itertools,math
import numpy as np
import mpmath as mp
from . import layout as a,physics as b

def d(x: '_EDAAny') -> '_EDAAny':return Decimal.from_float(x) if type(x)is float else Decimal(x)
def near(a: '_EDAAny',b: '_EDAAny',rtol: 'float'=1e-9,atol: 'float'=0.) -> 'bool':
    return bool(np.allclose(a,b,rtol=rtol,atol=atol,equal_nan=False))
def certify(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]') -> '_EDAAny':
    m=o['metrics']
    handler = _REFERENCE_STRATEGIES.get(fid)
    if handler is not None:
        return handler(fid, p, o, m)
    raise KeyError(fid)

D={
'D09-F08':(b.density_field,dict(density=[[1e150,math.nextafter(1e150,0.)],[1e150,1e150]]),'Conditioned FFT placement Poisson solution and electrostatic energy balance'),
'D10-F05':(a.steiner_dp,dict(terminals=[[0,0],[10,0],[5,12],[3,4],[12,9],[8,3],[0,13]]),'Original exact separable Manhattan subset-DP Steiner optimizer'),
'D10-F12':(a.diff_pair,dict(start=[2,0],goal=[2,10],separation=3),'Horizontal and vertical differential-pair route geometry'),
'D10-F13':(a.lengthmatch,dict(length=10,target=34,available_height=3),'Multi-excursion exact length matching within channel capacity'),
'D10-F14':(a.shield,dict(length=10,spacing=2,channel_width=6,ground_id='VSS'),'Grounded connected shield rails with longitudinal tie and clearance proof'),
'D10-F20':(a.clock_size,dict(resistances=[100.,50.,40.,25.],powers=[1.,2.,3.,5.],capacitance=1e-12,max_delay=1e-10,max_slew=3e-10),'Exact feasible clock library envelope and Pareto trade-offs'),
'D13-F15':(b.passive_fit,dict(frequencies=[1e-150,2e-150,3e-150,4e-150],real=[1.5,1.2,1.1,1+1/17],imag=[-.5,-.4,-.3,-4/17],poles=[1e-150]),'Original scaled active-set NNLS positive-real impedance model'),
'D15-F15':(b.orthotropic,dict(size=1e-12,young=[1e11,2e11,3e11],shear=[3e10,4e10,5e10],poisson=[.1,.12,.13],alpha=[1e-5,2e-5,3e-5],delta_t=20.,strain=[.001,.002,-.003],angle=37.),'Full orthotropic engineering stiffness transformation and strain energy'),
'D18-F16':(a.footprint,dict(count=17,pitch=.001,width=.0008,length=.002),'Explicit footprint copper polygons and area/clearance analysis'),
'D18-F17':(b.differential,dict(width=.00025,height=.0002,gap=.00015,er=4.3),'Quasi-static differential impedance, odd-mode and analytic sensitivity'),
}


def _certify_d10_f05(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    P=list(map(tuple,p['terminals']));X=sorted({x for x,y in P});Y=sorted({y for x,y in P});grid=list(itertools.product(X,Y));idx={v:i for i,v in enumerate(grid)};N=len(grid);M=1<<len(P)
    # Independent dense min-plus subset DP, not the candidate's
    # separable distance transform or its reconstruction.
    G=np.asarray(grid);distance=np.abs(G[:,None,:]-G[None,:,:]).sum(axis=2);dp=np.full((M,N),10**12,dtype=np.int64)
    for i,t in enumerate(P):dp[1<<i]=distance[idx[t]]
    for mask in range(1,M):
        if mask&(mask-1)==0:continue
        v=np.full(N,10**12,dtype=np.int64);sub=(mask-1)&mask
        while sub:
            if sub<mask^sub:v=np.minimum(v,dp[sub]+dp[mask^sub])
            sub=(sub-1)&mask
        dp[mask]=np.min(v[:,None]+distance,axis=0)
    optimal=int(dp[-1].min());edges=set();adj=defaultdict(set);length=0
    for u,v in o['segments']:
        u,v=tuple(u),tuple(v)
        if u not in idx or v not in idx or u==v or (u[0]!=v[0] and u[1]!=v[1]):return False
        edge=tuple(sorted((u,v)))
        if edge in edges:return False
        edges.add(edge);adj[u].add(v);adj[v].add(u);length+=sum(abs(x-y) for x,y in zip(u,v))
    seen={P[0]};todo=[P[0]]
    while todo:
        for q in adj[todo.pop()]-seen:seen.add(q);todo.append(q)
    cert=o.get('optimality_certificate')
    return set(P)<=seen and m['connected'] and m['length']==length==optimal and m['edges']==len(edges) and m['nodes']==len(seen) and cert is not None and cert['dp_lower_bound']==optimal and cert['hanan_vertices']==N and cert['full_mask']==M-1


def _certify_d10_f12(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    S,T=p['start'],p['goal'];sep=p['separation'];R=o['routes'];horizontal=S[1]==T[1];norm=[0,sep] if horizontal else [sep,0]
    expected=[S,T];parallel=[[x+y for x,y in zip(v,norm)] for v in expected];L=sum(abs(x-y) for x,y in zip(S,T))
    return R==[expected,parallel] and m==dict(length_mismatch=0,separation=sep,length=L) and o.get('normal_offset')==norm and o.get('orientation')==('horizontal' if horizontal else 'vertical')


def _certify_d10_f13(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    L,T,H=p['length'],p['target'],p['available_height'];route=o['route'];parts=o.get('excursions')
    if parts is None or route[0]!=[0,0] or route[-1]!=[L,0] or not all(0<=x<=L and 0<=y<=H for x,y in route):return False
    if any(u==v or u[0]>v[0] or (u[0]!=v[0] and u[1]!=v[1]) for u,v in zip(route,route[1:])):return False
    length=sum(abs(x-u)+abs(y-v) for (x,y),(u,v) in zip(route,route[1:]));rise=sum(max(0,v[1]-u[1]) for u,v in zip(route,route[1:]))
    if any(not(0<=x['left']<x['right']<=L and 1<=x['height']<=H) for x in parts) or any(x['right']>=y['left'] for x,y in zip(parts,parts[1:])):return False
    return m['length']==length==T and m['mismatch']==0 and rise==sum(x['height'] for x in parts)==(T-L)//2 and o.get('max_channel_addition')==2*((L+1)//2)*H and len(parts)==(math.ceil(rise/H) if rise else 0)


def _certify_d10_f14(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    L,S=p['length'],p['spacing'];tie=o.get('ground_tie_route')
    if not tie or tie['net']!=p['ground_id']:return False
    sig=o['signal'];rails=o['shield_routes'];T=tie['points'];expected=[[0,0],[-S,0],[-S,2*S],[0,2*S]]
    # Manhattan wire segments with Euclidean min segment distance.
    if sig!=[[0,S],[L,S]] or len(rails)!=2 or any(x['net']!=p['ground_id'] for x in rails) or T!=expected:return False
    if rails[0]['points']!=[[0,0],[L,0]] or rails[1]['points']!=[[0,2*S],[L,2*S]]:return False
    def axial_distance(seg1: '_EDAAny',seg2: '_EDAAny') -> '_EDAAny':
        u,v=seg1;a,b=seg2;ds=[]
        for i in (0,1):ds.append(max(0,min(u[i],v[i])-max(a[i],b[i]),min(a[i],b[i])-max(u[i],v[i])))
        return math.hypot(*ds)
    minimum=min(axial_distance(sig,[u,v]) for u,v in zip(T,T[1:]))
    return near(minimum,S) and m['shields']==2 and m['min_spacing']==S and near(m.get('ground_tie_length',math.inf),4*S)


def _certify_d10_f20(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    with localcontext() as ctx:
        ctx.prec=1100;C,D,S=map(d,(p['capacitance'],p['max_delay'],p['max_slew']));rows=[]
        for i,(r,w) in enumerate(zip(p['resistances'],p['powers'])):
            delay=d(.69)*d(r)*C;slew=d(2.2)*d(r)*C
            if delay<=D and slew<=S:rows.append((d(w),i,delay,slew))
        w,i,x,y=min(rows);expected=[dict(index=i,power=float(w),delay=float(x),slew=float(y),delay_margin=float(D-x),slew_margin=float(S-y)) for w,i,x,y in rows]
        pareto=[]
        for r in sorted(rows,key=lambda z:(z[0],z[2],z[1])):
            if not any(q[0]<=r[0] and q[2]<=r[2] and (q[0]<r[0] or q[2]<r[2] or q[1]<r[1]) for q in rows):pareto.append(r[1])
        return m==dict(chosen=i,power=float(w),delay=float(x),slew=float(y)) and o.get('feasible_options')==expected and o.get('pareto_options')==pareto


def _certify_d18_f16(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    with localcontext() as ctx:
        ctx.prec=1100;N=p['count'];P,W,L=map(d,(p['pitch'],p['width'],p['length']));span=(N-1)*P+W;area=N*W*L;polys=o.get('pad_polygons')
        if polys is None or len(polys)!=N:return False
        for i,z in enumerate(polys):
            x=i*P;y=x+W
            if z!=[[float(x),0.],[float(y),0.],[float(y),float(L)],[float(x),float(L)]] or o['pads'][i]!=[float(x),0,float(W),float(L)]:return False
        return m==dict(span_m=float(span),clearance_m=float(P-W),copper_area_m2=float(area),bounding_area_m2=float(span*L),copper_fill_fraction=float(area/(span*L))) and o.get('centroid_m')==[float(span/2),float(L/2)] and o.get('bounding_box_m')==[0.,0.,float(span),float(L)]


def _certify_d09_f08(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    r=np.asarray(p['density'],dtype=np.longdouble);r=r-r.flat[0];r-=r.mean();sc=max(np.max(abs(r)),np.longdouble(1e-300));q=np.asarray(r/sc,float);ky=2*np.pi*np.fft.fftfreq(q.shape[0]);kx=2*np.pi*np.fft.fftfreq(q.shape[1]);k2=ky[:,None]**2+kx[None,:]**2;Q=np.fft.fft2(q);Q[0,0]=0;z=np.divide(Q,k2,out=np.zeros_like(Q),where=k2>0)
    phi0=np.fft.ifft2(z).real;X0=np.fft.ifft2(-1j*kx[None,:]*z).real;Y0=np.fft.ifft2(-1j*ky[:,None]*z).real
    phi,X,Y=[np.asarray(v.astype(np.longdouble)*sc,float) for v in (phi0,X0,Y0)];tol=1e-11*max(float(np.max(abs(phi))),float(np.max(abs(X))),float(np.max(abs(Y))));energy=float(np.sum(q.astype(np.longdouble)*phi0.astype(np.longdouble))*sc**2/2)
    return 'zero_mean_charge' in o and near(o['zero_mean_charge'],np.asarray(r,float),atol=1e-13*float(sc)) and near(o['potential'],phi,atol=tol) and near(o['force_x'],X,atol=tol) and near(o['force_y'],Y,atol=tol) and near(m['max_force'],np.hypot(X,Y).max(),atol=tol) and near(m.get('electrostatic_energy',math.inf),energy,atol=1e-300) and m.get('normalized_poisson_residual',math.inf)<1e-10


def _certify_d13_f15(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    cert=o.get('positive_real_certificate')
    if not cert:return False
    P=np.asarray(p['poles'],np.longdouble);w=np.asarray(p['frequencies'],np.longdouble);A=np.c_[np.ones(len(w),dtype=np.longdouble),1/(P[None,:]+1j*w[:,None])];coef=np.asarray(o['coefficients'],np.longdouble);fit=np.asarray(o['fitted_real'])+1j*np.asarray(o['fitted_imag']);y=np.asarray(p['real'])+1j*np.asarray(p['imag']);scale=max(float(np.max(abs(y))),1e-300);pred=np.asarray(A@coef,complex);co=np.max(abs(A),axis=0);B=np.asarray(A/co,complex);res=(fit-y)/scale;g=np.real(B.conj().T@res);weighted=np.asarray(coef*co/scale,float);act=weighted>1e-9
    tol=1e-7*max(1,len(w));err=float(np.sqrt(np.mean(abs(res)**2))*scale);dc=float(coef[0]+np.sum(coef[1:]/P))
    return len(coef)==len(P)+1 and min(coef)>=0 and near(pred,fit,atol=1e-10*scale) and g.min()>=-tol and np.max(abs(g[act]),initial=0)<tol and m['passive_construction'] and near(m['rmse'],err,atol=1e-13*scale) and near(m['min_real'],fit.real.min(),atol=1e-13*scale) and cert['series_resistance']==float(coef[0]) and cert['stable_poles']==[-float(v) for v in P] and cert['nonnegative_residues']==list(map(float,coef[1:])) and near(cert['dc_impedance'],dc) and cert['normalized_kkt_residual']<tol


def _certify_d15_f15(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    E=np.asarray(p['young'],float);S=np.diag(1/E)
    for (i,j),nu in zip(((0,1),(1,2),(0,2)),p['poisson']):S[i,j]=S[j,i]=-nu/E[i]
    local=np.zeros((6,6));local[:3,:3]=np.linalg.solve(S,np.eye(3));local[3:,3:]=np.diag(p['shear'])
    th=math.radians(p['angle']%360.);R=np.array([[math.cos(th),-math.sin(th),0.],[math.sin(th),math.cos(th),0.],[0.,0.,1.]])
    # Independent rank-four tensor transformation, not per-column
    # strain/stress transformations used by the candidate.
    pairs=[(0,0),(1,1),(2,2),(0,1),(1,2),(2,0)];C=np.zeros((3,3,3,3))
    for i,(u,v) in enumerate(pairs):
        for j,(x,y) in enumerate(pairs):
            for a0,b0 in {(u,v),(v,u)}:
                for c0,d0 in {(x,y),(y,x)}:C[a0,b0,c0,d0]=local[i,j]
    G=np.einsum('ia,jb,kc,ld,abcd->ijkl',R,R,R,R,C);globalD=np.array([[G[u,v,x,y] for x,y in pairs] for u,v in pairs])
    eps=np.asarray(p['strain'],np.longdouble)-np.asarray(p['alpha'],np.longdouble)*np.longdouble(p['delta_t']);sig=np.asarray(local[:3,:3],np.longdouble)@eps;stress=R@np.diag(np.asarray(sig,float))@R.T;energy=float(sig@eps/2)
    v=np.asarray(o['geometry']['vertices_m']);t=np.asarray(o['geometry']['tetrahedra']);U=v@(R@np.diag(p['strain'])@R.T);mag=np.linalg.norm(U,axis=1)
    tol=1e-10*max(np.max(abs(stress)),1.);dtol=1e-10*np.max(abs(globalD))
    return len(t)==162 and 'global_stiffness_voigt' in o and near(o['material_stiffness_voigt'],local,atol=1e-10*np.max(abs(local))) and near(o['global_stiffness_voigt'],globalD,atol=dtol) and near(o['stress_tensor'],stress,atol=tol) and near([m['stress_x_pa'],m['stress_y_pa'],m['stress_z_pa']],np.diag(stress),atol=tol) and near(m.get('strain_energy_density_j_m3',math.inf),energy,atol=1e-12*max(1.,abs(energy))) and near(o['principal_stresses_pa'],sorted(sig.tolist()),atol=tol) and near(o['displacement_m'],U,atol=1e-15*max(1.,np.max(abs(U)))) and near(o['field']['nodal_values'],mag,atol=1e-15)


def _certify_d18_f17(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    if 'sensitivity' not in o:return False
    u=p['width']/p['height'];g=p['gap']/p['height'];er=p['er'];left=u<=1
    with mp.workdps(60):
        def formula(x: '_EDAAny',y: '_EDAAny',e: '_EDAAny') -> 'tuple[_EDAAny, ...]':
            eps=(e+1)/2+(e-1)/(2*mp.sqrt(1+12/x))
            Z=60/mp.sqrt(eps)*mp.log(8/x+mp.mpf('.25')*x) if left else 120*mp.pi/(mp.sqrt(eps)*(x+mp.mpf('1.393')+mp.mpf('.667')*mp.log(x+mp.mpf('1.444'))))
            return Z*2*(1-mp.mpf('.48')*mp.exp(-mp.mpf('.96')*y)),Z,eps
        x,y,e=map(mp.mpf,(u,g,er));D,Z,E=formula(x,y,e);dx=mp.diff(lambda z:formula(z,y,e)[0],x);dy=mp.diff(lambda z:formula(x,z,e)[0],y);de=mp.diff(lambda z:formula(x,y,z)[0],e);H=mp.mpf(p['height'])
        vals=[dx/H,dy/H,-(dx*x+dy*y)/H,de];names=['width_ohm_m','gap_ohm_m','height_ohm_m','permittivity_ohm'];sensi=o['sensitivity']
        for k,z in zip(names,vals):
            v=float(z)
            if math.isfinite(v):
                if not near(sensi[k],v,rtol=1e-8,atol=1e-15*max(1.,abs(v))):return False
            elif sensi[k] is not None:return False
        return m['positive_impedance'] and near(m['differential_ohm'],float(D)) and near(m['single_ended_ohm'],float(Z)) and near(m.get('odd_mode_ohm',math.inf),float(D/2)) and near(m.get('effective_permittivity',math.inf),float(E)) and near(m.get('quasistatic_velocity_m_s',math.inf),float(mp.mpf(299792458)/mp.sqrt(E)))

from types import MappingProxyType as _ReferenceMappingProxy
_REFERENCE_STRATEGIES = _ReferenceMappingProxy({
    'D10-F05': _certify_d10_f05,
    'D10-F12': _certify_d10_f12,
    'D10-F13': _certify_d10_f13,
    'D10-F14': _certify_d10_f14,
    'D10-F20': _certify_d10_f20,
    'D18-F16': _certify_d18_f16,
    'D09-F08': _certify_d09_f08,
    'D13-F15': _certify_d13_f15,
    'D15-F15': _certify_d15_f15,
    'D18-F17': _certify_d18_f17,
})
