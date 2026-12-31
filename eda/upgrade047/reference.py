"""Independent mathematical and physical checks for new 047 kernels."""
from typing import Any as _EDAAny
from decimal import Decimal,localcontext
from collections import defaultdict
from itertools import product
import math
import numpy as np
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import spsolve,factorized
from ..models import MODELS
from ..geometry import STACK
from ..digital import order,eval_net,NET
from . import scientific as s,algorithms as a
def d(x: '_EDAAny') -> '_EDAAny':return Decimal.from_float(x) if type(x)is float else Decimal(x)
def near(a: '_EDAAny',b: '_EDAAny',rtol: 'float'=1e-9,atol: 'float'=0.) -> 'bool':
    return bool(np.allclose(a,b,rtol=rtol,atol=atol))
def _geo(o: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    v=np.asarray(o['geometry']['vertices_m'],float);t=np.asarray(o['geometry']['tetrahedra'],int)
    return v,t
def certify(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]') -> '_EDAAny':
    m=o['metrics']
    handler = _REFERENCE_STRATEGIES.get(fid)
    if handler is not None:
        return handler(fid, p, o, m)
    with localcontext() as ctx:
        ctx.prec=1100
        if fid=='D12-F11':
            cycles=d(p['cycles']);dyn=cycles*d(p['c'])*d(p['v'])**2;leak=cycles*d(p['leak'])/d(p['f'])
            return m['energy_j']==float(dyn+leak) and m['latency_s']==float(cycles/d(p['f'])) and o.get('dynamic_j')==float(dyn) and o.get('leakage_j')==float(leak)
        if fid=='D13-F13':
            z,l=d(p['z0']),d(p['load']);return m['reflection']==float((l-z)/(l+z)) and m['return_time_s']==float(2*d(p['length'])/d(p['velocity']))
        if fid=='D15-F05':return m['resistance_k_w']==float(1/(d(p['h'])*d(p['area'])))
        if fid=='D17-F20':
            u,l,z,sigma=map(d,(p['upper'],p['lower'],p['mean'],p['sigma']))
            return m['cp']==float((u-l)/(6*sigma)) and m['cpk']==float(min(u-z,z-l)/(3*sigma))
    raise KeyError(fid)

def fault_net(N: '_EDAAny') -> 'dict[str, _EDAAny]':
    names=[f'a{i}' for i in range(N)];return {'inputs':names,'gates':[{'id':'x','op':'AND','args':names[:4]},{'id':'y','op':'XOR','args':['x','x']}],'outputs':['y']}
# D-algorithm cannot use repeated fanin, create explicit buffer reconvergence.
NET_STRESS={'inputs':[f'a{i}' for i in range(10)],'gates':[{'id':'x','op':'AND','args':['a0','a1','a2','a3']},{'id':'z','op':'BUF','args':['x']},{'id':'y','op':'XOR','args':['x','z']}],'outputs':['y']}
D={
'D04-F15':(s.periodic_ac,dict(g0=2.,g1=.9,c=1.,frequency=1.,modulation=.1,harmonics=20),'Tridiagonal scaled harmonic balance with complex phase outputs'),
'D09-F08':(s.density_field,dict(density=[[1e150,math.nextafter(1e150,0.)],[1e150,1e150]]),'Centered scale-conditioned periodic FFT Poisson solve'),
'D12-F11':(s.dvfs,dict(c=1e-150,v=1e150,cycles=10,f=1e150,leak=1e150),'Exact separated dynamic and leakage energy'),
'D13-F13':(s.tdr,dict(z0=1e150,load=math.nextafter(1e150,0.),length=1e-300,velocity=1e-150),'Exact wide-range reflection and roundtrip timing'),
'D15-F05':(s.contact,dict(h=3e149,area=7e149),'Exact wide-exponent thermal conductance reciprocal'),
'D17-F20':(s.capability,dict(mean=0.,sigma=1e150,lower=-1e150,upper=1e150),'Wide-range specification capability ratios'),
'D13-F15':(s.passive_fit,dict(frequencies=[1e-150,2e-150,3e-150,4e-150],real=[1.5,1.2,1.1,1+1/17],imag=[-.5,-.4,-.3,-4/17],poles=[1e-150]),'Pole-scaled positive-real impedance fit and KKT certificate'),
'D15-F14':(s.thermoelastic,dict(width=1e-12,depth=1e-12,height=1e-12,n=2,young=1e11,poisson=.25,alpha=1e-5,delta_t=10.,boundary_strain=[1e-5,2e-5,3e-5]),'Exact affine thermoelastic finite element patch with normalized geometry'),
'D14-F01':(s.maxwell,dict(size=1e-12,n=2,wavenumber=1e12,loss=.1),'Dimensionless vectorized first-order Nedelec edge FEM and analytic simplex mass'),
'D15-F09':(s.navier,dict(n=8,viscosity=.1,dt=.05,steps=100,size=.01),'Integrating-factor projected spectral Navier–Stokes time stepping'),
'D15-F02':(s.transient_heat,dict(**STACK,capacity=2e6,initial=1e15,cold=1e15,hot=1e15,heat=0.,dt=.001,steps=10),'Conservative temperature-increment backward Euler 3D FEM'),
'D16-F16':(a.dalgorithm,dict(net=NET_STRESS,fault_net='x',stuck=0),'Exact packed D/D-bar fault propagation with detecting-pattern counts'),
'D16-F17':(a.podem,dict(net=NET_STRESS,fault_net='x',stuck=0),'Bit-parallel primary-input-oriented fault search and exhaustive proof'),
'D07-F09':(a.area_map,dict(stages=3,span=[2,1,3],delay=[1e16,1.,1e16],area=[1.,1.,10.],budget=1e16),'Exact delay-budget Pareto cell mapping'),
'D19-F11':(a.gnn,dict(features=[[float(i%7),float(i%11)] for i in range(1000)],edges_spec=[[i,i+1] for i in range(999)],weights=[[1.,0.],[0.,1.]]),'Sparse undirected message-passing linear aggregation'),
'D19-F12':(a.conv,dict(samples=24,size=64,seed=42),'Streaming sufficient statistics for shared convolution learning'),
'D19-F10':(a.mlp,dict(samples=200,seed=42,hidden=16,iterations=500),'Fixed seeded tanh network with exactly trained linear output layer'),
}


def _certify_d04_f15(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    k=np.arange(-p['harmonics'],p['harmonics']+1);z=p['g0']+1j*p['c']*(p['frequency']+k*p['modulation']);A=np.diag(z)+np.diag(np.full(len(k)-1,p['g1']/2),1)+np.diag(np.full(len(k)-1,p['g1']/2),-1);b=np.zeros(len(k),complex);b[p['harmonics']]=1.
    x=np.linalg.solve(A,b)
    if 'real' not in o:return False
    if 'real' in o:
        v=np.asarray(o['real'])+1j*np.asarray(o['imag'])
        if not near(v,x,rtol=1e-10,atol=1e-14*max(abs(x))) or np.linalg.norm(A@v-b)>1e-9:return False
    return near(m['center_gain'],abs(x[p['harmonics']])) and near(o['amplitude'],abs(x),atol=1e-14*max(abs(x))) and m['residual']<1e-8


def _certify_d09_f08(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    r=np.asarray(p['density'],dtype=np.longdouble);r-=r.flat[0];r-=r.mean();sc=max(np.max(abs(r)),np.longdouble(1e-300));r=np.asarray(r/sc,float)
    ky=2*np.pi*np.fft.fftfreq(r.shape[0]);kx=2*np.pi*np.fft.fftfreq(r.shape[1]);k2=ky[:,None]**2+kx[None,:]**2;z=np.fft.fft2(r);z[0,0]=0;p0=np.divide(z,k2,out=np.zeros_like(z),where=k2>0)
    def inverse(x: '_EDAAny') -> '_EDAAny':return np.asarray(np.fft.ifft2(x).real.astype(np.longdouble)*sc,float)
    phi=inverse(p0);x=inverse(-1j*kx[None,:]*p0);y=inverse(-1j*ky[:,None]*p0)
    scale=max(float(np.max(abs(phi))),float(np.max(abs(x))),float(np.max(abs(y))))
    return near(o['potential'],phi,atol=1e-12*scale) and near(o['force_x'],x,atol=1e-12*scale) and near(o['force_y'],y,atol=1e-12*scale) and near(m['max_force'],np.hypot(x,y).max(),atol=1e-12*scale)


def _certify_d13_f15(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    p0=np.asarray(p['poles'],np.longdouble);w=np.asarray(p['frequencies'],np.longdouble);H=1/(p0[None,:]+1j*w[:,None]);fit=np.asarray(o['fitted_real'])+1j*np.asarray(o['fitted_imag']);coeff=np.asarray(o['coefficients'],np.longdouble);y=np.asarray(p['real'])+1j*np.asarray(p['imag']);scale=max(float(np.max(abs(y))),1e-300)
    A=np.c_[np.ones(len(w)),H];pred=np.asarray(A@coeff,complex)
    if min(coeff)<0 or not near(pred,fit,atol=1e-10*scale) or not m['passive_construction']:return False
    # Verify nonnegative LS KKT in dimensionless column coordinates.
    M=np.asarray(A/np.max(abs(A),axis=0),complex);r=(fit-y)/scale;grad=np.real(M.conj().T@r)
    active=np.asarray(coeff*np.max(abs(A),axis=0)/scale,float)>1e-9;tol=1e-7*max(1,len(w))
    err=float(np.sqrt(np.mean(abs(r)**2))*scale)
    return np.min(grad)>=-tol and np.max(np.abs(grad[active]),initial=0)<tol and near(m['rmse'],err,rtol=1e-6,atol=1e-13*scale) and near(m['min_real'],fit.real.min())


def _certify_d15_f14(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    v,t=_geo(o);E=p['young'];nu=p['poisson'];strain=np.asarray(p['boundary_strain'],np.longdouble)-np.longdouble(p['alpha'])*p['delta_t']
    # Independent bulk/deviatoric decomposition of Hooke's law.
    mean=strain.mean();bulk=np.longdouble(E)/(3*(1-2*np.longdouble(nu)));shear=np.longdouble(E)/(2*(1+np.longdouble(nu)))
    stress=3*bulk*mean+2*shear*(strain-mean);vm=float(np.sqrt(3/2*np.sum((2*shear*(strain-mean))**2)));expected=np.r_[np.asarray(stress,float),0.,0.,0.]
    u=v*np.asarray(p['boundary_strain']);mag=np.linalg.norm(u,axis=1);volume=p['width']*p['depth']*p['height'];det=np.linalg.det(v[t[:,1:]]-v[t[:,0:1]])/6
    return len(t)==6*p['n']**3 and np.all(det>0) and near(det.sum(),volume) and near(o['displacement_m'],u,atol=1e-13*max(1e-300,float(mag.max()))) and near(o['cell_stress_pa'],np.tile(expected,(len(t),1)),atol=1e-10*max(1.,np.max(abs(expected)))) and near(m['mean_stress_x_pa'],expected[0],atol=1e-10*max(1.,np.max(abs(expected)))) and near(m['max_von_mises_pa'],vm,atol=1e-9*max(1.,np.max(abs(expected)))) and near(m['max_displacement_m'],mag.max(),atol=1e-15*max(1.,mag.max()))


def _certify_d14_f01(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> 'bool':
    v,t=_geo(o);v=v/p['size'];truth=np.hypot(v[:,0],v[:,1]);mag=np.asarray(o['field']['nodal_values']);n=p['n']
    if len(t)!=6*n**3 or not near(mag,truth,rtol=1e-6,atol=1e-8) or m['relative_error']>=1e-7 or not near(m['max_field'],truth.max(),atol=1e-8):return False
    all_edges=sorted({tuple(sorted((int(cell[i]),int(cell[j])))) for cell in t for i in range(4) for j in range(i+1,4)})
    bd=lambda a,b:any((abs(v[a,j])<1e-14 and abs(v[b,j])<1e-14) or (abs(v[a,j]-1)<1e-14 and abs(v[b,j]-1)<1e-14) for j in range(3))
    if m['edge_dofs']!=len(all_edges) or m['free_dofs']!=sum(not bd(a,b) for a,b in all_edges):return False
    if 'edge_nodes' in o:
        if o['edge_nodes']!=[list(e) for e in all_edges]:return False
        # Independent analytic line integration of the manufactured field.
        exact=np.array([v[a,0]*v[b,1]-v[a,1]*v[b,0] for a,b in all_edges]);u=np.asarray(o['edge_dofs_real'])+1j*np.asarray(o['edge_dofs_imag'])
        if not near(u,exact,rtol=1e-6,atol=1e-8) or m['residual']>1e-6:return False
    return True


def _certify_d15_f09(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    n=p['n'];x=np.arange(n)*2*math.pi/n;xx,yy=np.meshgrid(x,x,indexing='ij');t=p['steps']*p['dt'];z=math.exp(-2*p['viscosity']*t);u=z*np.sin(xx)*np.cos(yy);v=-z*np.cos(xx)*np.sin(yy)
    g,_=_geo(o);i=np.rint(g[:,0]/p['size']*n).astype(int)%n;j=np.rint(g[:,1]/p['size']*n).astype(int)%n
    return near(o['velocity_x'],u,rtol=1e-9,atol=1e-10) and near(o['velocity_y'],v,rtol=1e-9,atol=1e-10) and near(m['kinetic_energy'],z*z/4,rtol=1e-9) and m['relative_error']<1e-9 and m['max_divergence']<1e-8 and near(o['field']['nodal_values'],np.hypot(u[i,j],v[i,j]),atol=1e-10)


def _certify_d15_f02(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    v,t=_geo(o);q=v[t];vol=np.linalg.det(q[:,1:]-q[:,:1])/6
    if np.min(vol)<=0:return False
    materials=np.asarray(o['geometry']['material_ids'],int);k=np.asarray([x['conductivity'] for x in p['layers']])[materials]
    # Independent Jacobian construction from physical edge coordinates.
    G=np.linalg.inv(q[:,1:]-q[:,:1]).transpose(0,2,1);G=np.concatenate([-G.sum(axis=1,keepdims=True),G],axis=1)
    # Each gradient is a column of inverse edge matrix: above transpose yields row vectors.
    L=np.einsum('tij,tkj->tik',G,G)*(k*vol)[:,None,None]
    N=len(v);ii=np.repeat(t,4,axis=1).ravel();jj=np.tile(t,(1,4)).ravel();K=coo_matrix((L.ravel(),(ii,jj)),shape=(N,N)).tocsr()
    weights=np.bincount(t.ravel(),weights=np.repeat(vol/4,4),minlength=N);mass=weights*p['capacity']/p['dt'];load=weights*p['heat']
    bot=np.flatnonzero(v[:,2]==v[:,2].min());top=np.flatnonzero(v[:,2]==v[:,2].max());fixed=np.r_[bot,top];free=np.setdiff1d(np.arange(N),fixed)
    theta=np.zeros(N);theta[bot]=p['cold']-p['initial'];theta[top]=p['hot']-p['initial'];A=K+diags(mass);solve=factorized(A[free][:,free].tocsc()) if len(free) else None
    for _ in range(p['steps']):
        if len(free):theta[free]=solve(load[free]+mass[free]*theta[free]-K[free][:,fixed]@theta[fixed])
    T=theta+p['initial']
    if 'temperature_increment_k' in o and not near(o['temperature_increment_k'],theta,rtol=1e-7,atol=1e-8*max(1.,np.max(abs(theta)))):return False
    if 'energy_rate_w' in o['series']:
        a0=np.array(o['series']['energy_rate_w']);b0=np.array(o['series']['boundary_heat_w'])
        if np.max(abs(b0-a0+load.sum()))>1e-6*max(1.,np.max(abs(a0)),abs(load.sum())):return False
    return near(o['field']['nodal_values'],T,rtol=1e-10,atol=1e-7) and near(m['final_max_k'],T.max(),rtol=1e-10) and near(m['final_min_k'],T.min(),rtol=1e-10)


def _certify_d16_f16_d16_f17(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    net=p['net'];ins=net['inputs'];seq=order(net);detected=[]
    for bits in product((0,1),repeat=len(ins)):
        vec=dict(zip(ins,bits));good=eval_net(net,vec,sequence=seq);bad=eval_net(net,vec,(p['fault_net'],p['stuck']),seq)
        if good!=bad:detected.append(vec)
    v=o.get('vector') if fid=='D16-F16' else o.get('pattern')
    return m['detected']==bool(detected) and ((v in detected) if detected else v is None) and ('detecting_patterns' not in m or m['detecting_patterns']==len(detected))


def _certify_d07_f09(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    with localcontext() as ctx:
        ctx.prec=1000;A=list(map(d,p['area']));D=list(map(d,p['delay']));B=d(p['budget']);span=p['span'];best=None
        def search(i: '_EDAAny',left: '_EDAAny',w: '_EDAAny',t: '_EDAAny') -> None:
            nonlocal best
            if t>B or (best is not None and w>best[0]):return
            if i==len(span):
                if left==0 and (best is None or (w,t)<best):best=w,t
                return
            for count in range(left//span[i]+1):search(i+1,left-count*span[i],w+count*A[i],t+count*D[i])
        search(0,p['stages'],Decimal(0),Decimal(0));cells=o['cells'];w=sum((A[i] for i in cells),Decimal(0));t=sum((D[i] for i in cells),Decimal(0))
        return sum(span[i] for i in cells)==p['stages'] and (w,t)==best and m['area']==float(w) and m['delay']==float(t)


def _certify_d19_f11(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    X=np.asarray(p['features']);W=np.asarray(p['weights']);adj=[set() for _ in X]
    for u,v in p['edges_spec']:adj[u].add(v);adj[v].add(u)
    z=np.array([np.maximum(0,(x+(X[sorted(adj[i])].mean(axis=0) if adj[i] else 0))@W) for i,x in enumerate(X)])
    return near(o['embedding'],z,rtol=1e-10,atol=1e-12) and near(m['first_embedding'],z[0,0],atol=1e-12)


def _certify_d19_f12(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    expected=np.array([[0.,.1,0.],[.1,.6,.1],[0.,.1,0.]])
    return near(o['kernel'],expected,atol=1e-9) and m['test_mse']<1e-10 and m['test_mse_lt_1e_10'] and m['heldout_maps']==p['samples']-int(.8*p['samples'])


def _certify_d19_f10(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    from sklearn.model_selection import train_test_split
    X=np.random.default_rng(p['seed']).uniform(-1,1,(p['samples'],1));y=2*X[:,0]+.2;train,test,yt,yv=train_test_split(X,y,test_size=.25,random_state=p['seed'])
    pred=np.asarray(o['predicted']);e=np.sqrt(np.mean((pred-yv)**2));card=o.get('model_card')
    if card:
        z=(test[:,0]-card['center'])/card['scale'];expected=np.c_[np.ones(len(z)),np.tanh(z[:,None]*np.array(card['slopes'])+np.array(card['offsets']))]@np.array(card['output_weights'])
        if not near(pred,expected,atol=1e-10):return False
    return near(o['actual'],yv,atol=1e-12) and near(m['test_rmse'],e,atol=1e-12) and e<.1 and m['test_rmse_lt_01'] and m['test_count']==len(test) and m['train_count']==len(train)

from types import MappingProxyType as _ReferenceMappingProxy
_REFERENCE_STRATEGIES = _ReferenceMappingProxy({
    'D04-F15': _certify_d04_f15,
    'D09-F08': _certify_d09_f08,
    'D13-F15': _certify_d13_f15,
    'D15-F14': _certify_d15_f14,
    'D14-F01': _certify_d14_f01,
    'D15-F09': _certify_d15_f09,
    'D15-F02': _certify_d15_f02,
    'D16-F16': _certify_d16_f16_d16_f17,
    'D16-F17': _certify_d16_f16_d16_f17,
    'D07-F09': _certify_d07_f09,
    'D19-F11': _certify_d19_f11,
    'D19-F12': _certify_d19_f12,
    'D19-F10': _certify_d19_f10,
})
