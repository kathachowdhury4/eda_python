"""Frequency-domain passive RF networks, real-reference power waves.
RLC and uniform two-conductor lines, mixed-mode transformation, and
two-port chain cascade/deembedding. No EM field extraction or calibration
standard characterization.
"""
from typing import Any as _EDAAny
import math,re
import numpy as np
from scipy.linalg import solve
from ..errors import ValidationError,NumericalError

def req(x: '_EDAAny',msg: '_EDAAny') -> None:
    if not x:raise ValidationError(msg)
def finite(x: '_EDAAny') -> '_EDAAny':return type(x) in (int,float) and math.isfinite(x)
def pos(x: '_EDAAny') -> '_EDAAny':return finite(x) and x>0
def ident(x: '_EDAAny') -> '_EDAAny':return type(x) is str and re.fullmatch('[A-Za-z0-9_]{1,48}',x) is not None
def csolve(A: '_EDAAny',B: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    try:x=solve(A,B,assume_a='gen',check_finite=True)
    except Exception as e:raise NumericalError('Singular RF scattering network') from e
    res=np.linalg.norm(A@x-B)/max(np.linalg.norm(B),1e-30)
    req(np.isfinite(x).all() and res<=1e-8,'RF linear solve residual');return x,float(res)

def validate_matrix(S: '_EDAAny') -> '_EDAAny':
    S=np.asarray(S,dtype=complex);req(S.ndim==2 and S.shape[0]==S.shape[1] and 1<=len(S)<=32 and np.isfinite(S).all(),'Complex square S matrix')
    return S

def metrics(S: '_EDAAny') -> 'dict[str, _EDAAny]':
    S=validate_matrix(S);q=S.conj().T@S
    sigma=float(np.linalg.svd(S,compute_uv=False)[0]);eig=np.linalg.eigvalsh(np.eye(len(S))-q)
    return {'max_singular_value':sigma,'minimum_passivity_eigenvalue':float(eig.min()),'reciprocity_error':float(np.max(abs(S-S.T))),'passive':bool(sigma<=1+1e-8),'reciprocal':bool(np.max(abs(S-S.T))<=1e-8),'power_deficit_per_port':np.real(np.diag(np.eye(len(S))-q)).tolist()}

def multiport(spec: '_EDAAny') -> 'dict[str, _EDAAny]':
    req(type(spec) is dict and set(spec)=={'ports','elements','frequencies_hz'},'RF network schema')
    ports=spec['ports'];elements=spec['elements'];freq=spec['frequencies_hz']
    req(type(ports) is list and 1<=len(ports)<=16 and all(type(p) is dict and set(p)=={'node','reference_ohm'} and ident(p['node']) and p['node']!='0' and pos(p['reference_ohm']) for p in ports),'RF ports')
    portnames=[p['node'] for p in ports];req(len(set(portnames))==len(portnames),'Unique ports')
    req(type(elements) is list and 1<=len(elements)<=512,'RF element budget')
    req(type(freq) is list and 1<=len(freq)<=2000 and all(pos(f) for f in freq) and all(a<b for a,b in zip(freq,freq[1:])),'Increasing positive frequency list')
    nodes=set(portnames);names=set()
    for e in elements:
        req(type(e) is dict and {'name','kind','a','b'}<=set(e) and ident(e['name']) and e['name'] not in names and ident(e['a']) and ident(e['b']) and e['a']!=e['b'],'RF element contract')
        names.add(e['name']);nodes|={e['a'],e['b']}
        if e['kind'] in ('R','L','C'):
            req(set(e)=={'name','kind','a','b','value'} and pos(e['value']),'Positive RLC element')
        elif e['kind']=='TL':
            req(set(e)=={'name','kind','a','b','impedance_ohm','length_m','velocity_m_s','attenuation_np_m'} and all(pos(e[k]) for k in ('impedance_ohm','length_m','velocity_m_s')) and finite(e['attenuation_np_m']) and e['attenuation_np_m']>=0 and e['a']!='0' and e['b']!='0','Uniform transmission line ports')
        else:raise ValidationError('Unsupported RF network element')
    nodes=sorted(nodes-{'0'});req(len(nodes)<=128 and len(nodes)*len(freq)<=100000,'RF solve budget')
    ix={k:i for i,k in enumerate(nodes)};pi=np.array([ix[k] for k in portnames]);z=np.array([p['reference_ohm'] for p in ports]);n=len(nodes);m=len(ports)
    U=np.zeros((n,m));U[pi,np.arange(m)]=1/np.sqrt(z);G=U@U.T;rows=[]
    for f in freq:
        Y=np.zeros((n,n),complex);w=2*math.pi*f
        for e in elements:
            a,b=e['a'],e['b'];k=e['kind']
            if k=='TL':
                gl=e['length_m']*complex(e['attenuation_np_m'],w/e['velocity_m_s'])
                # stable coth/csch even for large attenuation. Reject exact
                # lossless resonance where nodal Y representation is singular.
                q=np.exp(-gl);den=1-q*q;req(abs(den)>1e-10,'Transmission line nodal resonance; use nearby frequency')
                y=(1+q*q)/(den*e['impedance_ohm']);mut=-2*q/(den*e['impedance_ohm']);i,j=ix[a],ix[b]
                Y[i,i]+=y;Y[j,j]+=y;Y[i,j]+=mut;Y[j,i]+=mut
            else:
                value=e['value'];y=1/value if k=='R' else 1/(1j*w*value) if k=='L' else 1j*w*value
                if a!='0':Y[ix[a],ix[a]]+=y
                if b!='0':Y[ix[b],ix[b]]+=y
                if a!='0' and b!='0':Y[ix[a],ix[b]]-=y;Y[ix[b],ix[a]]-=y
        V,res=csolve(Y+G,2*U)
        S=U.T@V-np.eye(m);diag=metrics(S)
        req(diag['passive'] and diag['reciprocal'],'Passive reciprocal network invariant')
        rows.append({'frequency_hz':f,'s_real':S.real.tolist(),'s_imag':S.imag.tolist(),'linear_residual':res,**diag})
    return {'status':'PASS','ports':ports,'rows':rows,'scope':'Multiport real-reference power-wave scattering from passive lumped RLC and uniform transmission lines; no fullwave geometry or measured VNA calibration'}

def s_to_z(S: '_EDAAny',z0: '_EDAAny') -> '_EDAAny':
    S=validate_matrix(S);z=np.asarray(z0,dtype=float);req(z.shape==(len(S),) and np.isfinite(z).all() and np.min(z)>0,'Positive reference impedance vector')
    D=np.diag(np.sqrt(z));X,_=csolve((np.eye(len(S))-S).T,(np.eye(len(S))+S).T)
    return D@X.T@D

def z_to_s(Z: '_EDAAny',z0: '_EDAAny') -> '_EDAAny':
    Z=validate_matrix(Z);z=np.asarray(z0,dtype=float);req(z.shape==(len(Z),) and np.isfinite(z).all() and np.min(z)>0,'Positive reference impedance vector')
    D=np.diag(1/np.sqrt(z));A=D@Z@D;X,_=csolve((A+np.eye(len(A))).T,(A-np.eye(len(A))).T)
    return X.T

def renormalize(S: '_EDAAny',old: '_EDAAny',new: '_EDAAny') -> '_EDAAny':return z_to_s(s_to_z(S,old),new)

def mixed_mode(S: '_EDAAny',reference_ohm: '_EDAAny',pairs: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    S=validate_matrix(S);z=np.asarray(reference_ohm,dtype=float);n=len(S)
    req(z.shape==(n,) and np.isfinite(z).all() and np.all(z>0) and type(pairs) is list and pairs and len(pairs)*2<=n,'Mixed mode contract')
    used=set();vectors=[];names=[]
    for pair in pairs:
        req(type(pair) is list and len(pair)==2 and all(type(i) is int and 0<=i<n and i not in used for i in pair) and pair[0]!=pair[1],'Disjoint port pairs')
        a,b=pair;req(math.isclose(z[a],z[b],rel_tol=1e-12),'Equal real reference for a differential pair')
        d=np.zeros(n);c=np.zeros(n);d[a]=1/math.sqrt(2);d[b]=-1/math.sqrt(2);c[a]=c[b]=1/math.sqrt(2)
        vectors.extend([d,c]);names.extend([f'diff_{a}_{b}',f'common_{a}_{b}']);used|={a,b}
    for i in range(n):
        if i not in used:d=np.zeros(n);d[i]=1;vectors.append(d);names.append(f'single_{i}')
    T=np.stack(vectors);out=T@S@T.T
    return out,names,metrics(out)

def to_abcd(S: '_EDAAny',z: '_EDAAny') -> '_EDAAny':
    S=validate_matrix(S);req(S.shape==(2,2) and pos(z) and abs(S[1,0])>1e-12,'Nonsingular equal-reference two-port required')
    a,b,c,d=S[0,0],S[0,1],S[1,0],S[1,1]
    return np.array([[( (1+a)*(1-d)+b*c)/(2*c),z*((1+a)*(1+d)-b*c)/(2*c)],[((1-a)*(1-d)-b*c)/(2*c*z),((1-a)*(1+d)+b*c)/(2*c)]])
def from_abcd(T: '_EDAAny',z: '_EDAAny') -> '_EDAAny':
    T=validate_matrix(T);req(T.shape==(2,2) and pos(z),'ABCD matrix and reference')
    A,B,C,D=T.ravel();den=A+B/z+C*z+D;req(abs(den)>1e-12,'Singular chain conversion')
    return np.array([[(A+B/z-C*z-D)/den,2*(A*D-B*C)/den],[2/den,(-A+B/z-C*z+D)/den]])
def cascade(S_list: '_EDAAny',z: '_EDAAny') -> '_EDAAny':
    req(type(S_list) is list and 1<=len(S_list)<=100,'Cascade length')
    T=np.eye(2,dtype=complex)
    for S in S_list:T=T@to_abcd(S,z)
    return from_abcd(T,z)
def deembed(measured: '_EDAAny',left: '_EDAAny',right: '_EDAAny',z: '_EDAAny') -> '_EDAAny':
    M=to_abcd(measured,z);L=to_abcd(left,z);R=to_abcd(right,z)
    # Condition number evaluated with dimensionless normalized chain terms.
    scale=np.diag([1.,z]);inv=np.diag([1.,1/z])
    req(np.linalg.cond(scale@L@inv)<1e10 and np.linalg.cond(scale@R@inv)<1e10,'Ill-conditioned fixture removal')
    x,_=csolve(L,M);out,_=csolve(R.T,x.T)
    return from_abcd(out.T,z)
