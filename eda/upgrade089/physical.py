"""Physical extraction, pattern DRC, typed provenance and reference comparison."""
from typing import Any as _EDAAny
import hashlib,math
import numpy as np
from scipy.optimize import least_squares
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from ..spec import require

def pattern_spacing(boxes: '_EDAAny',minimum_by_pair: '_EDAAny') -> 'list[_EDAAny]':
    from ..upgrade083.layout import distance
    bad=[]
    for i,a in enumerate(boxes):
        for j,b in enumerate(boxes[:i]):
            pair=':'.join(sorted([a['pattern'],b['pattern']]))
            if pair in minimum_by_pair:
                d=distance(a['box'],b['box'])
                if d<minimum_by_pair[pair]:bad.append(dict(pair=[j,i],distance=d,required=minimum_by_pair[pair]))
    return bad
def capacitance_matrix(nodes: '_EDAAny',mutual: '_EDAAny',ground: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(len(nodes)==len(set(nodes)) and len(nodes)>0 and set(ground)<=set(nodes),"Capacitance nodes")
    n=len(nodes);ix={k:i for i,k in enumerate(nodes)};C=np.zeros((n,n))
    for a,b,c in mutual:
        require(a!=b and c>=0 and a in ix and b in ix,"Mutual capacitance")
        i,j=ix[a],ix[b];C[i,i]+=c;C[j,j]+=c;C[i,j]-=c;C[j,i]-=c
    for a,c in ground.items():require(c>=0,"Ground capacitance");C[ix[a],ix[a]]+=c
    return dict(matrix=C,charge_sum=C.sum(0),minimum_eigenvalue=float(np.linalg.eigvalsh(C).min()))
def substrate_network(coords: '_EDAAny',edges: '_EDAAny',contacts: '_EDAAny',source_currents: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    n=len(coords);require(1<=n<=10000 and len(contacts)>0,"Substrate mesh")
    x=np.asarray(coords,float);require(x.shape==(n,3),"Substrate nodes")
    r=[];c=[];v=[]
    for a,b,rho,area in edges:
        require(0<=a<n and 0<=b<n and a!=b and rho>0 and area>0,"Substrate edge");length=np.linalg.norm(x[a]-x[b]);require(length>0,"Edge length");g=area/(rho*length)
        r.extend([a,a,b,b]);c.extend([a,b,a,b]);v.extend([g,-g,-g,g])
    A=coo_matrix((v,(r,c)),shape=(n,n)).tocsr();V=np.zeros(n);f=np.array([k for k,val in contacts],int);require(len(set(f))==len(f) and np.all((f>=0)&(f<n)),"Contact nodes");V[f]=[v for k,v in contacts]
    I=np.asarray(source_currents,float);require(I.shape==(n,),"Current vector")
    free=np.setdiff1d(np.arange(n),f)
    if len(free):V[free]=spsolve(A[free][:,free],I[free]-A[free][:,f]@V[f])
    require(np.isfinite(V).all(),"Unanchored substrate")
    return dict(voltage=V,residual=float(np.max(abs((A@V-I)[free]),initial=0)))
def saturation_fit(vgs: '_EDAAny',vds: '_EDAAny',current: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    """Three parameter long-channel MOS fit, NOT BSIM."""
    vg,vd,y=map(lambda x:np.asarray(x,float),(vgs,vds,current));require(vg.shape==vd.shape==y.shape and vg.ndim==1 and len(vg)>=5 and np.all(vd>=0) and np.all(y>=0),"Device data")
    def pred(p: '_EDAAny') -> '_EDAAny':
        u=np.maximum(vg-p[0],0);d=np.minimum(vd,u);return p[1]*(u*d-d*d/2)*(1+p[2]*vd)
    scale=max(y.max(),1e-30);r=least_squares(lambda p:(pred(p)-y)/scale,[float(vg.min()),scale/max(np.ptp(vg)**2,1e-8),.01],bounds=([-10,0,0],[10,np.inf,np.inf]),gtol=1e-12,ftol=1e-12,xtol=1e-12)
    return dict(threshold=r.x[0],beta=r.x[1],lambda_channel=r.x[2],relative_rmse=float(np.linalg.norm(pred(r.x)-y)/max(np.linalg.norm(y),1e-30)),scope="long-channel MOS fit; not BSIM or foundry qualified")
def nqs_charge(times: '_EDAAny',voltages: '_EDAAny',C: '_EDAAny',tau: '_EDAAny',initial_charge: 'float'=0.) -> 'dict[_EDAAny, _EDAAny]':
    t=np.asarray(times,float);v=np.asarray(voltages,float);require(t.shape==v.shape and t.ndim==1 and len(t)>1 and np.all(np.diff(t)>0) and C>0 and tau>0,"NQS data")
    q=[float(initial_charge)];i=[]
    for dt,a in zip(np.diff(t),v[1:]):
        new=C*a+(q[-1]-C*a)*math.exp(-dt/tau);i.append((new-q[-1])/dt);q.append(new)
    return dict(charge=q,current=i,conservation_residual=float(abs(np.dot(i,np.diff(t))-(q[-1]-q[0]))))
def noise_correlation(pairs: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    """Hermitian cross-spectral covariance eigenvalue check."""
    a=np.asarray(pairs,float);require(a.ndim==3 and a.shape[0]==a.shape[1] and a.shape[2]==2,"Complex noise matrix")
    C=a[:,:,0]+1j*a[:,:,1];require(np.max(abs(C-C.conj().T))<1e-10,"Non-Hermitian noise")
    e=np.linalg.eigvalsh(C);return dict(eigenvalues=e,passive=bool(e.min()>=-1e-12))
def provenance(blob: 'str',expected_sha256: '_EDAAny',license_id: 'str',allowed_licenses: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(type(blob) is str and len(blob)<=2000000 and type(license_id) is str,"Artifact provenance")
    h=hashlib.sha256(blob.encode()).hexdigest();return dict(sha256=h,hash_match=h==expected_sha256,declared_license_allowed=license_id in allowed_licenses,accepted=h==expected_sha256 and license_id in allowed_licenses,scope="caller policy and declared license; no verification of legal authorization")
def reference_compare(expected: '_EDAAny',actual: '_EDAAny',tolerances: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(set(expected)==set(actual)==set(tolerances) and len(expected)>0,"Reference identity")
    rows=[]
    for k in sorted(expected):
        a=np.asarray(actual[k],float);b=np.asarray(expected[k],float);tol=float(tolerances[k]);require(a.shape==b.shape and a.size>0 and np.isfinite(a).all() and np.isfinite(b).all() and tol>=0,"Reference values")
        error=float(np.linalg.norm(a-b)/max(np.linalg.norm(b),1e-30));rows.append(dict(id=k,relative_error=error,pass_check=error<=tol))
    return dict(rows=rows,passed=all(x['pass_check'] for x in rows),scope="caller supplied reference comparison; independence not established")
def hot_carrier_fit(stress_time: '_EDAAny',field: '_EDAAny',degradation: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    t,e,d=map(lambda x:np.asarray(x,float),(stress_time,field,degradation));require(t.shape==e.shape==d.shape and len(t)>=4 and np.all(t>0) and np.all(e>0) and np.all(d>0),"HCI fit data")
    X=np.column_stack([np.ones(len(t)),np.log(t),np.log(e)]);require(np.linalg.matrix_rank(X)==3,"Unidentifiable fit")
    a=np.linalg.lstsq(X,np.log(d),rcond=None)[0];return dict(amplitude=float(np.exp(a[0])),time_exponent=a[1],field_exponent=a[2],log_rmse=float(np.sqrt(np.mean((X@a-np.log(d))**2))))
