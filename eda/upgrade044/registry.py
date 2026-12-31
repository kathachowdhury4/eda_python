"""Independent numerical and geometric checks for checkpoint 044."""
from typing import Any as _EDAAny
from eda.architecture import handled_error as _eda_handled_error
import math,time,itertools
import numpy as np
import mpmath as mp
from ..models import MODELS
from ..spec import clean
from ..upgrade036.registry import error
from ..upgrade040.registry import observe as scalar_observe
from . import kernels as k
N={
'D04-F16':(k.covariance,'covariance',dict(conversion=[[1e-200],[1e150]],noise=[1e-150]),'Square-root covariance propagation'),
'D04-F21':(k.adjoint,'output,sensitivity',dict(g=[[1.,0.,0.],[0.,1.,0.],[0.,0.,1.]],b=[1e100,1.,-1e100],c=[1.,1.,1.],dg=[[0.,0.,0.]]*3,db=[1e100,1.,-1e100]),'Equilibrated adjoint and compensated contractions'),
'D14-F18':(k.slab,'effective_index,normalized_frequency',dict(half_width=1e6,wavelength=1e-9),'Nonsingular even-mode dispersion root'),
'D15-F11':(k.rans,'wall_velocity,center_velocity,@velocity_m_s',dict(half_height=1e-100,nu=1e-200,pressure_gradient=1e-100,mixing=0.,n=10),'Wide-exponent local shear balance'),
'D18-F13':(k.flex,'strain,arc_length_m',dict(radius=1e150,thickness=1e149,angle_deg=5e-324),'Balanced circular bend arithmetic'),
'D19-F20':(k.constrained,'acquisition',dict(means=[38.,37.9],sigmas=[1.,1.],constraint_means=[0.,0.],constraint_sigmas=[1.,1.],incumbent=0.,bound=0.),'Log-domain constrained improvement'),
}
D={
'D04-F15':(k.periodic_ac,dict(g0=2.,g1=1.5,c=.1,frequency=.5,modulation=.01,harmonics=20),'Tridiagonal harmonic balance'),
'D18-F09':(k.refine,dict(vertices=[[0.,0.,0.],[1e150,0.,0.],[0.,1e-200,0.],[0.,0.,1e-200]],values=[0.,1.,2.,3.]),'Exact longest-edge predicates and oriented bisection'),
}
from . import extra_reference as extra
N.update(extra.N)
D.update(extra.D)
from . import mna_reference as circuit
D.update(circuit.D)
from . import digital_reference as digital
D.update(digital.D)
def observe(o: '_EDAAny',key: '_EDAAny') -> '_EDAAny':
    if key=="probabilities":return np.asarray([o[key][x] for x in sorted(o[key])],float)
    if key in ('covariance','acquisition'):return np.asarray(o[key],float).ravel()
    return scalar_observe(o,key)
def reference(fid: '_EDAAny',p: '_EDAAny') -> '_EDAAny':
    if fid in extra.N:return extra.reference(fid,p)
    with mp.workdps(160):
        a={x:mp.mpf(y) for x,y in p.items() if type(y) in (int,float)}
        if fid=='D04-F16':
            H=mp.matrix(p['conversion']);S=mp.diag(p['noise']);C=H*S*H.T;z=[C[i,j] for i in range(C.rows) for j in range(C.cols)]
        elif fid=='D04-F21':
            G=mp.matrix(p['g']);b=mp.matrix(p['b']);c=mp.matrix(p['c']);x=mp.lu_solve(G,b);dx=mp.lu_solve(G,mp.matrix(p['db'])-mp.matrix(p['dg'])*x);z=[(c.T*x)[0],(c.T*dx)[0]]
        elif fid=='D14-F18':
            v=2*mp.pi*a['half_width']/a['wavelength']*mp.sqrt(a['core']**2-a['cladding']**2)
            # Independent angle formulation of tangent dispersion.
            V=float(v);lo=0.;hi=min(V,math.pi/2)
            for _ in range(64):
                u=(lo+hi)/2
                if u < math.atan2(math.sqrt(max(0.,1-(u/V)**2)),u/V):lo=u
                else:hi=u
            u=mp.mpf((lo+hi)/2);ne=mp.sqrt(a['core']**2-(u*a['wavelength']/(2*mp.pi*a['half_width']))**2);z=[ne,v]
        elif fid=='D15-F11':
            # Reference evaluates positive root using independent reciprocal formula in arbitrary precision.
            y=list(map(mp.mpf,np.linspace(0,p['half_height'],p['n']+1).tolist()));shear=[]
            for x in y:
                tau=a['pressure_gradient']*(a['half_height']-x);ell=a['mixing']*x;visc=a['nu']
                shear.append(tau/visc if ell==0 else 2*tau/(visc+mp.sqrt(visc*visc+4*ell*ell*tau)))
            u=[mp.mpf(0)]
            for i in range(len(y)-1):u.append(u[-1]+(shear[i]+shear[i+1])*(y[i+1]-y[i])/2)
            z=[0,u[-1]]+u
        elif fid=='D18-F13':z=[a['thickness']/(2*a['radius']),a['radius']*mp.pi*a['angle_deg']/180]
        elif fid=='D19-F20':
            z=[]
            for m,s,c,cs in zip(p['means'],p['sigmas'],p['constraint_means'],p['constraint_sigmas']):
                d=a['incumbent']-mp.mpf(m);s=mp.mpf(s);prob=mp.erfc((mp.mpf(c)-a['bound'])/(mp.sqrt(2)*cs))/2 if cs else int(c<=p['bound'])
                if s:
                    t=d/s;ei=d*mp.erfc(-t/mp.sqrt(2))/2+s*mp.exp(-t*t/2)/mp.sqrt(2*mp.pi)
                else:ei=max(d,0)
                z.append(max(ei,0)*prob)
        else:raise KeyError(fid)
        return np.asarray([float(x) for x in z],float)
def checks(fid: '_EDAAny',p: '_EDAAny',o: '_EDAAny') -> 'dict[str, _EDAAny]':
    values=observe(o,N[fid][1]);ch={'finite':bool(np.isfinite(values).all())}
    if fid in ('D01-F18','D12-F07'):ch['probability_bounds']=bool(((values>=0)&(values<=1)).all())
    if fid=='D12-F07':ch['output_consistency']=bool(o['metrics']['first_output_probability']==o['probabilities'][p['net']['outputs'][0]])
    if fid=='D04-F16':
        C=np.asarray(o['covariance']);ch.update(symmetry=bool(np.allclose(C,C.T,rtol=1e-12,atol=0)),nonnegative_diagonal=bool((np.diag(C)>=0).all()),output_consistency=bool(o['metrics']['output_psd']==C[0,0]))
    elif fid=='D14-F18':ch['guided']=bool(o['metrics']['guided'])
    elif fid=='D15-F11':ch.update(nonnegative=bool((values>=0).all()),monotone=bool(np.all(np.diff(o['series']['velocity_m_s'])>=0)),shear_residual=bool(o['metrics']['shear_residual']<=1e-9*p['pressure_gradient']*p['half_height']))
    elif fid=='D18-F13':ch['strain_bound']=bool(0<=values[0]<1)
    elif fid=='D19-F20':ch.update(nonnegative=bool((values>=0).all()),argmax=bool(o['metrics']['selected_index']==int(np.argmax(reference(fid,p)))))
    return ch
def certify(fid: '_EDAAny',p: '_EDAAny',o: '_EDAAny') -> '_EDAAny':
    if fid in extra.D:return extra.certify(fid,p,o)
    if fid in circuit.D:return circuit.certify(fid,p,o)
    if fid in digital.D:return digital.certify(fid,p,o)
    m=o['metrics']
    if fid=='D04-F15':
        h=p['harmonics'];j=np.arange(-h,h+1);A=np.diag(p['g0']+1j*p['c']*(p['frequency']+j*p['modulation']));A+=np.diag(np.full(2*h,p['g1']/2),1)+np.diag(np.full(2*h,p['g1']/2),-1);b=np.zeros(len(j),complex);b[h]=1
        ref=abs(np.linalg.solve(A,b));return o['sideband']==j.tolist() and np.allclose(o['amplitude'],ref,rtol=1e-9,atol=1e-14) and math.isclose(m['center_gain'],ref[h],rel_tol=1e-9) and m['residual']<=1e-8
    if fid=='D18-F09':
        # Independent arbitrary precision determinant, edge lengths and interpolation.
        with mp.workdps(800 if max(abs(x) for v in p['vertices'] for x in v)>1e50 else 80):
            v=[list(map(mp.mpf,row)) for row in p['vertices']]
            def vol(a: '_EDAAny') -> '_EDAAny':return mp.det(mp.matrix([[a[i][j]-a[0][j] for j in range(3)] for i in (1,2,3)]))/6
            def dist(pair: '_EDAAny') -> '_EDAAny':a,b=pair;return mp.fsum((x-y)**2 for x,y in zip(v[a],v[b]))
            a,b=max(itertools.combinations(range(4),2),key=dist);mid=[float((x+y)/2) for x,y in zip(v[a],v[b])]
            g=o['geometry'];vv=g['vertices_m'];tet=g['tetrahedra'];expected=abs(vol(v))
            if len(vv)!=5 or len(tet)!=2 or vv[:4]!=p['vertices'] or vv[4]!=mid:return False
            if {frozenset(t) for t in tet}!={frozenset(4 if i==j else i for i in range(4)) for j in (a,b)}:return False
            cv=[vol([list(map(mp.mpf,vv[i])) for i in t]) for t in tet]
            return min(cv)>0 and math.isclose(float(sum(cv)),float(expected),rel_tol=1e-10) and math.isclose(m['volume'],float(expected),rel_tol=1e-10) and m['children']==2 and o['field']['nodal_values']==p['values']+[(p['values'][a]+p['values'][b])/2]
    raise KeyError(fid)
def compare(fid: '_EDAAny',parameters: '_EDAAny'=None,*,include_output: 'bool'=True) -> 'dict[_EDAAny, _EDAAny]':
    model=MODELS[fid];p=model.parameters(parameters);v=(N if fid in N else D)[fid];fn=v[0];rows=[];outputs={}
    ref=reference(fid,p) if fid in N else None
    for name,f in [('core',model.solver),('upgrade',fn)]:
        try:
            t=[]
            for _ in range(3):
                start=time.perf_counter();o=clean(f(**p));t.append(time.perf_counter()-start)
            if fid in N:
                e=error(observe(o,v[1]),ref);ch=checks(fid,p,o)
            else:
                ok=bool(certify(fid,p,o));e=0. if ok else 1.;ch={'independent_verification':ok}
            grade=100*max(0.,1-e)
            rows.append(dict(option=name,grade=grade,error=e,eligible=grade>=95 and all(ch.values()),checks=ch,seconds=float(np.median(t))));outputs[name]=o
        except Exception as e:rows.append(dict(option=name,grade=None,eligible=False,failure=type(e).__name__,message=_eda_handled_error(e)[:160]))
    c,u=rows;better=u['eligible'] and (not c['eligible'] or (c['error']>1e-14 and u['error']<c['error']*.5) or u['seconds']*2<c['seconds']);pick='upgrade' if better else 'core' if c['eligible'] else None
    r=dict(family_id=fid,upgrade_id=fid+'-U044',principle=v[-1],comparison=rows,material_improvement=better,selected=pick,scope=model.scope)
    if include_output:r['output']=outputs.get(pick)
    return r
