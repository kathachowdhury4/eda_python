"""Independent residual, spectral and high-precision acceptance checks."""
from typing import Any as _EDAAny
import math
import numpy as np
import mpmath as mp
from scipy.special import gammaln
from . import physics as k,nonlinear as nl
from ..wave5_physics import HBAR,M0,Q,EPS
from ..circuit_advanced import DEFAULT
E=[dict(type='V',a='in',b='0',value=6.),dict(type='R',a='in',b='out',value=1000.),dict(type='D',a='out',b='0',value=1e-100)]
D={
'D04-F03':(nl.newton,dict(elements=E,thermal_voltage=.025,tol=1e-11),'Safeguarded scaled nonlinear MNA with monotone diode elimination'),
'D04-F04':(nl.source_step,dict(elements=E,thermal_voltage=.025,tol=1e-11),'Source continuation with reduced monotone diode solve'),
'D04-F05':(nl.gmin_step,dict(elements=E,thermal_voltage=.025,tol=1e-11),'Gmin continuation with scaled residual and monotone diode solve'),
'D04-F14':(k.harmonic,dict(resistance=1e150,capacitance=1e150,omega=1e150,amplitudes=[0.,1e150]),'Wide-exponent spectral transfer response'),
'D04-F24':(k.state_space,dict(a=[[-1.]],b=[[1.]],c=[[1.]],d=[[0.]],x0=[0.],inputs=[[1.]]*5000,dt=.001),'Diagonal ZOH discretization and vectorized recurrence'),
'D04-F20':(k.polezero,dict(numerator=[1.,1e150,1.],denominator=[1.,1e150,1.]),'Cancellation-safe quadratic and variable-scaled pole extraction'),
'D01-F08':(k.schrodinger,dict(nodes=300,sheet_density=0.,iterations=100),'Exact discrete well eigenpair and adaptive Hartree band solve'),
'D02-F05':(k.pearson,dict(mean=1e-310,sigma=2e-311,skew=0.,dose=1e-20,depth_max=3e-310,points=501),'Log-domain and normalized clipped implantation quadrature'),
'D14-F03':(k.mom,dict(radius=1e149,separation=1e150,voltage=1.),'Antisymmetric panel eigenmode solve'),
'D14-F04':(k.bem,dict(radius=.01,voltage=1.,panels=600),'Constant-mode singular quadrature correction for spherical BEM'),
'D14-F05':(k.fit,dict(cells=1000),'Exact uniform-grid flux-conserving elimination'),
'D15-F15':(k.orthotropic,dict(young=[1e-150,1e150,1e150],shear=[1e100]*3,poisson=[1e-151,0.,1e-151],alpha=[1e-10]*3,delta_t=1.,strain=[0.,0.,0.]),'Dimensionless compliance equilibration'),
'D13-F15':(k.passive_fit,dict(frequencies=[1e149,2e149,3e149,4e149],real=[1.5,1.2,1.1,1+1/17],imag=[-.5,-.4,-.3,-4/17],poles=[1e149]),'Column-conditioned passive nonnegative rational fitting'),
}
def close(a: '_EDAAny',b: '_EDAAny',rtol: 'float'=1e-8,atol: 'float'=1e-13) -> '_EDAAny':
    a=np.asarray(a,dtype=float);b=np.asarray(b,dtype=float)
    return a.shape==b.shape and bool(np.allclose(a,b,rtol=rtol,atol=atol))
def nonlinear_cert(fid: '_EDAAny',p: '_EDAAny',o: '_EDAAny') -> 'bool':
    m=o['metrics'];V=o['node_voltages'];els=p['elements'];T=p['thermal_voltage'];balance={x:mp.mpf(0) for x in V if x!='0'}
    if V.get('0')!=0 or m['probe_v']!=V[p['probe']]:return False
    with mp.workdps(90):
        nodes=set(V);sources=[];scale=mp.mpf(0)
        for e in els:
            a,b=e['a'],e['b'];val=mp.mpf(e['value']);v=mp.mpf(V[a])-mp.mpf(V[b])
            if e['type']=='V':
                if abs(v-val)>max(mp.mpf(p['tol'])*5,abs(val)*mp.mpf('1e-10')):return False
                sources.append((a,b));continue
            current=v/val if e['type']=='R' else val if e['type']=='I' else val*mp.expm1(v/T)
            scale=max(scale,abs(current))
            if a!='0':balance[a]+=current
            if b!='0':balance[b]-=current
        # Source currents are eliminated independently by least-squares KCL.
        A=np.zeros((len(balance),len(sources)));names=list(balance)
        for j,(a,b) in enumerate(sources):
            if a!='0':A[names.index(a),j]=1.
            if b!='0':A[names.index(b),j]=-1.
        rhs=np.array([float(v) for v in balance.values()])
        q=np.linalg.lstsq(A,-rhs,rcond=None)[0] if sources else np.array([])
        residual=np.linalg.norm(A@q+rhs,np.inf)
        if residual>max(5*p['tol'],float(scale)*1e-9):return False
    h=o['continuation'];return bool(h and h[-1]['source_scale']==1 and h[-1]['gmin_s']==0 and m['residual']<=p['tol'] and all(t['residual']<=p['tol'] for t in h))
def certify(fid: '_EDAAny',p: '_EDAAny',o: '_EDAAny') -> '_EDAAny':
    m=o['metrics']
    if fid in ('D04-F03','D04-F04','D04-F05'):return nonlinear_cert(fid,p,o)
    if fid=='D04-F14':
        with mp.workdps(70):
            h=[mp.mpf(v)/(1+1j*mp.mpf(i)*p['omega']*mp.mpf(p['resistance'])*p['capacitance']) for i,v in enumerate(p['amplitudes'])]
            return close(o['series']['real'],[float(q.real) for q in h],atol=0) and close(o['series']['imag'],[float(q.imag) for q in h],atol=0) and math.isclose(m['first_harmonic'],float(abs(h[1])),rel_tol=1e-11)
    if fid=='D04-F24':
        # Independent propagation: expm_multiply on augmented state and held input.
        from scipy.sparse.linalg import expm_multiply
        A=np.asarray(p['a']);B=np.asarray(p['b']);C=np.asarray(p['c']);D=np.asarray(p['d']);U=np.asarray(p['inputs']);x=np.asarray(p['x0']);n=len(x);d=B.shape[1]
        if n==1:
            a=float(A[0,0]);dt=p['dt'];f=math.exp(a*dt);g=math.expm1(a*dt)/a if a else dt;y=[]
            for u in U:x=f*x+g*(B@u);y.append(C@x+D@u)
        else:
            M=np.block([[A,B],[np.zeros((d,n+d))]])*p['dt'];y=[]
            for u in U:x=expm_multiply(M,np.r_[x,u])[:n];y.append(C@x+D@u)
        return close(o['outputs'],y) and close(m['final_output'],y[-1][0]) and close(o['series']['first_output'],np.asarray(y)[:,0])
    if fid=='D04-F20':
        # Reconstruct normalized coefficients from every root, in high precision.
        with mp.workdps(120):
            for coeff,roots in [(p['denominator'],o['poles']),(p['numerator'],o['zeros'])]:
                if len(roots)!=len(coeff)-1:return False
                c=[mp.mpc(1)]
                for z in roots:
                    v=mp.mpc(*z);d=[mp.mpc(0)]*(len(c)+1)
                    for i,w in enumerate(c):d[i]+=w;d[i+1]-=w*v
                    c=d
                for v,w in zip(c,coeff):
                    target=mp.mpf(w)/coeff[0]
                    if abs(v-target)>mp.mpf('1e-7')*max(abs(target),mp.mpf('1e-300')):return False
        return m['zero_count']==len(o['zeros']) and m['stable']==all(z[0]<0 for z in o['poles']) and m['max_pole_real']==max(z[0] for z in o['poles'])
    if fid=='D01-F08':
        dx=p['length']/(p['nodes']+1);n=p['nodes'];a=HBAR**2/(2*p['mass_ratio']*M0*Q*dx**2)
        prob=np.asarray(o['series']['probability_m_inv']);pot=np.asarray(o['series']['potential_ev'])
        if len(prob)!=n+2 or len(pot)!=n+2 or min(prob)<0 or prob[0]!=0 or prob[-1]!=0 or pot[0]!=0 or pot[-1]!=0:return False
        w=np.sqrt(prob[1:-1]*dx);res=(2*a+pot[1:-1]-m['ground_ev'])*w-a*(np.r_[0,w[:-1]]+np.r_[w[1:],0])
        if np.linalg.norm(res,np.inf)>1e-7*max(abs(m['ground_ev']),a):return False
        target=Q*p['sheet_density']*prob[1:-1]*dx**2/p['epsilon'];err=2*pot[1:-1]-pot[:-2]-pot[2:]-target
        if np.linalg.norm(err,np.inf)>1e-6*max(1e-8,np.max(abs(target)),np.max(abs(pot))):return False
        if not math.isclose(m['normalization'],1.,rel_tol=1e-9) or not math.isclose(m['charge_c_m2'],-Q*p['sheet_density'],rel_tol=1e-9,abs_tol=1e-100) or m['residual_ev']>1e-6:return False
        if p['sheet_density']==0:
            eigen=4*a*math.sin(math.pi/(2*(n+1)))**2
            return math.isclose(m['ground_ev'],eigen,rel_tol=1e-8)
        return True
    if fid=='D02-F05':
        # Independent standardized Pearson III PDF with long-exponent scaling.
        x=np.asarray(o['series']['depth_m']);z=(x-p['mean'])/p['sigma'];s=p['skew']
        if len(x)!=p['points'] or not close(x,np.linspace(0,p['depth_max'],p['points']),atol=0):return False
        if abs(s)<1.6e-5:L=-z*z/2
        else:
            beta=2/s;alpha=beta*beta;t=beta*(z+beta);L=np.full_like(z,-np.inf);w=t>0;L[w]=(alpha-1)*np.log(t[w])-t[w]
        v=np.exp(L-max(L));weights=np.ones(len(v));weights[[0,-1]]=.5;v/=np.sum(v*weights)
        # Compare normalized cell probability, avoiding density*dx intermediate overflow.
        actual=np.asarray(o['series']['concentration_m3'],dtype=np.longdouble)*np.longdouble(p['depth_max']/(len(v)-1))/np.longdouble(p['dose'])
        return close(actual,v,rtol=1e-7,atol=1e-12) and math.isclose(m['dose_m2'],p['dose'],rel_tol=1e-8) and math.isclose(m['centroid_m'],float(np.sum(v*weights*x)),rel_tol=1e-8,abs_tol=0)
    if fid=='D14-F03':
        with mp.workdps(70):
            r=mp.mpf(p['radius']);d=mp.mpf(p['separation']);a=mp.pi*r*r
            s=r/(2*EPS);t=a/(4*mp.pi*EPS*d);q=a*mp.mpf(p['voltage'])/(s-t);c=q/(2*p['voltage'])
            return math.isclose(m['capacitance_f'],float(c),rel_tol=1e-9) and close(o['panel_charge_c'],[float(q),-float(q)],atol=0) and m['symmetry_error']<=abs(float(q))*1e-9
    if fid=='D14-F04':
        r=p['radius'];v=p['voltage'];points=np.asarray(o['points_m']);sig=np.asarray(o['charge_density'])
        ref=4*math.pi*EPS*r
        return len(points)==len(sig)==p['panels'] and close(np.linalg.norm(points/r,axis=1),np.ones(len(points))) and close(sig,np.ones(len(sig))*EPS*v/r,rtol=1e-7,atol=0) and math.isclose(m['capacitance_f'],ref,rel_tol=1e-7) and math.isclose(m['total_charge_c'],ref*v,rel_tol=1e-7) and m['residual_v']<=abs(v)*1e-7
    if fid=='D14-F05':
        x=np.asarray(o['series']['x']);v=np.asarray(o['series']['voltage']);c=p['cells']
        with mp.workdps(70):C=float(mp.mpf(p['epsilon'])*p['area']/p['length'])
        return len(x)==len(v)==c+1 and close(x,np.linspace(0,p['length'],c+1),atol=0) and close(v,np.linspace(0,p['voltage'],c+1),atol=0) and math.isclose(m['capacitance_f'],C,rel_tol=1e-8) and m['flux_balance_c']<=C*p['voltage']*1e-7
    if fid=='D15-F15':
        with mp.workdps(400 if max(p['young'])/min(p['young'])>1e80 else 100):
            E=list(map(mp.mpf,p['young']));S=mp.diag([1/e for e in E])
            for (i,j),nu in zip(((0,1),(1,2),(0,2)),p['poisson']):S[i,j]=S[j,i]=-mp.mpf(nu)/E[i]
            s=mp.lu_solve(S,mp.matrix([mp.mpf(x)-mp.mpf(a)*p['delta_t'] for x,a in zip(p['strain'],p['alpha'])]));theta=mp.radians(p['angle']);R=mp.matrix([[mp.cos(theta),-mp.sin(theta),0],[mp.sin(theta),mp.cos(theta),0],[0,0,1]]);T=R*mp.diag(list(s))*R.T
            expected=np.array([[float(T[i,j]) for j in range(3)] for i in range(3)])
        stress=np.asarray(o['stress_tensor']);return close(stress,expected,rtol=1e-8,atol=max(1e-13,float(np.max(abs(expected)))*1e-12)) and close([m['stress_x_pa'],m['stress_y_pa'],m['stress_z_pa']],np.diag(stress))
    if fid=='D13-F15':
        f=np.asarray(p['frequencies']);pole=np.asarray(p['poles']);H=np.c_[np.ones(len(f)),1/(pole+1j*f[:,None])]
        col=np.max(abs(H),axis=0);B=H/col;c=np.asarray(o['coefficients']);y=np.asarray(p['real'])+1j*np.asarray(p['imag']);pred=B@(c*col)
        scale=max(np.max(abs(y)),np.finfo(float).tiny);e=(pred-y)/scale;g=(B.conj().T@e).real
        active=c*col/scale>1e-9
        return bool(np.all(c>=0) and m['passive_construction'] and np.all(g>=-1e-7) and np.all(abs(g[active])<1e-7) and close(o['fitted_real'],pred.real) and close(o['fitted_imag'],pred.imag) and math.isclose(m['rmse'],float(np.sqrt(np.mean(abs(e)**2))*scale),abs_tol=1e-10*scale,rel_tol=1e-7))
    raise KeyError(fid)
