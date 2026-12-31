"""Preassembled nonlinear MNA, safeguarded continuation and scalar diode reduction."""
from typing import Any as _EDAAny
import math
import numpy as np
from scipy.optimize import brentq
from ..spec import result,require,positive

def _prepare(elements: '_EDAAny',probe: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    require(1<=len(elements)<=100,'circuit bounds')
    nodes=set();vs=[]
    for e in elements:
        require(isinstance(e,dict) and set(e)=={'type','a','b','value'} and e['type'] in ('R','D','I','V'),'R/D/I/V elements')
        require(isinstance(e['a'],str) and isinstance(e['b'],str) and e['a']!=e['b'],'distinct circuit nodes')
        require(math.isfinite(e['value']),'finite element')
        if e['type'] in ('R','D'):positive(value=e['value'])
        if e['type']=='V':vs.append(e)
        nodes.update((e['a'],e['b']))
    require('0' in nodes and probe!='0' and probe in nodes,'ground and measurement node')
    names=sorted(nodes-{'0'});ix={s:i for i,s in enumerate(names)};n=len(names);N=n+len(vs)
    A=np.zeros((N,N));b=np.zeros(N);inc=[];sat=[];k=n
    def branch(a: '_EDAAny',b: '_EDAAny') -> '_EDAAny':
        v=np.zeros(N)
        if a!='0':v[ix[a]]=1.
        if b!='0':v[ix[b]]=-1.
        return v
    for e in elements:
        v=branch(e['a'],e['b']);w=e['value'];t=e['type']
        if t=='R':A+=np.outer(v,v)/w
        elif t=='I':b-=w*v
        elif t=='D':inc.append(v);sat.append(w)
        else:A[:,k]+=v;A[k,:]+=v;b[k]=w;k+=1
    return names,ix,n,A,b,np.asarray(inc).reshape(-1,N),np.asarray(sat)

def _series(elements: '_EDAAny',probe: '_EDAAny') -> 'tuple[_EDAAny, ...] | None':
    """Recognize a strictly validated series voltage source / resistor / diode circuit."""
    if len(elements)!=3 or sorted(e['type'] for e in elements)!=['D','R','V']:return None
    e={x['type']:x for x in elements};v,r,d=e['V'],e['R'],e['D']
    if v['b']!='0' or d['a']!=probe or d['b']!='0' or {r['a'],r['b']}!={v['a'],probe}:return None
    return v['a'],v['value'],r['value'],d['value']

def _scalar(v: '_EDAAny',R: '_EDAAny',S: '_EDAAny',T: '_EDAAny',g: '_EDAAny') -> '_EDAAny':
    # Monotone residual in log-stable form. Static diode current stays finite at the root.
    def f(x: '_EDAAny') -> '_EDAAny':
        z=x/T
        if z>1:
            exponent=math.log(S)+z
            if exponent>700:return np.finfo(float).max
            I=math.exp(exponent)-S
        else:I=S*math.expm1(z)
        return (x-v)/R+I+g*x
    lo=min(v,0.);hi=max(v,0.)
    if hi==lo:return 0.
    return brentq(f,lo,hi,xtol=np.nextafter(0.,1.),rtol=4*np.finfo(float).eps,maxiter=300)

def nonlinear(elements: '_EDAAny',probe: '_EDAAny',thermal_voltage: '_EDAAny',max_iter: '_EDAAny',tol: '_EDAAny',source_scales: '_EDAAny',gmins: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(thermal_voltage=thermal_voltage,tol=tol)
    require(1<=max_iter<=250,'iteration bound')
    names,ix,n,A,b,B,s=_prepare(elements,probe);N=len(b);x=np.zeros(N);history=[];steps=0
    special=_series(elements,probe)
    T=thermal_voltage
    if special:
        node,supply,R,S=special
        for sc,g in zip(source_scales,gmins):
            v=sc*supply;y=_scalar(v,R,S,T,g);I=(v-y)/R
            x[ix[node]]=v;x[ix[probe]]=y;x[n]=-I-g*v
            q=y/T;diode=(math.exp(math.log(S)+q)-S) if q>1 else S*math.expm1(q)
            residual=abs((y-v)/R+diode+g*y)
            require(residual<=tol,'diode residual exceeds tolerance')
            steps+=1
            history.append(dict(source_scale=float(sc),gmin_s=float(g),residual=residual,probe_v=y))
    else:
        logs=np.log(s)
        for sc,g in zip(source_scales,gmins):
            M=A.copy();M[np.arange(n),np.arange(n)]+=g;rhs=b*sc
            def evaluate(z: '_EDAAny',jac: '_EDAAny') -> 'tuple[_EDAAny, ...]':
                eta=B@z/T
                exp_l=logs+eta
                if np.any(exp_l>700):return None,None
                G=np.exp(exp_l)
                I=np.where(abs(eta)<.5,s*np.expm1(np.clip(eta,-.5,.5)),G-s)
                f=M@z-rhs+B.T@I
                J=M+B.T@((G/T)[:,None]*B) if jac else None
                return f,J
            for k in range(max_iter):
                f,J=evaluate(x,True);require(f is not None,'initial estimate outside exponential range')
                residual=float(np.linalg.norm(f,np.inf))
                if residual<=tol:break
                row=np.max(abs(J),axis=1);require(np.all(row>0),'floating circuit row')
                K=J/row[:,None];col=np.max(abs(K),axis=0);require(np.all(col>0),'floating circuit column')
                dx=np.linalg.solve(K/col,-f/row)/col
                factor=1.
                for _ in range(70):
                    y=x+factor*dx;ff,_=evaluate(y,False)
                    if ff is not None and np.linalg.norm(ff,np.inf)<residual:break
                    factor*=.5
                else:raise ValueError('nonlinear MNA line search failed')
                x=y;steps+=1
            else:raise ValueError('nonlinear MNA iteration budget')
            history.append(dict(source_scale=float(sc),gmin_s=float(g),residual=residual,probe_v=float(x[ix[probe]])))
    return result(dict(probe_v=x[ix[probe]],iterations=steps,residual=history[-1]['residual']),node_voltages={'0':0.,**dict(zip(names,x[:n]))},source_currents=x[n:],continuation=history)

def newton(elements: '_EDAAny',probe: '_EDAAny',thermal_voltage: '_EDAAny',max_iter: '_EDAAny',tol: '_EDAAny') -> '_EDAAny':
    return nonlinear(elements,probe,thermal_voltage,max_iter,tol,[1.],[0.])
def source_step(elements: '_EDAAny',probe: '_EDAAny',thermal_voltage: '_EDAAny',max_iter: '_EDAAny',tol: '_EDAAny',steps: '_EDAAny') -> '_EDAAny':
    require(2<=steps<=100,'continuation steps')
    return nonlinear(elements,probe,thermal_voltage,max_iter,tol,np.linspace(0,1,steps),[0.]*steps)
def gmin_step(elements: '_EDAAny',probe: '_EDAAny',thermal_voltage: '_EDAAny',max_iter: '_EDAAny',tol: '_EDAAny',initial_gmin: '_EDAAny',steps: '_EDAAny') -> '_EDAAny':
    positive(initial_gmin=initial_gmin);require(2<=steps<=100,'continuation steps')
    return nonlinear(elements,probe,thermal_voltage,max_iter,tol,[1.]*(steps+1),[*np.geomspace(initial_gmin,initial_gmin*1e-8,steps),0.])
