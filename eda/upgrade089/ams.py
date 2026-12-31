"""Restricted behavioral parser and conservative event/charge transient blocks."""
from typing import Any as _EDAAny
import ast,math,re
import numpy as np
from scipy.integrate import solve_ivp
from ..spec import require

_ALLOWED={ast.Add:lambda a,b:a+b,ast.Sub:lambda a,b:a-b,ast.Mult:lambda a,b:a*b,ast.Div:lambda a,b:a/b,ast.Pow:lambda a,b:a**b}
def expression(text: '_EDAAny',variables: '_EDAAny') -> '_EDAAny':
    require(len(text)<=1000,"Expression budget")
    def visit(n: '_EDAAny') -> '_EDAAny':
        if isinstance(n,ast.Constant) and type(n.value) in (int,float):return float(n.value)
        if isinstance(n,ast.Name) and n.id in variables:return float(variables[n.id])
        if isinstance(n,ast.BinOp) and type(n.op) in _ALLOWED:
            a,b=visit(n.left),visit(n.right);require(not isinstance(n.op,ast.Pow) or abs(b)<=16,"Power budget");return _ALLOWED[type(n.op)](a,b)
        if isinstance(n,ast.UnaryOp) and isinstance(n.op,(ast.USub,ast.UAdd)):return (-1 if isinstance(n.op,ast.USub) else 1)*visit(n.operand)
        raise ValueError("Unsupported behavioral expression")
    value=visit(ast.parse(text,mode='eval').body);require(math.isfinite(value),"Nonfinite behavior");return value
def branch_contributions(text: '_EDAAny',voltages: '_EDAAny',parameters: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    """Restricted I(p,n) <+ arithmetic with V(p,n), one or more statements."""
    require(len(text)<=10000 and set(voltages).isdisjoint(parameters),"Behavior budget")
    net=dict.fromkeys(voltages,0.);branches=[]
    lines=[s.strip() for s in text.split(';') if s.strip()]
    for line in lines:
        m=re.fullmatch(r'I\((\w+)\s*,\s*(\w+)\)\s*<\+\s*(.+)',line);require(m is not None,"Only current contribution statements supported")
        a,b,expr=m.groups();require(a!=b and a in voltages and b in voltages,"Branch endpoints");variables=dict(parameters)
        def voltage(x: '_EDAAny') -> '_EDAAny':
            p,n=x.groups();require(p in voltages and n in voltages,"Voltage endpoints");key='__v'+str(len(variables));require(key not in variables,"Reserved key");variables[key]=voltages[p]-voltages[n];return key
        expr=re.sub(r'V\((\w+)\s*,\s*(\w+)\)',voltage,expr);i=expression(expr,variables);net[a]+=i;net[b]-=i;branches.append([a,b,i])
    return dict(currents=net,branches=branches,kcl_sum=sum(net.values()))
def event_rc(times: '_EDAAny',levels: '_EDAAny',R: '_EDAAny',C: '_EDAAny',initial: '_EDAAny',threshold: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    """Exact piecewise-constant RC integration with localized crossing event."""
    t=np.asarray(times,float);u=np.asarray(levels,float);require(t.ndim==1 and len(t)==len(u)+1 and np.all(np.diff(t)>0) and R>0 and C>0,"Event transient")
    y=[float(initial)];events=[];tau=R*C;charges=[]
    for a,b,v in zip(t,t[1:],u):
        old=y[-1];new=v+(old-v)*math.exp(-(b-a)/tau)
        if (old-threshold)*(new-threshold)<0:
            cross=a-tau*math.log((threshold-v)/(old-v));events.append(dict(time=cross,direction='rise' if new>old else 'fall'))
        y.append(new);charges.append(C*(new-old))
    return dict(voltage=y,crossings=events,charge_increments=charges,charge_error=float(abs(sum(charges)-C*(y[-1]-y[0]))))
def charge_switch(capacitances: '_EDAAny',voltages: '_EDAAny',groups: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    c=np.asarray(capacitances,float);v=np.asarray(voltages,float);require(c.shape==v.shape and c.ndim==1 and np.all(c>0),"Capacitors")
    seen=set();out=v.copy()
    for group in groups:
        require(len(group)>0 and len(set(group))==len(group) and not seen.intersection(group) and min(group)>=0 and max(group)<len(c),"Charge sharing grouping");seen.update(group)
        out[group]=np.dot(c[group],v[group])/sum(c[group])
    return dict(voltage=out,charge_error=float(abs(c@out-c@v)),energy_loss=float(.5*(c@(v*v-out*out))))
def sampled_clock(edges: '_EDAAny',jitter: '_EDAAny',setup: '_EDAAny',hold: '_EDAAny',data_edges: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    e=np.asarray(edges,float)+np.asarray(jitter,float);d=np.asarray(data_edges,float);require(e.ndim==1 and np.all(np.diff(e)>0) and setup>=0 and hold>=0,"Clock edge timing")
    return dict(edges=e,metastability_windows=[i for i,x in enumerate(e) if np.any((d>=x-setup)&(d<=x+hold))])
def rollback_coupling(A: '_EDAAny',initial: '_EDAAny',duration: '_EDAAny',step: '_EDAAny',tolerance: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    """Two or more linear coupled states; step doubling with rejection/rollback."""
    A=np.asarray(A,float);x=np.asarray(initial,float);require(A.shape==(len(x),len(x)) and len(x)<=20 and duration>0 and step>0 and tolerance>0,"Coupled state")
    t=0.;reject=0;accepted=0;h=step
    def solve(y: '_EDAAny',h: '_EDAAny') -> '_EDAAny':return np.linalg.solve(np.eye(len(y))-h*A,y)
    while t<duration-1e-15:
        require(accepted+reject<100000,"Step budget");h=min(h,duration-t)
        full=solve(x,h);half=solve(solve(x,h/2),h/2);err=np.linalg.norm(full-half)/max(1,np.linalg.norm(half))
        if err>tolerance:
            reject+=1;h*=.5;continue
        x=half;t+=h;accepted+=1
        if err<tolerance/8:h*=2
    return dict(state=x,accepted=accepted,rejected=reject,time=t)
