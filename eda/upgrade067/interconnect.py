"""Distributed RC extraction and transient solver for compiler-linked grid conductors.
Lumped quasi-static model; no mutual inductance/capacitance or process signoff.
"""
from typing import Any as _EDAAny
import math
from collections import defaultdict,deque
import numpy as np
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu,spsolve
from ..errors import ValidationError,UnsupportedError

EPS0=8.8541878128e-12

def require(ok: '_EDAAny',msg: '_EDAAny') -> None:
    if not ok:raise ValidationError(msg)
def positive(v: '_EDAAny') -> '_EDAAny':return type(v) in (int,float) and math.isfinite(v) and v>0

def extract(record: '_EDAAny',rules: '_EDAAny',driver: '_EDAAny',loads: '_EDAAny',default_load_f: 'float'=1e-15) -> 'dict[str, _EDAAny]':
    require(positive(default_load_f),'Positive load capacitance required')
    edges=[];coords=set();seen=set()
    for pair in record['edges']:
        require(len(pair)==2,'Invalid route edge')
        a,b=map(tuple,pair);key=tuple(sorted((a,b)))
        require(a!=b and sum(abs(x-y) for x,y in zip(a,b))==1 and key not in seen,'Invalid or repeated conductor edge')
        seen.add(key);coords|={a,b}
        if a[2]==b[2]:
            length=rules['pitch_m'];area=rules['trace_width_m']*rules['trace_thickness_m'];cap=EPS0*rules['relative_permittivity']*rules['trace_width_m']*length/rules['dielectric_height_m']
        else:
            length=rules['layer_height_m'];area=math.pi*rules['via_radius_m']**2;cap=0.
        res=rules['rho_ohm_m']*length/area
        require(positive(res) and type(cap) is float and math.isfinite(cap) and cap>=0,'Invalid extracted R/C')
        edges.append((a,b,res,cap))
    driver=tuple(driver);loads=[tuple(p) for p in loads]
    require(2<=len(coords)<=4096 and driver in coords and loads and set(loads)<=coords and driver not in loads and len(set(loads))==len(loads),'Invalid driver/load locations')
    nodes=sorted(coords);index={x:i for i,x in enumerate(nodes)};capac=np.zeros(len(nodes));resistors=[]
    for a,b,r,c in edges:
        ia,ib=index[a],index[b];resistors.append((ia,ib,r));capac[ia]+=c/2;capac[ib]+=c/2
    for p in loads:capac[index[p]]+=default_load_f
    # Via-only intermediate nodes can have zero physical C. Use exact
    # zero capacitance in the descriptor system; G remains positive definite.
    return {'nodes':[list(x) for x in nodes],'resistors':resistors,'capacitance_f':capac.tolist(),'source':index[driver],'loads':[index[x] for x in loads],'total_trace_capacitance_f':sum(e[3] for e in edges),'total_conductor_resistance_ohm':sum(e[2] for e in edges),'load_capacitance_f':default_load_f}

def matrices(network: '_EDAAny',driver_resistance_ohm: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    require(positive(driver_resistance_ohm),'Positive driver resistance required')
    c=np.asarray(network['capacitance_f'],dtype=float);n=len(c);src=network['source']
    require(2<=n<=4096 and len(network['nodes'])==n and np.all(np.isfinite(c)) and np.all(c>=0) and 0<=src<n,'Invalid RC network')
    rows=[];cols=[];data=[];adj=defaultdict(set)
    for a,b,r in network['resistors']:
        require(type(a) is int and type(b) is int and 0<=a<n and 0<=b<n and a!=b and positive(r),'Invalid resistor')
        g=1/r
        rows.extend((a,b,a,b));cols.extend((a,b,b,a));data.extend((g,g,-g,-g));adj[a].add(b);adj[b].add(a)
    reached={src};dq=deque([src])
    while dq:
        a=dq.popleft()
        for b in adj[a]-reached:reached.add(b);dq.append(b)
    require(len(reached)==n,'Floating RC network')
    gd=1/driver_resistance_ohm;rows.append(src);cols.append(src);data.append(gd)
    G=coo_matrix((data,(rows,cols)),shape=(n,n)).tocsc();B=np.zeros(n);B[src]=gd
    return G,c,B

def solve(network: '_EDAAny',*,driver_resistance_ohm: 'float'=50.,voltage_v: 'float'=1.,duration_s: 'float'=1e-9,steps: 'int'=200) -> 'dict[str, _EDAAny]':
    require(positive(voltage_v) and positive(duration_s) and type(steps) is int and 2<=steps<=10000,'Invalid transient controls')
    G,C,B=matrices(network,driver_resistance_ohm);n=len(C);dt=duration_s/steps
    require(n*steps<=3_000_000,'RC transient output budget')
    M=(G+diags(C/dt,format='csc')).tocsc();lu=splu(M)
    v=np.zeros(n);source=B*voltage_v;trace=[v[network['loads']].tolist()]
    driver_current=[voltage_v/driver_resistance_ohm];max_residual=0.;max_energy=0.
    edges=np.asarray(network['resistors'],dtype=float);ia=edges[:,0].astype(int);ib=edges[:,1].astype(int);res=edges[:,2]
    edge_energy=np.zeros(len(edges));input_energy=driver_energy=numerical_energy=0.
    for _ in range(steps):
        old=v;v=lu.solve(source+C/dt*old)
        if not np.all(np.isfinite(v)):raise ValidationError('Nonfinite RC response')
        residual=G@v+C/dt*(v-old)-source
        max_residual=max(max_residual,float(np.linalg.norm(residual,ord=np.inf)))
        max_energy=max(max_energy,float(np.dot(C,v*v)/2))
        trace.append(v[network['loads']].tolist());driver_current.append((voltage_v-v[network['source']])/driver_resistance_ohm)
        edge_energy+=dt*(v[ia]-v[ib])**2/res;input_energy+=dt*voltage_v*driver_current[-1];driver_energy+=dt*driver_current[-1]**2*driver_resistance_ohm
        numerical_energy+=.5*float(np.dot(C,(v-old)**2))
    dc=spsolve(G,source);require(np.all(np.isfinite(dc)),'Nonfinite DC solution')
    if np.max(np.abs(dc-voltage_v))>1e-7*voltage_v:raise ValidationError('DC connectivity invariant failed')
    if max_residual>max(1e-12,1e-8*np.linalg.norm(source,ord=np.inf)):raise ValidationError('RC KCL residual failed')
    cap_energy=.5*float(np.dot(C,v*v));balance=input_energy-driver_energy-float(edge_energy.sum())-cap_energy-numerical_energy
    require(abs(balance)<=max(1e-22,1e-7*abs(input_energy)),'Discrete transient energy balance failed')
    crossings=[]
    for i,load in enumerate(network['loads']):
        rising=[row[i] for row in trace];cross=None
        for k,(a,b) in enumerate(zip(rising,rising[1:])):
            if a<voltage_v/2<=b and b!=a:cross=(k+(voltage_v/2-a)/(b-a))*dt;break
        crossings.append({'node':load,'voltage_final_v':rising[-1],'t50_s':cross,'dc_v':float(dc[load])})
    return {'status':'PASS','time_s':[i*dt for i in range(steps+1)],'load_voltage_v':trace,'driver_current_a':driver_current,'final_node_voltage_v':v.tolist(),'load_delays':crossings,'max_kcl_residual_a':max_residual,'max_capacitor_energy_j':max_energy,'edge_joule_energy_j':edge_energy.tolist(),'input_energy_j':input_energy,'driver_joule_energy_j':driver_energy,'final_capacitor_energy_j':cap_energy,'backward_euler_numerical_dissipation_j':numerical_energy,'energy_balance_error_j':balance,'dt_s':dt,'scope':'extracted linear distributed RC, backward Euler with sparse factorization, step from zero, ideal grounded capacitance; no mutual coupling or high-frequency full-wave model'}

def elmore(network: '_EDAAny',driver_resistance_ohm: 'float'=50.) -> 'dict[str, _EDAAny]':
    """First moment at every node; solve G*t=C*1. Valid for connected passive RC."""
    G,C,_=matrices(network,driver_resistance_ohm);mom=spsolve(G,C)
    require(np.all(np.isfinite(mom)) and np.min(mom)>=-1e-15,'Invalid RC first moment')
    return {'node_delay_s':mom.tolist(),'loads':[{'node':i,'elmore_s':float(mom[i])} for i in network['loads']],'scope':'linear RC first moment, not threshold delay'}

def analyze_grid(routed: '_EDAAny',*,driver_resistance_ohm: 'float'=50.,load_capacitance_f: 'float'=1e-15,voltage_v: 'float'=1.,duration_s: 'float'=1e-9,steps: 'int'=200,net_names: 'list[_EDAAny]'=None) -> 'dict[str, _EDAAny]':
    require(routed.get('status')=='PASS' and routed['verification']['lvs']['equivalent'],'Verified routing required')
    project=routed['project'];records={x['name']:x for x in routed['routing']['nets']};schematic={x['name']:x['terminals'] for x in project['schematic']}
    if net_names is None:net_names=sorted(records)
    require(type(net_names) is list and 1<=len(net_names)<=128 and len(set(net_names))==len(net_names) and set(net_names)<=set(records),'Unknown RC net selection')
    results={}
    for name in net_names:
        pins=schematic[name];driver=project['terminal_points'][pins[0]];loads=[project['terminal_points'][p] for p in pins[1:]]
        rc=extract(records[name],project['rules'],driver,loads,load_capacitance_f)
        transient=solve(rc,driver_resistance_ohm=driver_resistance_ohm,voltage_v=voltage_v,duration_s=duration_s,steps=steps)
        results[name]={'extraction':rc,'transient':transient,'elmore':elmore(rc,driver_resistance_ohm)}
    return {'status':'PASS','nets':results,'scope':'distributed per-net RC with explicit synthetic or user-supplied geometry and material rules; no foundry qualification'}
