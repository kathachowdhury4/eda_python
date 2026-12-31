"""Bounded physical layout and electrical verification workflows.
User-authored abstract design constraints, not any foundry deck or release qualification.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
from eda.architecture import run_cli as _eda_run_cli
import math,json,hashlib,argparse
from pathlib import Path
from collections import defaultdict
import numpy as np
from .spec import require,ValidationError,clean
from .layout_advanced import legalize,htree
from .physical import quadratic
from .package_layout030 import route

def finite(x: '_EDAAny') -> '_EDAAny':return type(x) in (int,float) and math.isfinite(x)
def positive(x: '_EDAAny') -> '_EDAAny':return finite(x) and x>0
def place(spec: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(isinstance(spec,dict) and set(spec)=={'anchors','widths','edges','rows','sites'},'Physical placement schema')
    a=spec['anchors'];w=spec['widths'];e=spec['edges'];r=spec['rows'];s=spec['sites']
    require(isinstance(a,dict) and 1<=len(a)<=200 and all(type(k)is str and isinstance(v,list) and len(v)==2 and all(finite(x) for x in v) for k,v in a.items()) and isinstance(w,dict) and 1<=len(w)<=200 and not set(a)&set(w) and all(type(k)is str and type(v)is int and v>0 for k,v in w.items()),'Cell and anchor schema')
    require(type(r)is int and 1<=r<=50 and type(s)is int and 1<=s<=1000 and all(v<=s for v in w.values()) and isinstance(e,list) and 1<=len(e)<=10000 and all(isinstance(x,list) and len(x)==3 and type(x[0])is str and type(x[1])is str and positive(x[2]) for x in e),'Grid and edges')
    f=quadratic(a,list(w),e)['locations'];l=legalize(w,{k:f[k] for k in w},r,s)['positions'];occ=set()
    for k,(x,y) in l.items():
        cells={(i,y) for i in range(x,x+w[k])};require(not cells&occ and all(0<=i<s and 0<=j<r for i,j in cells),'Legalization invariant');occ|=cells
    return dict(targets={k:f[k] for k in w},positions=l,occupied_sites=len(occ),total_displacement_sites=sum(abs(l[k][0]-f[k][0])+abs(l[k][1]-f[k][1]) for k in w))

def clock_project(spec: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(isinstance(spec,dict) and set(spec)=={'span_m','levels','delay_s_per_m','buffer_delay_s','period_s'},'Clock schema')
    span,lvl,d,b,T=(spec[k] for k in ('span_m','levels','delay_s_per_m','buffer_delay_s','period_s'))
    require(positive(span) and type(lvl)is int and 1<=lvl<=5 and positive(d) and finite(b) and b>=0 and positive(T),'Clock controls')
    r=htree(span,lvl);edges=r['edges'];adj=defaultdict(list)
    for a,z in edges:adj[tuple(a)].append(tuple(z))
    arrivals=[]
    def traverse(p: '_EDAAny',length: '_EDAAny',depth: '_EDAAny') -> None:
        if p not in adj:arrivals.append(length*d+depth//2*b);return
        for q in adj[p]:traverse(q,length+sum(abs(x-y) for x,y in zip(p,q)),depth+1)
    traverse((0.,0.),0.,0);require(len(arrivals)==4**lvl,'Clock sink count')
    return dict(sinks=len(arrivals),arrival_s=arrivals,skew_s=max(arrivals)-min(arrivals),max_latency_s=max(arrivals),period_s=T,latency_within_period=max(arrivals)<=T,edges=edges,scope='ideal symmetric rectilinear H-tree, uniform wire delay and one buffer per branching level')

def lvs(spec: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(isinstance(spec,dict) and set(spec)=={'schematic','extracted'},'Connectivity comparison')
    def canon(obj: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        require(isinstance(obj,list) and 1<=len(obj)<=1000,'Net count')
        sets=[];seen=set()
        for row in obj:
            require(isinstance(row,dict) and set(row)=={'name','terminals'} and type(row['name'])is str and isinstance(row['terminals'],list) and len(row['terminals'])>=1 and all(type(x)is str and x for x in row['terminals']),'Net schema')
            f=frozenset(row['terminals']);require(len(f)==len(row['terminals']) and not f&seen,'Terminal belongs to exactly one net');sets.append(f);seen|=f
        return set(sets),seen
    a,sa=canon(spec['schematic']);b,sb=canon(spec['extracted']);opens=[];shorts=[]
    for x in a:
        matches=[y for y in b if x&y]
        if len(matches)>1:opens.append(sorted(x))
    for y in b:
        matches=[x for x in a if x&y]
        if len(matches)>1:shorts.append(sorted(y))
    return dict(equivalent=a==b,missing_terminals=sorted(sa-sb),extra_terminals=sorted(sb-sa),split_nets=sorted(opens),merged_nets=sorted(shorts),scope='terminal connectivity equivalence ignoring net labels; no device recognition')

def erc(spec: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(isinstance(spec,dict) and set(spec)=={'ports','nets'},'ERC schema')
    ports=spec['ports'];nets=spec['nets'];require(isinstance(ports,dict) and 1<=len(ports)<=5000 and isinstance(nets,list) and 1<=len(nets)<=1000,'ERC bounds')
    for k,v in ports.items():require(type(k)is str and isinstance(v,dict) and set(v)=={'direction','domain'} and v['direction'] in ('input','output','passive','level_shift_output') and type(v['domain'])is str and v['domain'],'Port contract')
    owned=set();errors=[]
    for n in nets:
        require(isinstance(n,list) and n and len(set(n))==len(n) and set(n)<=set(ports) and not set(n)&owned,'Unique terminal connectivity');owned|=set(n)
        drivers=[x for x in n if ports[x]['direction'] in ('output','level_shift_output')];loads=[x for x in n if ports[x]['direction']=='input']
        if loads and not drivers:errors.append(dict(kind='undriven',terminals=sorted(n)))
        if len(drivers)>1:errors.append(dict(kind='multiple_drivers',terminals=sorted(drivers)))
        if len({ports[x]['domain'] for x in n})>1:errors.append(dict(kind='domain_mismatch',terminals=sorted(n)))
    for port in sorted(set(ports)-owned):errors.append(dict(kind='unconnected',terminals=[port]))
    return dict(passes=not errors,violations=errors,scope='abstract single-driver and explicit domain checking; level shifter output must bear destination domain')

def pdn(spec: '_EDAAny') -> '_EDAAny':
    require(isinstance(spec,dict) and set(spec)=={'nodes','edges','voltage_v','loads_a','minimum_v'},'PDN schema')
    ns=spec['nodes'];edges=spec['edges'];V=spec['voltage_v'];I=spec['loads_a'];vmin=spec['minimum_v']
    require(isinstance(ns,list) and 2<=len(ns)<=1000 and all(type(n)is str and n for n in ns) and len(set(ns))==len(ns) and isinstance(V,dict) and V and set(V)<=set(ns) and all(finite(v) and v>=0 for v in V.values()) and isinstance(I,dict) and set(I)<=set(ns) and all(finite(i) and i>=0 for i in I.values()) and finite(vmin) and vmin>=0,'PDN nodes and loads')
    require(isinstance(edges,list) and 1<=len(edges)<=10000,'PDN edge count');idx={x:i for i,x in enumerate(ns)};G=np.zeros((len(ns),len(ns)));adj=defaultdict(set);seen=set()
    for e in edges:
        require(isinstance(e,dict) and set(e)=={'a','b','resistance_ohm','area_m2','j_limit_a_m2'} and e['a'] in idx and e['b'] in idx and e['a']!=e['b'] and all(positive(e[k]) for k in ('resistance_ohm','area_m2','j_limit_a_m2')),'Edge schema')
        a,b=e['a'],e['b'];key=tuple(sorted((a,b)));require(key not in seen,'Duplicate PDN edge');seen.add(key);adj[a].add(b);adj[b].add(a);i,j=idx[a],idx[b];g=1/e['resistance_ohm'];G[i,i]+=g;G[j,j]+=g;G[i,j]-=g;G[j,i]-=g
    reach=set(V);q=list(V)
    while q:
        x=q.pop()
        for y in adj[x]-reach:reach.add(y);q.append(y)
    require(reach==set(ns),'Floating PDN island')
    yy=np.zeros(len(ns));fixed=np.array([idx[n] for n in V],int);free=np.array([idx[n] for n in ns if n not in V],int)
    for n,v in V.items():yy[idx[n]]=v
    f=-np.array([I.get(n,0.) for n in ns])
    if len(free):yy[free]=np.linalg.solve(G[np.ix_(free,free)],f[free]-G[np.ix_(free,fixed)]@yy[fixed])
    residual=G@yy-f;require(np.isfinite(yy).all() and np.all(yy>=0) and (not len(free) or max(abs(residual[free]))<=1e-9*max(1.,max(abs(f)))),'PDN residual or negative rail voltage')
    rr=[]
    for e in edges:
        current=(yy[idx[e['a']]]-yy[idx[e['b']]])/e['resistance_ohm'];j=abs(current)/e['area_m2'];rr.append(dict(a=e['a'],b=e['b'],current_a=current,current_density_a_m2=j,em_limit_pass=j<=e['j_limit_a_m2'],loss_w=current**2*e['resistance_ohm']))
    source_power=sum(yy[i]*residual[i] for i in fixed);load_power=-yy@f;loss=sum(x['loss_w'] for x in rr);require(abs(source_power-load_power-loss)<=1e-8*max(1.,abs(source_power)),'PDN power balance')
    return clean(dict(node_voltages_v=dict(zip(ns,yy)),branches=rr,source_power_w=source_power,load_power_w=load_power,resistive_loss_w=loss,kcl_free_residual_a=max(abs(residual[free])) if len(free) else 0.,voltage_pass=bool(np.all(yy>=vmin)),current_density_pass=all(r['em_limit_pass'] for r in rr),scope='DC resistive network and user-defined current density limits; no calibrated EM lifetime'))
@_eda_instrument("physical_signoff030.execute")
def execute(spec: '_EDAAny',dest: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(isinstance(spec,dict) and set(spec)=={'placement','clock','routing','lvs','erc','pdn'},'Physical project schema')
    r=route(spec['routing']);r_lvs=lvs(spec['lvs']);result=dict(placement=place(spec['placement']),clock=clock_project(spec['clock']),routing=r,lvs=r_lvs,erc=erc(spec['erc']),pdn=pdn(spec['pdn']))
    dest=Path(dest);require(not dest.exists(),'New output directory');dest.mkdir(parents=True)
    for n,v in [('project.json',spec),('results.json',result)]: (dest/n).write_text(json.dumps(v,indent=2,allow_nan=False))
    (dest/'manifest.json').write_text(json.dumps({f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in dest.iterdir()},indent=2));return result
@_eda_instrument("physical_signoff030.main")
def main() -> None:
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('project');p.add_argument('output');a=p.parse_args();execute(json.loads(Path(a.project).read_text()),a.output)
if __name__=="__main__":
    raise SystemExit(_eda_run_cli(main))
