"""From a verified abstract gate netlist to legally connected multilayer grid traces.
Uses EDA package router, independent connectivity extraction and ERC/LVS.
No foundry deck or cell library: all dimensions are explicitly research parameters.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import math
from collections import defaultdict
from ..upgrade066.netlist import order
from ..package_layout030 import route
from ..physical_signoff030 import lvs,erc
from ..errors import ValidationError,UnsupportedError

RESEARCH_RULES={'pitch_m':20e-6,'trace_width_m':4e-6,'trace_thickness_m':2e-6,'rho_ohm_m':1.72e-8,'dielectric_height_m':5e-6,'relative_permittivity':3.8,'via_radius_m':2e-6,'layer_height_m':8e-6,'layers':4,'spacing_sites':1,'via_cost':3}
def require(ok: '_EDAAny',msg: '_EDAAny') -> None:
    if not ok:raise ValidationError(msg)
def normalize_rules(rules: '_EDAAny') -> '_EDAAny':
    r=RESEARCH_RULES.copy()
    if rules is not None:
        require(type(rules) is dict and set(rules)<=set(r),'Unknown grid routing rule');r.update(rules)
    require(type(r['layers']) is int and 2<=r['layers']<=8,'2..8 layers required')
    require(type(r['spacing_sites']) is int and 0<=r['spacing_sites']<=2,'Spacing 0..2 sites')
    require(type(r['via_cost']) is int and 1<=r['via_cost']<=100,'Via cost')
    for k in set(r)-{'layers','spacing_sites','via_cost'}:require(type(r[k]) in (int,float) and math.isfinite(r[k]) and r[k]>0,k)
    require(r['trace_width_m']<r['pitch_m'] and 2*r['via_radius_m']<r['pitch_m'],'Trace/via exceeds site')
    return r

def create_spec(net: '_EDAAny',rules: '_EDAAny'=None) -> 'dict[str, _EDAAny]':
    seq=order(net);r=normalize_rules(rules);nodes=net['inputs']+[g['id'] for g in seq]
    if len(nodes)>128:raise UnsupportedError('Compiler grid routing currently supports at most 128 nodes')
    if max((len(g['args']) for g in seq),default=0)>2:raise UnsupportedError('Only 1/2-input gate footprints implemented')
    # Gate rectangles are laid out on a square grid. Terminal spacing scales with rule.
    sep=r['spacing_sites']+1;step=6*sep;cols=math.ceil(math.sqrt(len(nodes)))
    rows=math.ceil(len(nodes)/cols);width=(cols+1)*step;height=max(rows*step+2*sep,len(net['outputs'])*sep+2*sep)
    if width>150 or height>150:raise UnsupportedError('Placed compiler network exceeds the existing package routing grid')
    blocked=set();cells={};ports={};pin_points={};topology=defaultdict(list)
    def terminal(name: '_EDAAny',point: '_EDAAny',direction: '_EDAAny') -> None:
        require(name not in ports and tuple(point) not in pin_points.values(),'Duplicate footprint terminal')
        ports[name]={'direction':direction,'domain':'abstract_logic'};pin_points[name]=tuple(point)
    by_id={g['id']:g for g in seq}
    for i,n in enumerate(nodes):
        x=2*sep+(i%cols)*step;y=2*sep+(i//cols)*step
        cells[n]={'origin':[x,y],'size_sites':[sep,sep],'gate':by_id[n]['op'] if n in by_id else 'INPUT'}
        for a in range(x,x+sep):
            for b in range(y,y+sep):blocked.add((a,b,0))
        driver=f'{n}.out';terminal(driver,[x+2*sep,y,0],'output');topology[n].append(driver)
        if n in by_id:
            for j,source in enumerate(by_id[n]['args']):
                sink=f'{n}.in{j}'
                terminal(sink,[x-sep,y+j*sep,0],'input');topology[source].append(sink)
    for i,n in enumerate(net['outputs']):
        pad=f'port.{n}';terminal(pad,[width-1,i*sep+sep,0],'input');topology[n].append(pad)
    connected={k:v for k,v in topology.items() if len(v)>1}
    if not connected:raise UnsupportedError('No routed signal nets')
    if any(len(v)>32 for v in connected.values()):raise UnsupportedError('More than 32 terminals on a signal net')
    # Validate all footprints and terminals before passing to the existing router.
    pset=set(pin_points.values());require(not pset&blocked,'Footprint terminals intersect cell obstruction')
    require(all(0<=a<width and 0<=b<height and c==0 for a,b,c in pset),'Terminal outside floorplan')
    spec={'shape':[width,height,r['layers']],'blocked':[list(x) for x in sorted(blocked)],'nets':[{'name':k,'pins':[list(pin_points[t]) for t in v]} for k,v in connected.items()],**{k:v for k,v in r.items() if k!='layers'}}
    schematic=[{'name':k,'terminals':v} for k,v in connected.items()]
    return {'routing_spec':spec,'cell_footprints':cells,'terminal_points':{k:list(v) for k,v in pin_points.items()},'ports':ports,'schematic':schematic,'unused_drivers':[v[0] for v in topology.values() if len(v)==1],'rules':r}

def independently_extract(project: '_EDAAny',routed: '_EDAAny') -> 'dict[str, _EDAAny]':
    # Build connectivity strictly from route edges, not the reported net labels.
    spec=project['routing_spec'];limits=spec['shape'];blocked=set(map(tuple,spec['blocked']));spacing=spec['spacing_sites'];owner={};adj=defaultdict(set)
    terminal_point_to_name={tuple(v):k for k,v in project['terminal_points'].items() if k not in project['unused_drivers']}
    for record in routed['nets']:
        name=record['name']
        for a,b in record['edges']:
            a,b=tuple(a),tuple(b)
            require(sum(abs(x-y) for x,y in zip(a,b))==1,'Non-unit conductor edge')
            for p in (a,b):
                require(all(0<=p[i]<limits[i] for i in range(3)) and p not in blocked,'Conductor outside legal grid')
                require(p not in owner or owner[p]==name,'Conductors overlap')
                owner[p]=name
            adj[a].add(b);adj[b].add(a)
    for (x,y,z),name in owner.items():
        for dx in range(-spacing,spacing+1):
            for dy in range(-spacing,spacing+1):
                if abs(dx)+abs(dy)<=spacing:
                    other=owner.get((x+dx,y+dy,z))
                    require(other is None or other==name,'Inter-net grid spacing violation')
    seen=set();extracted=[]
    for p in sorted(adj):
        if p in seen:continue
        seen.add(p);q=[p];pins=[]
        while q:
            x=q.pop()
            if x in terminal_point_to_name:pins.append(terminal_point_to_name[x])
            for y in adj[x]-seen:seen.add(y);q.append(y)
        require(len(pins)>=2,'Orphan conductor or terminal')
        extracted.append({'name':f'extracted_{len(extracted)}','terminals':sorted(pins)})
    expected=project['schematic'];check=lvs({'schematic':expected,'extracted':extracted})
    require(check['equivalent'],'Extracted connectivity does not match gate schematic')
    port_map={k:v for k,v in project['ports'].items() if k not in project['unused_drivers']}
    electrical=erc({'ports':port_map,'nets':[r['terminals'] for r in extracted]})
    require(electrical['passes'],'Abstract ERC failed')
    return {'extracted':extracted,'lvs':check,'erc':electrical,'grid_drc':{'status':'PASS','occupied_sites':len(owner),'checked_spacing_sites':spacing,'scope':'explicit grid geometry, occupancy, adjacency and spacing only; no foundry deck'}}

@_eda_instrument("upgrade067.routed_compiler.execute")
def execute(net: '_EDAAny',rules: '_EDAAny'=None) -> 'dict[str, _EDAAny]':
    project=create_spec(net,rules);routed=route(project['routing_spec'])
    check=independently_extract(project,routed)
    return {'status':'PASS','project':project,'routing':routed,'verification':check,'metrics':{'cells':len(project['cell_footprints']),'nets':len(routed['nets']),'vias':sum(x['vias'] for x in routed['nets']),'planar_segments':sum(x['planar_segments'] for x in routed['nets']),'routing_utilization':routed['occupied_sites']/routed['capacity_sites']},'scope':'bounded abstract standard-gate footprint placement, multilayer research grid routes, independent conductor extraction, integer-site DRC and terminal ERC/LVS; no foundry signoff'}
