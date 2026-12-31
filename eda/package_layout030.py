"""Discrete multi-die interposer and multilayer package routing.
Original bounded engineering workflow: rectangular keepouts, grid traces/vias,
abstract conductor connectivity. Not fabrication rule decks or arbitrary layout.
"""
from typing import Any as _EDAAny, Iterator as _EDAIterator
from eda.observability import instrument as _eda_instrument
from eda.architecture import run_cli as _eda_run_cli
import math,heapq,json,hashlib,argparse
from pathlib import Path
from collections import defaultdict
from .spec import require,ValidationError

def intv(v: '_EDAAny',n: '_EDAAny') -> '_EDAAny':return isinstance(v,list) and len(v)==n and all(type(x)is int for x in v)
def pos(x: '_EDAAny') -> '_EDAAny':return type(x) in (int,float) and math.isfinite(x) and x>0
def rects_overlap(a: '_EDAAny',b: '_EDAAny') -> '_EDAAny':return a[0]<b[2] and b[0]<a[2] and a[1]<b[3] and b[1]<a[3]
def placement(spec: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(isinstance(spec,dict) and set(spec)=={'outline','keepouts','dies','clearance_sites'},'Placement schema')
    shape=spec['outline'];clearance=spec['clearance_sites'];require(intv(shape,2) and all(1<=x<=200 for x in shape) and type(clearance)is int and 0<=clearance<=20,'Outline/clearance')
    ko=spec['keepouts'];dies=spec['dies'];require(isinstance(ko,list) and len(ko)<=200 and isinstance(dies,list) and 1<=len(dies)<=64,'Keepout/die budget')
    def inside(r: '_EDAAny') -> '_EDAAny':return intv(r,4) and 0<=r[0]<r[2]<=shape[0] and 0<=r[1]<r[3]<=shape[1]
    require(all(inside(r) for r in ko),'Invalid keepout')
    placed={};names=set()
    for d in dies:
        require(isinstance(d,dict) and set(d)=={'name','size','position'} and type(d['name'])is str and 0<len(d['name'])<=64 and d['name'] not in names and intv(d['size'],2) and all(x>0 for x in d['size']),'Die schema')
        names.add(d['name'])
    # Fixed devices first; movable devices largest area first with deterministic lower-left packing.
    for d in sorted(dies,key=lambda x:(x['position'] is None,-math.prod(x['size']),x['name'])):
        w,h=d['size'];require(w<=shape[0] and h<=shape[1],'Die exceeds outline');p=d['position']
        require(p is None or intv(p,2),'Position')
        candidates=([p] if p is not None else ([x,y] for y in range(shape[1]-h+1) for x in range(shape[0]-w+1)))
        for x,y in candidates:
            r=[x,y,x+w,y+h];expanded=[x-clearance,y-clearance,x+w+clearance,y+h+clearance]
            if inside(r) and not any(rects_overlap(expanded,b) for b in ko+list(placed.values())):
                placed[d['name']]=r;break
        else:raise ValidationError('No feasible placement for '+d['name'])
    area=sum((r[2]-r[0])*(r[3]-r[1]) for r in placed.values());return dict(rectangles=placed,die_area_sites2=area,utilization=area/math.prod(shape),outline=shape)

def route(spec: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(isinstance(spec,dict) and set(spec)=={'shape','blocked','nets','via_cost','spacing_sites','pitch_m','trace_width_m','trace_thickness_m','rho_ohm_m','dielectric_height_m','relative_permittivity','via_radius_m','layer_height_m'},'Routing schema')
    shape=spec['shape'];require(intv(shape,3) and 1<=shape[0]<=150 and 1<=shape[1]<=150 and 1<=shape[2]<=8,'Routing grid budget')
    via=spec['via_cost'];spacing=spec['spacing_sites'];require(type(via)is int and 1<=via<=100 and type(spacing)is int and 0<=spacing<=4,'Via cost/spacing')
    for k in ('pitch_m','trace_width_m','trace_thickness_m','rho_ohm_m','dielectric_height_m','relative_permittivity','via_radius_m','layer_height_m'):require(pos(spec[k]),k)
    require(spec['trace_width_m']<spec['pitch_m'] and 2*spec['via_radius_m']<spec['pitch_m'],'Trace/via must fit within grid site')
    def point(x: '_EDAAny') -> '_EDAAny':return intv(x,3) and all(0<=a<b for a,b in zip(x,shape))
    blocked=spec['blocked'];nets=spec['nets'];require(isinstance(blocked,list) and len(blocked)<=math.prod(shape) and all(point(x) for x in blocked) and isinstance(nets,list) and 1<=len(nets)<=128,'Route input budget')
    blocked=set(map(tuple,blocked));pins={};names=set()
    for n in nets:
        require(isinstance(n,dict) and set(n)=={'name','pins'} and type(n['name'])is str and 0<len(n['name'])<=64 and n['name'] not in names and isinstance(n['pins'],list) and 2<=len(n['pins'])<=32 and all(point(x) for x in n['pins']),'Net schema')
        names.add(n['name'])
        for p in n['pins']:
            p=tuple(p);require(p not in blocked and p not in pins,'Blocked or shared terminal');pins[p]=n['name']
    occupied={};reports=[]
    def neighbors(p: '_EDAAny') -> '_EDAIterator[_EDAAny]':
        for k in range(3):
            for step in (-1,1):
                q=list(p);q[k]+=step
                if 0<=q[k]<shape[k]:yield tuple(q),(via if k==2 else 1)
    def allowed(p: '_EDAAny',n: '_EDAAny') -> 'bool':
        if p in blocked:return False
        for dx in range(-spacing,spacing+1):
            for dy in range(-spacing,spacing+1):
                if abs(dx)+abs(dy)>spacing:continue
                q=(p[0]+dx,p[1]+dy,p[2]);other=occupied.get(q,pins.get(q))
                if other is not None and other!=n:return False
        return True
    def shortest(src: '_EDAAny',tree: '_EDAAny',n: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        require(allowed(src,n),'Pin spacing conflict');heap=[(0,src)];dist={src:0};pred={}
        while heap:
            cost,p=heapq.heappop(heap)
            if cost!=dist[p]:continue
            if p in tree:
                path=[p]
                while p!=src:p=pred[p];path.append(p)
                return path,cost
            for q,w in neighbors(p):
                if allowed(q,n) and cost+w<dist.get(q,math.inf):
                    dist[q]=cost+w;pred[q]=p;heapq.heappush(heap,(cost+w,q))
        raise ValidationError('No legal route for '+n)
    for n in nets:
        name=n['name'];src=tuple(n['pins'][0]);require(allowed(src,name),'Root pin spacing');tree={src};edges=set();paths=[];cost=0
        for p in n['pins'][1:]:
            path,w=shortest(tuple(p),tree,name);paths.append(path);cost+=w
            tree.update(path)
            for a,b in zip(path,path[1:]):edges.add(tuple(sorted((a,b))))
        occupied.update({p:name for p in tree});plane=sum(a[2]==b[2] for a,b in edges);vias=len(edges)-plane
        require(cost==plane+via*vias,'Route cost closure');length=plane*spec['pitch_m'];rv=spec['rho_ohm_m']*spec['layer_height_m']/(math.pi*spec['via_radius_m']**2)
        R=spec['rho_ohm_m']*length/(spec['trace_width_m']*spec['trace_thickness_m'])+vias*rv
        C=8.8541878128e-12*spec['relative_permittivity']*spec['trace_width_m']*length/spec['dielectric_height_m']
        reports.append(dict(name=name,pins=n['pins'],paths=paths,edges=[list(e) for e in sorted(edges)],occupied_sites=len(tree),planar_segments=plane,vias=vias,cost=cost,total_conductor_resistance_ohm=R,parallel_plate_capacitance_f=C))
    # Extract connected components from edges independent of supplied labels.
    graph=defaultdict(set)
    for r in reports:
        for a,b in r['edges']:graph[a].add(b);graph[b].add(a)
    seen=set();extracted=[]
    for root in sorted(graph):
        if root in seen:continue
        work=[root];seen.add(root);component=[]
        while work:
            x=work.pop();component.append(x)
            for y in graph[x]-seen:seen.add(y);work.append(y)
        terminals=sorted(p for p in component if p in pins);labels={pins[p] for p in terminals};require(len(labels)==1,'Extracted open/short or orphan conductor')
        label=next(iter(labels));expected={p for p,n in pins.items() if n==label};require(set(terminals)==expected,'Extracted net open');extracted.append(dict(name=label,pins=terminals))
    require(len(extracted)==len(nets),'Connectivity component count')
    return dict(nets=reports,extracted_connectivity=extracted,capacity_sites=math.prod(shape)-len(blocked),occupied_sites=len(occupied),scope='sequential grid routing, integer site spacing, series conductor sum and parallel-plate ground capacitance estimates; no mutual coupling or actual process DRC')

def array(spec: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(isinstance(spec,dict) and set(spec)=={'rows','cols','pitch_m','radius_m','height_m','offset_m','max_misalignment_m','rho_ohm_m','conductivity_w_mk'},'Bond/TSV schema')
    rows,cols=spec['rows'],spec['cols'];require(type(rows)is int and type(cols)is int and 1<=rows*cols<=10000 and rows>0 and cols>0,'Array dimensions')
    for k in ('pitch_m','radius_m','height_m','rho_ohm_m','conductivity_w_mk','max_misalignment_m'):require(pos(spec[k]),k)
    p,r,h=spec['pitch_m'],spec['radius_m'],spec['height_m'];offset=spec['offset_m'];require(isinstance(offset,list) and len(offset)==2 and all(type(x) in (int,float) and math.isfinite(x) for x in offset),'Alignment offset')
    d=math.hypot(*offset);require(p>2*r and d<=spec['max_misalignment_m'] and d<2*r and p-d>=2*r,'Pitch, overlap or alignment violation')
    # Equal circle overlap area at registration offset.
    area=2*r*r*math.acos(d/(2*r))-.5*d*math.sqrt(max(0,4*r*r-d*d));count=rows*cols;cross=math.pi*r*r
    return dict(count=count,nominal_cross_section_m2=count*cross,bond_overlap_area_m2=count*area,fill_fraction=cross/(p*p),parallel_resistance_ohm=spec['rho_ohm_m']*h/(count*cross),parallel_thermal_conductance_w_k=spec['conductivity_w_mk']*count*cross/h,minimum_clearance_m=p-2*r,misalignment_m=d,scope='ideal parallel cylindrical conductors and equal-circle contact geometry; no coupling/contact resistance')
@_eda_instrument("package_layout030.execute")
def execute(spec: '_EDAAny',dest: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(isinstance(spec,dict) and set(spec)=={'placement','routing','array'},'Package project schema')
    p=placement(spec['placement']);require(spec['routing']['shape'][:2]==p['outline'],'Common interposer grid outline')
    r=route(spec['routing']);a=array(spec['array']);out=dict(placement=p,routing=r,array=a)
    dest=Path(dest);require(not dest.exists(),'New output directory');dest.mkdir(parents=True)
    for n,v in [('project.json',spec),('results.json',out)]: (dest/n).write_text(json.dumps(v,indent=2,allow_nan=False))
    # Simple portable SVG layout artifact is generated by the model's own coordinate geometry.
    w,h=p['outline'];lines=[f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}">','<rect width="100%" height="100%" fill="white"/>']
    for x,y,x2,y2 in p['rectangles'].values():lines.append(f'<rect x="{x}" y="{y}" width="{x2-x}" height="{y2-y}" fill="#c4d9e6" stroke="#284b63" stroke-width=".08"/>')
    colors=['#c96424','#226b87','#6a478c','#278253']
    for k,n in enumerate(r['nets']):
        for x,y in n['edges']:
            if x[2]==y[2]:lines.append(f'<line x1="{x[0]+.5}" y1="{x[1]+.5}" x2="{y[0]+.5}" y2="{y[1]+.5}" stroke="{colors[k%4]}" stroke-width=".18"/>')
            else:lines.append(f'<circle cx="{x[0]+.5}" cy="{x[1]+.5}" r=".16" fill="{colors[k%4]}"/>')
    lines.append('</svg>');(dest/'layout.svg').write_text('\n'.join(lines))
    (dest/'manifest.json').write_text(json.dumps({f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in dest.iterdir()},indent=2));return out
@_eda_instrument("package_layout030.main")
def main() -> None:
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('project');p.add_argument('output');a=p.parse_args();execute(json.loads(Path(a.project).read_text()),a.output)
if __name__=="__main__":
    raise SystemExit(_eda_run_cli(main))
