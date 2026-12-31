"""Geometry-driven planar MOS extraction and graph LVS.
Strict research process: rectangular diffusion, crossing rectangular poly,
explicit N/P implants and body regions, metal contacts. Source/drain symmetric.
"""
from typing import Any as _EDAAny
from collections import defaultdict,Counter
from ..spec import require
from ..upgrade083.layout import rects,overlap,union_area,clip,distance
def contains(a: '_EDAAny',b: '_EDAAny',margin: 'int'=0) -> '_EDAAny':
    return a[0]+margin<=b[0] and a[1]-margin>=b[1] and a[2]+margin<=b[2] and a[3]-margin>=b[3]
def extract(shapes: '_EDAAny',ports: '_EDAAny',process: '_EDAAny',schematic: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(set(process)=={"layers","dbu_m","gate_extension","contact_enclosure","minimum_channel","minimum_width","gate_spacing","metal_spacing"} and 0<process["dbu_m"]<=1e-5,"Process schema")
    layers=process["layers"];require(set(layers)=={"active","poly","nimplant","pimplant","nbody","pbody","metal","contact","body_contact"} and len(set(layers.values()))==len(layers),"Process layer map")
    require(all(type(process[k]) is int and process[k]>0 for k in ("gate_extension","contact_enclosure","minimum_channel","minimum_width","gate_spacing","metal_spacing")),"Process rules")
    require(1<=len(shapes)<=5000,"Geometry budget");rows=defaultdict(list);ids=set();inv={v:k for k,v in layers.items()}
    for s in shapes:
        require(set(s)=={"id","layer","polygon"} and s["id"] not in ids and s["layer"] in inv,"Shape schema");ids.add(s["id"]);r=rects(s["polygon"]);require(len(r)==1,"Research extraction supports rectangular shapes");rows[inv[s["layer"]]].append((s["id"],r[0]))
    conductors=[];devices=[];errors=[]
    def add(kind: '_EDAAny',tag: '_EDAAny',r: '_EDAAny') -> '_EDAAny':
        i=len(conductors);conductors.append((kind,tag,r));return i
    for k in ("poly","metal","nbody","pbody"):
        for tag,r in rows[k]:add(k,tag,r)
    poly={name:i for i,(k,name,r) in enumerate(conductors) if k=="poly"}
    bodies={name:i for i,(k,name,r) in enumerate(conductors) if k in ("nbody","pbody")}
    for tag,a in rows["active"]:
        # A single active rectangle, intersecting gates must traverse it vertically.
        choices=[k for k in ("nimplant","pimplant") if any(contains(r,a) for _,r in rows[k])]
        require(len(choices)==1,"Active implant must be unambiguous")
        kind="NMOS" if choices[0]=="nimplant" else "PMOS";bk="pbody" if kind=="NMOS" else "nbody"
        body=[bodies[name] for name,r in rows[bk] if contains(r,a)]
        require(len(body)==1,"Unique body region required")
        gs=sorted([(p,g) for p,g in rows["poly"] if overlap(a,g)],key=lambda z:z[1][0])
        require(gs,"Active without crossing gate is unsupported in this bounded deck")
        left=a[0];diff=[];channels=[]
        for p,g in gs:
            require(left<g[0]<g[1]<a[1] and g[2]<=a[2]-process["gate_extension"] and g[3]>=a[3]+process["gate_extension"],"Gate crossing/extension")
            if g[1]-g[0]<process["minimum_channel"] or a[3]-a[2]<process["minimum_width"]:errors.append({"rule":"channel_size","gate":p})
            if channels and g[0]-left<process["gate_spacing"]:errors.append({"rule":"gate_spacing","gate":p})
            diff.append(add("diff",tag+":"+str(len(diff)),(left,g[0],a[2],a[3])));channels.append((p,g));left=g[1]
        diff.append(add("diff",tag+":"+str(len(diff)),(left,a[1],a[2],a[3])))
        for j,(p,g) in enumerate(channels):devices.append({"kind":kind,"pins":[diff[j],poly[p],diff[j+1],body[0]],"w_dbu":a[3]-a[2],"l_dbu":g[1]-g[0]})
    require(devices,"No MOS device recognized")
    parent=list(range(len(conductors)))
    def find(i: '_EDAAny') -> '_EDAAny':
        while parent[i]!=i:parent[i]=parent[parent[i]];i=parent[i]
        return i
    def union(i: '_EDAAny',j: '_EDAAny') -> None:parent[find(i)]=find(j)
    for i,(k,tag,a) in enumerate(conductors):
        for j,(l,other,b) in enumerate(conductors[:i]):
            # Separate active diffusion segments only merge by physical touching.
            if k==l and distance(a,b)==0:union(i,j)
            elif k==l=="metal" and distance(a,b)<process["metal_spacing"]:errors.append({"rule":"metal_spacing","shapes":[tag,other]})
    for ck in ("contact","body_contact"):
        for tag,c in rows[ck]:
            targets=("poly","diff") if ck=="contact" else ("nbody","pbody")
            lower=[i for i,(k,_,r) in enumerate(conductors) if k in targets and contains(r,c,process["contact_enclosure"])]
            upper=[i for i,(k,_,r) in enumerate(conductors) if k=="metal" and contains(r,c,process["contact_enclosure"])]
            if len(lower)!=1 or len(upper)!=1:errors.append({"rule":"contact_enclosure_or_ambiguity","id":tag});continue
            union(lower[0],upper[0])
    names=defaultdict(list);seen=set()
    for p in ports:
        require(set(p)=={"name","xy"} and p["name"] not in seen,"Unique external port");seen.add(p["name"]);x,y=p["xy"]
        hits=[i for i,(k,_,r) in enumerate(conductors) if k=="metal" and r[0]<=x<=r[1] and r[2]<=y<=r[3]]
        if not hits:errors.append({"rule":"port_open","port":p["name"]});continue
        names[find(hits[0])].append(p["name"])
    for a in names.values():
        if len(a)>1:errors.append({"rule":"port_short","ports":a})
    roots=lambda i:names[find(i)][0] if names[find(i)] else "_internal_"+str(find(i))
    netlist=[{**d,"pins":[roots(i) for i in d["pins"]]} for d in devices]
    # Isomorphism includes immutable external labels and MOS G/B roles; S/D symmetric.
    require(len(schematic)<=5000,"Schematic budget")
    def signature(d: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        require(set(d)=={"kind","pins","w_dbu","l_dbu"} and d["kind"] in ("NMOS","PMOS") and len(d["pins"])==4,"Device schematic")
        return (d["kind"],d["w_dbu"],d["l_dbu"])
    def equivalent(a: '_EDAAny',b: '_EDAAny') -> '_EDAAny':
        if len(a)!=len(b) or Counter(map(signature,a))!=Counter(map(signature,b)):return False
        # Refine net colors by adjacent device type and terminal role. Backtracking
        # preserves one-to-one internal net assignments and fixed port identity.
        def colors(ds: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
            result=defaultdict(list)
            for d in ds:
                for j,n in enumerate(d["pins"]):result[n].append((signature(d),("SD","G","SD","B")[j]))
            return {n:(n if n in seen else None,tuple(sorted(v))) for n,v in result.items()}
        ca,cb=colors(a),colors(b)
        if Counter(ca.values())!=Counter(cb.values()):return False
        candidates=[]
        for d in a:
            options=[]
            for j,e in enumerate(b):
                if signature(d)!=signature(e):continue
                for pins in (e["pins"],[e["pins"][2],e["pins"][1],e["pins"][0],e["pins"][3]]):
                    if all(ca[x]==cb[y] for x,y in zip(d["pins"],pins)):options.append((j,list(zip(d["pins"],pins))))
            candidates.append(options)
        require(len(a)<=500,"Exact ambiguous graph match budget (500 devices)")
        seq=sorted(range(len(a)),key=lambda i:len(candidates[i]));visits=0
        def visit(k: '_EDAAny',used: '_EDAAny',forward: '_EDAAny',reverse: '_EDAAny') -> 'bool':
            nonlocal visits
            visits+=1;require(visits<=200000,"Device LVS search budget")
            if k==len(seq):return True
            for j,pairs in candidates[seq[k]]:
                if j in used:continue
                f=forward.copy();r=reverse.copy();ok=True
                for x,y in pairs:
                    if (x in f and f[x]!=y) or (y in r and r[y]!=x):ok=False;break
                    f[x]=y;r[y]=x
                if ok and visit(k+1,used|{j},f,r):return True
            return False
        return visit(0,set(),{}, {})
    same=equivalent(netlist,schematic)
    return {"passed":same and not errors,"lvs_equivalent":same,"violations":errors,"devices":netlist,"dimensions_m":[{"w":d["w_dbu"]*process["dbu_m"],"l":d["l_dbu"]*process["dbu_m"]} for d in netlist],"scope":"planar rectangular MOS recognition with explicit body regions, contacts and graph LVS; research process, no foundry deck"}

def simulate_layout(shapes: '_EDAAny',ports: '_EDAAny',process: '_EDAAny',schematic: '_EDAAny',models: '_EDAAny',external_elements: '_EDAAny',analysis: '_EDAAny',probe_nodes: '_EDAAny',node_map: '_EDAAny',temperature_C: 'float'=27.) -> 'dict[str, _EDAAny]':
    """Extract -> LVS gate -> native MOS simulation using explicit model cards.
    The caller supplies model identities; no substitution of unknown process cards."""
    from ..upgrade083.spice import run
    result=extract(shapes,ports,process,schematic);require(result["passed"],"Physical LVS/DRC gate failed")
    require(set(models)=={"NMOS","PMOS"} and set(node_map)=={p["name"] for p in ports} and len(set(node_map.values()))==len(node_map),"Explicit MOS cards and terminal map")
    nets={n for d in result["devices"] for n in d["pins"]};mapping={n:node_map.get(n,"int"+n.removeprefix("_internal_")) for n in nets}
    require(len(set(mapping.values()))==len(mapping),"Extracted node aliases")
    elements=list(external_elements)
    for i,d in enumerate(result["devices"]):
        s,g,dr,b=[mapping[x] for x in d["pins"]];card=models[d["kind"]]
        require(card["type"]==d["kind"],"Model polarity")
        elements.append({"name":"Mext"+str(i),"kind":"M","nodes":[dr,g,s,b],"model":card["name"],"geometry":{"w":d["w_dbu"]*process["dbu_m"],"l":d["l_dbu"]*process["dbu_m"]}})
    project={"elements":elements,"models":[models[k] for k in ("NMOS","PMOS")],"analysis":analysis,"probe_nodes":probe_nodes,"temperature_C":temperature_C}
    return {"physical":result,"extracted_spice_project":project,"simulation":run(project),"scope":"research rectangular MOS layout to native transistor-level circuit; S/D symmetric model assumption"}
