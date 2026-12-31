"""Parametric axis-aligned box union with conforming tetrahedral material regions.
Optional exact STEP union (per-material solids); not arbitrary freeform CAD.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
from eda.architecture import run_cli as _eda_run_cli
import argparse,json,math
from pathlib import Path
from itertools import permutations,product
import numpy as np
from .geometry import boundaries
from .mesh_import import validate_import
from .spec import require

def build(spec: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(isinstance(spec,dict) and set(spec)=={"boxes","max_cell_m"},"Box geometry schema")
    boxes=spec["boxes"];h=spec["max_cell_m"]
    require(type(h) in (float,int) and math.isfinite(h) and h>0 and isinstance(boxes,list) and 1<=len(boxes)<=32,"Geometry budget")
    for b in boxes:
        require(isinstance(b,dict) and set(b)=={"min_m","max_m","material"} and isinstance(b["material"],str) and 1<=len(b["material"])<=100,"Box schema")
        for k in ("min_m","max_m"):
            require(isinstance(b[k],list) and len(b[k])==3 and all(type(x) in (int,float) and math.isfinite(x) for x in b[k]),"Box corner")
        require(all(x<y for x,y in zip(b["min_m"],b["max_m"])),"Positive box extent")
    axes=[]
    for a in range(3):
        cuts=sorted({b[k][a] for b in boxes for k in ("min_m","max_m")});z=[cuts[0]]
        for x,y in zip(cuts,cuts[1:]):
            n=math.ceil((y-x)/h-1e-12);require(1<=n<=128,"Subdivision budget")
            z.extend(np.linspace(x,y,n+1)[1:].tolist())
        axes.append(z)
    dims=[len(a)-1 for a in axes];require(math.prod(dims)<=12000,"Grid-search cell budget")
    v=[];ids={};t=[];mat=[]
    def node(p: '_EDAAny') -> '_EDAAny':
        q=tuple(p)
        if q not in ids:ids[q]=len(v);v.append([axes[a][q[a]] for a in range(3)])
        return ids[q]
    for cell in product(*(range(n) for n in dims)):
        center=[(axes[a][i]+axes[a][i+1])/2 for a,i in enumerate(cell)]
        regions={b["material"] for b in boxes if all(x<c<y for x,c,y in zip(b["min_m"],center,b["max_m"]))}
        require(len(regions)<=1,"Overlapping distinct materials; partition input geometry")
        if not regions:continue
        require(len(t)<14400,"Tetrahedron budget")
        for perm in permutations(range(3)):
            p=list(cell);q=[node(p)]
            for a in perm:p[a]+=1;q.append(node(p))
            u=np.array([v[i] for i in q]);det=np.linalg.det(u[1:]-u[0])
            if det<0:q[2],q[3]=q[3],q[2]
            t.append(q);mat.append(next(iter(regions)))
    groups={}
    for f in boundaries(t):
        a,b,c=np.array([v[i] for i in f]);normal=np.cross(b-a,c-a);axis=int(np.argmax(np.abs(normal)))
        name="xyz"[axis]+("_max" if normal[axis]>0 else "_min")
        groups.setdefault(name,[]).append(list(f))
    out={"vertices_m":v,"tetrahedra":t,"cell_materials":mat,"boundary_groups":groups}
    validate_import(out,sorted(set(mat)))
    return out

def write_gmsh(mesh: '_EDAAny',path: '_EDAAny') -> None:
    mats=sorted(set(mesh["cell_materials"]));surfaces=sorted(mesh["boundary_groups"])
    tags={n:i+1 for i,n in enumerate(mats)};st={n:i+1 for i,n in enumerate(surfaces)}
    lines=["$MeshFormat","2.2 0 8","$EndMeshFormat","$PhysicalNames",str(len(mats)+len(surfaces))]
    for dim,table in ((2,st),(3,tags)):
        for name,id in table.items():
            require(all(x not in name for x in ('"','\\','\n','\r')),"Invalid Gmsh physical name")
            lines.append(f'{dim} {id} "{name}"')
    v=mesh["vertices_m"];t=mesh["tetrahedra"]
    lines+=["$EndPhysicalNames","$Nodes",str(len(v))]
    lines+=[" ".join([str(i+1),*(format(x,".17g") for x in p)]) for i,p in enumerate(v)]
    lines+=["$EndNodes","$Elements",str(len(t)+sum(map(len,mesh["boundary_groups"].values())))]
    i=1
    for n,fs in mesh["boundary_groups"].items():
        for f in fs:lines.append(" ".join(map(str,[i,2,2,st[n],st[n],*[x+1 for x in f]])));i+=1
    for c,n in zip(t,mesh["cell_materials"]):lines.append(" ".join(map(str,[i,4,2,tags[n],tags[n],*[x+1 for x in c]])));i+=1
    lines.append("$EndElements");path.write_text("\n".join(lines)+"\n",encoding="ascii")

def step_export(spec: '_EDAAny',mesh: '_EDAAny',path: '_EDAAny') -> None:
    import cadquery as cq
    # Fuse same-material boxes, keep different materials separate.
    compounds={}
    for b in spec["boxes"]:
        lo=np.array(b["min_m"])*1000;size=(np.array(b["max_m"])-np.array(b["min_m"]))*1000
        s=cq.Workplane("XY").box(*size,centered=(False,False,False)).translate(tuple(lo)).val()
        n=b["material"];compounds[n]=s if n not in compounds else compounds[n].fuse(s)
    solid=cq.Compound.makeCompound(list(compounds.values()))
    v=np.array(mesh["vertices_m"]);t=np.array(mesh["tetrahedra"]);volume=np.linalg.det(v[t[:,1:]]-v[t[:,0:1]]).sum()/6
    require(math.isclose(solid.Volume()*1e-9,volume,rel_tol=1e-8),"CAD/mesh volume mismatch")
    cq.exporters.export(solid,str(path));re=cq.importers.importStep(str(path))
    require(math.isclose(sum(s.Volume() for s in re.solids().vals())*1e-9,volume,rel_tol=1e-8),"CAD roundtrip volume mismatch")

@_eda_instrument("orthogonal_mesh.main")
def main() -> None:
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument("spec",type=Path);ap.add_argument("mesh",type=Path);ap.add_argument("--step",type=Path);a=ap.parse_args()
    spec=json.loads(a.spec.read_text());m=build(spec);write_gmsh(m,a.mesh)
    if a.step:step_export(spec,m,a.step)
if __name__=="__main__":
    raise SystemExit(_eda_run_cli(main))
