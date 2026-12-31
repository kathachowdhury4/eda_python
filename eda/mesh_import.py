"""Strict Gmsh 2.2 ASCII linear-tet physical-group interchange.
No automatic curved CAD meshing; input must be a conforming, physically tagged mesh.
"""
from typing import Any as _EDAAny
from collections import defaultdict,Counter
import hashlib
import math
import shlex
import numpy as np
from .mesh_solver import tetra_data
from .spec import require

def validate_import(mesh: '_EDAAny', material_names: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    require(isinstance(mesh,dict) and set(mesh)=={"vertices_m","tetrahedra","cell_materials","boundary_groups"},"Imported mesh schema")
    vs,ts,ms,groups=(mesh[k] for k in ("vertices_m","tetrahedra","cell_materials","boundary_groups"))
    require(isinstance(vs,list) and 4<=len(vs)<=15000 and isinstance(ts,list) and 1<=len(ts)<=14400,"Imported project mesh budget")
    require(all(isinstance(p,list) and len(p)==3 and all(type(x) in (int,float) and math.isfinite(x) for x in p) for p in vs),"Numeric SI vertices")
    require(all(isinstance(t,list) and len(t)==4 and all(type(i)is int for i in t) for t in ts),"Integer tetrahedron indices")
    v,t,vol,_,surface=tetra_data(vs,ts)
    require(len({tuple(p) for p in v})==len(v),"Coincident vertices; merge before import")
    require(isinstance(ms,list) and len(ms)==len(t) and all(type(m)is str and m in material_names for m in ms),"Every cell needs a known material")
    require(set(ms)==set(material_names),"Each declared material must be used")
    require(isinstance(groups,dict) and 1<=len(groups)<=256,"Named boundary groups")
    covered=set();face_sets={}
    for name,fs in groups.items():
        require(isinstance(name,str) and 1<=len(name)<=100 and isinstance(fs,list) and len(fs)>0,"Boundary group name/faces")
        clean=[]
        for f in fs:
            require(isinstance(f,list) and len(f)==3 and all(type(i)is int for i in f) and len(set(f))==3,"Integer triangular boundary")
            key=tuple(sorted(f));require(key in surface and key not in covered,"Duplicate, overlapping or non-exterior boundary triangle")
            covered.add(key);clean.append(list(key))
        face_sets[name]=clean
    require(covered==surface,"Every exterior triangle must belong to exactly one boundary group")
    edges=Counter(tuple(sorted((f[i],f[j]))) for f in surface for i,j in ((0,1),(0,2),(1,2)))
    require(all(n==2 for n in edges.values()),"Exterior surface is not a closed two-manifold")
    owners={};parent=list(range(len(t)))
    def root(i: '_EDAAny') -> '_EDAAny':
        while parent[i]!=i:parent[i]=parent[parent[i]];i=parent[i]
        return i
    for i,cell in enumerate(t):
        for j in range(4):
            f=tuple(sorted(np.delete(cell,j)))
            if f in owners:
                a,b=root(i),root(owners[f]);parent[a]=b
            else:owners[f]=i
    require(len({root(i) for i in range(len(t))})==1,"Imported solid must be face-connected")
    nodes={k:np.array(sorted({i for f in fs for i in f}),dtype=int) for k,fs in face_sets.items()}
    mat=np.array([material_names.index(m) for m in ms],int)
    # Mean-ratio tetra quality: 1 equilateral, approaches 0 for slivers.
    sq=sum(np.sum((v[t[:,i]]-v[t[:,j]])**2,axis=1) for i in range(4) for j in range(i+1,4))
    quality=12*np.power(3*vol,2/3)/sq
    require(np.min(quality)>=1e-5,"Sliver mesh below mean-ratio quality floor")
    return v,t,mat,vol,nodes,face_sets,{"minimum_mean_ratio":float(quality.min()),"median_mean_ratio":float(np.median(quality)),"boundary_groups":{k:len(x) for k,x in face_sets.items()}}

def read_gmsh22(path: '_EDAAny', length_scale_m: 'float | int') -> 'tuple[_EDAAny, ...]':
    require(type(length_scale_m) in (float,int) and math.isfinite(length_scale_m) and length_scale_m>0,"Specify metres per input coordinate unit")
    raw=path.read_bytes();require(len(raw)<=20_000_000,"Mesh file exceeds 20 MB")
    lines=raw.decode("ascii").splitlines();i=0;sections={}
    while i<len(lines):
        start=lines[i].strip();i+=1
        require(start in ("$MeshFormat","$PhysicalNames","$Nodes","$Elements") and start not in sections,"Unsupported or repeated Gmsh section")
        end="$End"+start[1:];block=[]
        while i<len(lines) and lines[i].strip()!=end:block.append(lines[i].strip());i+=1
        require(i<len(lines),"Missing Gmsh section terminator");i+=1;sections[start]=block
    require(set(sections)=={"$MeshFormat","$PhysicalNames","$Nodes","$Elements"} and sections["$MeshFormat"]==["2.2 0 8"],"Only Gmsh 2.2 ASCII double precision supported")
    def records(name: '_EDAAny',limit: '_EDAAny') -> '_EDAAny':
        b=sections[name];require(bool(b) and int(b[0])==len(b)-1 and 0<int(b[0])<=limit,"Invalid section count");return b[1:]
    names={}
    for line in records("$PhysicalNames",512):
        parts=shlex.split(line);require(len(parts)==3,"Physical name row")
        dim,tag=int(parts[0]),int(parts[1]);name=parts[2]
        require(dim in (2,3) and tag>0 and 1<=len(name)<=100 and (dim,tag) not in names and name not in [v for (d,_),v in names.items() if d==dim],"Unique surface/volume tags and names")
        names[(dim,tag)]=name
    v=[];ids={}
    for line in records("$Nodes",15000):
        parts=line.split();require(len(parts)==4,"Node row");tag=int(parts[0]);require(tag>0 and tag not in ids,"Unique positive node ID");ids[tag]=len(v);v.append([float(x)*length_scale_m for x in parts[1:]])
    t=[];ms=[];groups=defaultdict(list);seen=set();flips=0
    for line in records("$Elements",80000):
        a=list(map(int,line.split()));require(len(a)>=3,"Element row");eid,kind,nt=a[:3]
        require(eid>0 and eid not in seen and kind in (2,4) and 1<=nt<=32,"Only linear triangle/tetra elements with physical tags supported")
        seen.add(eid);n=3 if kind==2 else 4;dim=2 if kind==2 else 3
        require(len(a)==3+nt+n and (dim,a[3]) in names and all(x in ids for x in a[3+nt:]),"Missing physical group or invalid connectivity")
        conn=[ids[x] for x in a[3+nt:]];name=names[(dim,a[3])]
        if kind==2:groups[name].append(conn)
        else:
            pts=np.asarray([v[x] for x in conn]);det=np.linalg.det(pts[1:]-pts[0])
            if det<0:conn[2],conn[3]=conn[3],conn[2];flips+=1
            t.append(conn);ms.append(name)
    out={"vertices_m":v,"tetrahedra":t,"cell_materials":ms,"boundary_groups":dict(groups)}
    validate_import(out,sorted(set(ms)))
    return out,{"source_sha256":hashlib.sha256(raw).hexdigest(),"format":"gmsh-2.2-ascii","length_scale_m":length_scale_m,"reoriented_tetrahedra":flips}
