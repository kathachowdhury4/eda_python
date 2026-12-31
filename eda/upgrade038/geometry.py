"""Analytic constructive geometry with outward-oriented indexed boundary meshes.
Rectilinear solids and circular sweeps only; no arbitrary CAD surface claims."""
from typing import Any as _EDAAny
import math,itertools
import numpy as np
from ..spec import require,positive,result

def polygon_boolean(a: '_EDAAny',b: '_EDAAny',operation: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(operation in ('union','intersection','difference','xor') and 1<=len(a)+len(b)<=80,'Boolean scope')
    boxes=a+b;require(all(len(r)==4 and r[0]<r[2] and r[1]<r[3] for r in boxes),'Invalid rectangle')
    xs=sorted({x for r in boxes for x in (r[0],r[2])});ys=sorted({y for r in boxes for y in (r[1],r[3])})
    X={x:i for i,x in enumerate(xs)};Y={y:i for i,y in enumerate(ys)}
    def raster(rs: '_EDAAny') -> 'bool':
        d=np.zeros((len(xs),len(ys)),dtype=np.int32)
        for x0,y0,x1,y1 in rs:
            i,j,k,l=X[x0],Y[y0],X[x1],Y[y1];d[i,j]+=1;d[k,j]-=1;d[i,l]-=1;d[k,l]+=1
        return d.cumsum(0).cumsum(1)[:-1,:-1]>0
    A,B=raster(a),raster(b);mask={'union':A|B,'intersection':A&B,'difference':A&~B,'xor':A^B}[operation]
    tiles=[[xs[i],ys[j],xs[i+1],ys[j+1]] for i,j in np.argwhere(mask)]
    return result(dict(area=math.fsum((x1-x0)*(y1-y0) for x0,y0,x1,y1 in tiles),tiles=len(tiles)),rectangles=tiles)

def box_boundary(coords: '_EDAAny',mask: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    """Remove internal faces and deduplicate lattice coordinates."""
    verts=[];tri=[];index={}
    def vertex(p: '_EDAAny') -> '_EDAAny':
        if p not in index:index[p]=len(verts);verts.append([coords[i][p[i]] for i in range(3)])
        return index[p]
    for cell in np.argwhere(mask):
        i,j,k=map(int,cell)
        for axis in range(3):
            u=(axis+1)%3;v=(axis+2)%3
            for side in (0,1):
                nb=cell.copy();nb[axis]+=2*side-1
                if all(0<=nb[d]<mask.shape[d] for d in range(3)) and mask[tuple(nb)]:continue
                seq=[(0,0),(1,0),(1,1),(0,1)]
                if not side:seq=seq[::-1]
                face=[]
                for a,b in seq:
                    p=[i,j,k];p[axis]+=side;p[u]+=a;p[v]+=b;face.append(vertex(tuple(p)))
                tri.extend([[face[0],face[1],face[2]],[face[0],face[2],face[3]]])
    return dict(vertices_m=verts,surface_triangles=tri)

def csg(size_a: '_EDAAny',size_b: '_EDAAny',offset: '_EDAAny',operation: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(len(size_a)==len(size_b)==len(offset)==3 and min(size_a+size_b)>0 and operation in ('union','difference','intersection'),'Solid parameters')
    coords=[sorted({0.,size_a[i],offset[i],offset[i]+size_b[i]}) for i in range(3)]
    require(all(len(c)>=2 for c in coords),'Collapsed solid')
    mask=np.zeros(tuple(len(c)-1 for c in coords),bool);volume=[]
    for idx in np.ndindex(mask.shape):
        lo=[coords[d][idx[d]] for d in range(3)];hi=[coords[d][idx[d]+1] for d in range(3)]
        A=all(0<=lo[d] and hi[d]<=size_a[d] for d in range(3));B=all(offset[d]<=lo[d] and hi[d]<=offset[d]+size_b[d] for d in range(3))
        mask[idx]={'union':A or B,'difference':A and not B,'intersection':A and B}[operation]
        if mask[idx]:volume.append(math.prod(hi[d]-lo[d] for d in range(3)))
    require(volume,'Empty solid after Boolean')
    from scipy.ndimage import label
    return result(dict(volume_m3=math.fsum(volume),solid_count=int(label(mask)[1])),geometry=box_boundary(coords,mask))

def extrude(width: '_EDAAny',depth: '_EDAAny',height: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(width=width,depth=depth,height=height)
    return result(dict(volume_m3=width*depth*height,solid_count=1),geometry=box_boundary([[0,width],[0,depth],[0,height]],np.ones((1,1,1),bool)))

def circular_mesh(radius: '_EDAAny',height: '_EDAAny',tolerance: '_EDAAny',inner: 'float'=0.,shift: 'tuple[_EDAAny, ...]'=(0.,0.)) -> 'dict[_EDAAny, _EDAAny]':
    # Chord sagitta bound, at least 64 segments to bound discrete volume error.
    n=max(64,math.ceil(math.pi/math.acos(max(-1,1-min(tolerance/radius,1.)))))
    require(n<=4096,'Tessellation budget')
    theta=2*math.pi*np.arange(n)/n;v=[];f=[]
    for r in ([radius,inner] if inner else [radius]):
        for z in (0.,height):v.extend([[shift[0]+r*math.cos(t),shift[1]+r*math.sin(t),z] for t in theta])
    for i in range(n):
        j=(i+1)%n;f.extend([[i,j,j+n],[i,j+n,i+n]])
        if inner:
            a,b=2*n+i,2*n+j;c,d=a+n,b+n
            f.extend([[a,d,b],[a,c,d],[i,a,b],[i,b,j],[i+n,j+n,d],[i+n,d,c]])
    if not inner:
        bot=len(v);v.extend([[shift[0],shift[1],0.],[shift[0],shift[1],height]])
        for i in range(n):
            j=(i+1)%n;f.extend([[bot,j,i],[bot+1,i+n,j+n]])
    return dict(vertices_m=v,surface_triangles=f)

def tessellate(radius: '_EDAAny',height: '_EDAAny',tolerance: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(radius=radius,height=height,tolerance=tolerance);require(tolerance>=radius/500,'Tolerance budget')
    g=circular_mesh(radius,height,tolerance)
    return result(dict(volume_m3=math.pi*radius**2*height,triangles=len(g['surface_triangles']),vertices=len(g['vertices_m'])),geometry=g)

def barrel(drill: '_EDAAny',plating: '_EDAAny',length: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(drill=drill,plating=plating,length=length);r=drill/2;R=r+plating
    return result(dict(volume_m3=math.pi*plating*(drill+plating)*length,solid_count=1),geometry=circular_mesh(R,length,R/500,r))

def bvh(boxes: '_EDAAny',query: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(boxes)<=2000 and all(len(b)==6 and all(b[i]<b[i+3] for i in range(3)) for b in boxes+[query]),'Invalid AABB')
    a=np.asarray(boxes,float);q=np.asarray(query,float)
    hits=np.flatnonzero(np.all(a[:,:3]<=q[3:],axis=1)&np.all(a[:,3:]>=q[:3],axis=1))
    return result(dict(matches=len(hits)),indices=hits)

def mesh_checks(o: '_EDAAny',expected: '_EDAAny',tol: 'float'=.005) -> '_EDAAny':
    from collections import Counter
    g=o['geometry'];v=np.array(g['vertices_m'],float);f=np.array(g['surface_triangles'],int)
    if v.ndim!=2 or f.ndim!=2 or f.shape[1]!=3 or np.any(f<0) or np.any(f>=len(v)):return False
    edges=Counter((int(a),int(b)) for t in f for a,b in zip(t,np.roll(t,-1)))
    if any(n!=1 or edges.get((b,a),0)!=1 for (a,b),n in edges.items()):return False
    # Translate before divergence theorem to reduce cancellation.
    w=v-v[0];a,b,c=w[f[:,0]],w[f[:,1]],w[f[:,2]]
    vol=math.fsum(np.einsum('ij,ij->i',a,np.cross(b,c)))/6
    return math.isclose(vol,expected,rel_tol=tol,abs_tol=0) and vol>0
