"""Exact geometry construction and bounded design-data clustering."""
from typing import Any as _EDAAny
from collections import defaultdict
from fractions import Fraction
import math
import numpy as np
from ..spec import require,positive,result

def steiner(terminals: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(2<=len(terminals)<=3 and all(len(p)==2 and all(type(v)is int and 0<=v<=1000 for v in p) for p in terminals),'Three-terminal scope')
    x,y=(sorted(p[j] for p in terminals)[len(terminals)//2] for j in range(2))
    # Build merged unit intervals directly instead of walking and normalizing edges.
    horizontal=defaultdict(list);vertical=defaultdict(list)
    for a,b in terminals:
        horizontal[b].append((min(a,x),max(a,x)));vertical[x].append((min(b,y),max(b,y)))
    links=[]
    for b,ranges in horizontal.items():
        cells=set(i for lo,hi in ranges for i in range(lo,hi));links.extend(((i,b),(i+1,b)) for i in cells)
    for a,ranges in vertical.items():
        cells=set(i for lo,hi in ranges for i in range(lo,hi));links.extend(((a,i),(a,i+1)) for i in cells)
    return result(dict(length=len(links)),edges=sorted(links),junction=[x,y])

def htree(span: '_EDAAny',levels: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(span=span);require(1<=levels<=5,'Tree depth')
    # Generate all positions on an integer dyadic lattice; convert to physical
    # units at output only, independently retaining exact wire topology.
    den=2**(levels+1);size=den;edges=[];parents=[(0,0)]
    for _ in range(levels):
        nxt=[];delta=size//4
        for x,y in parents:
            for a in (-1,1):
                xx=x+a*delta;edges.append(((x,y),(xx,y)))
                for b in (-1,1):
                    yy=y+b*delta;edges.append(((xx,y),(xx,yy)));nxt.append((xx,yy))
        size//=2;parents=nxt
    scale=Fraction(span,den) if type(span)is int else Fraction(span)/den
    e=[[[float(u*scale),float(v*scale)] for u,v in pair] for pair in edges]
    length=Fraction(span)*(1-Fraction(1,2**levels))
    wire=sum(abs(a[0]-b[0])+abs(a[1]-b[1]) for a,b in edges)*scale
    return result(dict(sinks=len(parents),root_to_leaf_length=float(length),skew_length=0.,total_wirelength=float(wire)),edges=e,lattice_edges=edges,lattice_denominator=den)

def kmeans(x: '_EDAAny',clusters: '_EDAAny',seed: '_EDAAny') -> 'dict[str, _EDAAny]':
    X=np.asarray(x,dtype=float);require(X.ndim==2 and 2<=len(X)<=5000 and X.shape[1]<=100 and 1<=clusters<=min(len(X),50) and 0<=seed<=2**32-1,'Cluster bounds')
    # Global scaling before translation avoids overflow/underflow in distances.
    scale=float(np.max(np.abs(X)));scale=scale if scale else 1.
    Y=X/scale;origin=Y[0].copy();Y=Y-origin
    rng=np.random.default_rng(seed);best=None
    for _ in range(10):
        centers=[Y[int(rng.integers(len(Y)))]];nearest=np.sum((Y-centers[0])**2,axis=1)
        for j in range(1,clusters):
            total=nearest.sum()
            idx=int(rng.choice(len(Y),p=nearest/total)) if total>0 else int(rng.integers(len(Y)))
            centers.append(Y[idx]);nearest=np.minimum(nearest,np.sum((Y-Y[idx])**2,axis=1))
        C=np.array(centers);old_labels=None
        for it in range(300):
            # Chunked distance matrix, avoiding O(N*K*D) peak allocation.
            dist=np.column_stack([np.einsum('ij,ij->i',Y-c,Y-c) for c in C])
            labels=dist.argmin(axis=1)
            new=C.copy()
            for j in range(clusters):
                rows=Y[labels==j]
                if len(rows):new[j]=rows.mean(axis=0)
            if old_labels is not None and np.array_equal(labels,old_labels):
                C=new;break
            C=new;old_labels=labels
        dist=np.sum((Y-C[labels])**2,axis=1);objective=float(dist.sum())
        if best is None or objective<best[0]:best=(objective,labels.copy(),C.copy())
        if objective==0:break
    inertia,labels,C=best
    # Convert with extended precision for the case where the physical SSE
    # underflows, retaining normalized SSE explicitly for design comparison.
    physical=float(np.longdouble(inertia)*np.longdouble(scale)**2)
    return result(dict(inertia=physical,normalized_inertia=inertia),labels=labels,centers=(C+origin)*scale,normalization_scale=scale)
