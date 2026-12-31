"""Independent graph-cut upper bound and constructive region feasibility."""
from typing import Any as _EDAAny
from collections import Counter
from .packing import lut,regions
KERNELS={'D08-F02':lut,'D08-F08':regions}
def verify(fid: '_EDAAny',p: '_EDAAny',o: '_EDAAny') -> '_EDAAny':
    m=o['metrics']
    if fid=='D08-F08':
        a=o['assignment'];n=p['regions'];cap=p['capacity'];L=p['loads'];C=[0]*n
        if len(a)!=len(L) or any(type(i)is not int or not 0<=i<n for i in a):return False
        for i,v in zip(a,L):C[i]+=v
        return all(x<=cap for x in C) and m['placed']==len(L) and o['remaining']==[cap-x for x in C] and o['region_loads']==C and o['used_regions']==sum(x>0 for x in C) and o['volume_lower_bound']==(sum(L)+cap-1)//cap
    if fid=='D08-F02':
        F={f['name']:set(f['inputs']) for f in p['functions']};cap=p['max_inputs'];seen=[];pairs=0
        for g in o['packing']:
            names=g['names']
            if not 1<=len(names)<=2 or any(n not in F for n in names):return False
            inputs=set.union(*(F[n] for n in names));seen.extend(names);pairs+=len(names)==2
            if set(g['inputs'])!=inputs or len(inputs)>cap:return False
        if Counter(seen)!=Counter(F.keys()) or m['sites']!=len(o['packing']):return False
        barrier=set(o['barrier'])
        if not barrier<=set(F):return False
        # Independent disjoint-set component construction after barrier removal.
        rest=sorted(set(F)-barrier);parent={n:n for n in rest};sizes={n:1 for n in rest}
        def root(a: '_EDAAny') -> '_EDAAny':
            while parent[a]!=a:a=parent[a]
            return a
        for i,a in enumerate(rest):
            for b in rest[i+1:]:
                if len(F[a]|F[b])<=cap:
                    x,y=root(a),root(b)
                    if x!=y:parent[y]=x;sizes[x]+=sizes[y]
        odd=sum(sizes[n]%2 for n in rest if parent[n]==n);upper=(len(F)+len(barrier)-odd)//2
        return pairs==upper==o['matching_upper_bound']==o['matching_size'] and odd==o['odd_components_after_barrier'] and m['sites']==len(F)-pairs
    raise KeyError(fid)
