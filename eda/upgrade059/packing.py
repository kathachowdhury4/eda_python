"""Original polynomial general-graph LUT matching and capacity-certified packing."""
from typing import Any as _EDAAny
from collections import deque
from ..spec import require,result

def graph_components(adj: '_EDAAny',excluded: 'tuple[_EDAAny, ...]'=()) -> 'list[_EDAAny]':
    unseen=set(range(len(adj)))-set(excluded);groups=[]
    while unseen:
        root=min(unseen);unseen.remove(root);q=[root];c=[]
        while q:
            u=q.pop();c.append(u)
            for v in adj[u]:
                if v in unseen:unseen.remove(v);q.append(v)
        groups.append(sorted(c))
    return groups

def blossom(adj: '_EDAAny',excluded: 'tuple[_EDAAny, ...]'=()) -> 'list[_EDAAny]':
    """Edmonds alternating forest contraction for unweighted maximum matching.
    Original implementation; certificate verified separately via Tutte-Berge.
    """
    n=len(adj);skip=set(excluded);match=[-1]*n
    def search(root: '_EDAAny') -> 'bool':
        parent=[-1]*n;base=list(range(n));used=[False]*n;used[root]=True;q=deque([root])
        def lca(a: '_EDAAny',b: '_EDAAny') -> '_EDAAny':
            seen=set()
            while True:
                a=base[a];seen.add(a)
                if match[a]==-1:break
                a=parent[match[a]]
            while True:
                b=base[b]
                if b in seen:return b
                b=parent[match[b]]
        def mark(a: '_EDAAny',b: '_EDAAny',child: '_EDAAny',marked: '_EDAAny') -> None:
            while base[a]!=b:
                marked.add(base[a]);marked.add(base[match[a]]);parent[a]=child;child=match[a];a=parent[match[a]]
        while q:
            u=q.popleft()
            for v in adj[u]:
                if v in skip or base[u]==base[v] or match[u]==v:continue
                if v==root or (match[v]!=-1 and parent[match[v]]!=-1):
                    b=lca(u,v);marked=set();mark(u,b,v,marked);mark(v,b,u,marked)
                    for i in range(n):
                        if i not in skip and base[i] in marked:
                            base[i]=b
                            if not used[i]:used[i]=True;q.append(i)
                elif parent[v]==-1:
                    parent[v]=u
                    if match[v]==-1:
                        while v!=-1:
                            p=parent[v];nv=match[p] if p!=-1 else -1;match[v]=p
                            if p!=-1:match[p]=v
                            v=nv
                        return True
                    w=match[v]
                    if not used[w]:used[w]=True;q.append(w)
        return False
    for i in range(n):
        if i not in skip and match[i]==-1:search(i)
    return [(i,j) for i,j in enumerate(match) if i<j]

def lut(functions: '_EDAAny',max_inputs: 'int') -> 'dict[str, _EDAAny]':
    require(type(max_inputs)is int and 1<=max_inputs<=8 and 1<=len(functions)<=500 and len({x['name'] for x in functions})==len(functions),'LUT scope')
    sets=[set(f['inputs']) for f in functions];require(all(1<=len(s)<=max_inputs for s in sets),'LUT input bounds')
    n=len(sets);adj=[[] for _ in sets]
    # Identical signatures are common in FPGA packing; use signature groups to
    # avoid repeated set unions, but preserve individual function instances.
    for i in range(n):
        for j in range(i+1,n):
            if len(sets[i]|sets[j])<=max_inputs:adj[i].append(j);adj[j].append(i)
    components=graph_components(adj);pairs=[];barrier=[]
    if all(all(len(adj[i])==len(c)-1 for i in c) for c in components):
        for c in components:pairs.extend(zip(c[::2],c[1::2]))
    else:
        require(n<=130,'General nonclique matching certificate budget')
        pairs=blossom(adj);target=len(pairs)
        # Gallai-Edmonds D: vertices exposable in some maximum matching;
        # A=N(D)\D is a Tutte-Berge barrier.
        D={i for i in range(n) if len(blossom(adj,[i]))==target};barrier=sorted({v for u in D for v in adj[u]}-D)
    used={i for e in pairs for i in e};groups=[list(e) for e in pairs]+[[i] for i in range(n) if i not in used];odd=sum(len(c)%2 for c in graph_components(adj,barrier));upper=(n+len(barrier)-odd)//2
    require(len(pairs)==upper,'Tutte-Berge cardinality proof')
    return result(dict(sites=len(groups)),packing=[dict(names=[functions[i]['name'] for i in g],inputs=sorted(set.union(*(sets[i] for i in g)))) for g in groups],matching_size=len(pairs),barrier=[functions[i]['name'] for i in barrier],odd_components_after_barrier=odd,matching_upper_bound=upper,proof='Tutte-Berge upper bound equals feasible matching size')

def regions(loads: '_EDAAny',regions: 'int',capacity: 'int') -> 'dict[str, _EDAAny]':
    require(type(regions)is int and type(capacity)is int and 1<=regions<=1000 and 1<=len(loads)<=10000 and all(type(x)is int and 0<x<=capacity for x in loads),'Region bounds')
    require(sum(loads)<=regions*capacity,'Aggregate clock load exceeds capacity')
    ids=sorted(range(len(loads)),key=lambda i:(-loads[i],i));left=[capacity]*regions;assignment=[-1]*len(loads)
    for i in ids:
        j=next((k for k,c in enumerate(left) if c>=loads[i]),None)
        if j is None:break
        left[j]-=loads[i];assignment[i]=j
    if -1 in assignment:
        require(len(loads)<=45 and regions<=15,'Exact fallback search budget')
        left=[capacity]*regions;assignment=[-1]*len(loads);visited=0
        def search(k: '_EDAAny') -> 'bool':
            nonlocal visited
            visited+=1;require(visited<=500000,'Branch-and-bound certificate budget')
            if k==len(ids):return True
            i=ids[k];v=loads[i];seen=set()
            for j,c in enumerate(left):
                if c>=v and c not in seen:
                    seen.add(c);left[j]-=v;assignment[i]=j
                    if search(k+1):return True
                    left[j]+=v;assignment[i]=-1
            return False
        require(search(0),'No feasible clock-region allocation')
    counts=[capacity-x for x in left];return result(dict(placed=len(loads)),remaining=left,assignment=assignment,region_loads=counts,used_regions=sum(x>0 for x in counts),volume_lower_bound=(sum(loads)+capacity-1)//capacity,capacity=capacity)
