"""Memory-efficient exact grid routing (integer queues, goal-directed tie-break)."""
from typing import Any as _EDAAny, Iterator as _EDAIterator
import heapq
from collections import deque
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path
from ..spec import require,result
def inputs(rows: '_EDAAny',cols: '_EDAAny',start: '_EDAAny',goal: '_EDAAny',blocked: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    require(1<=rows<=200 and 1<=cols<=200 and len(blocked)<=40000,'Grid limit')
    require(all(len(p)==2 and all(type(x)is int for x in p) and 0<=p[0]<rows and 0<=p[1]<cols for p in [start,goal]+blocked),'Grid point')
    s=start[0]*cols+start[1];g=goal[0]*cols+goal[1];b={r*cols+c for r,c in blocked}
    require(s not in b and g not in b,'Endpoint blocked');return s,g,b
def neighbors(x: '_EDAAny',R: '_EDAAny',C: '_EDAAny') -> '_EDAIterator[_EDAAny]':
    r,c=divmod(x,C)
    if r:yield x-C
    if r+1<R:yield x+C
    if c:yield x-1
    if c+1<C:yield x+1
def route(rows: '_EDAAny',cols: '_EDAAny',start: '_EDAAny',goal: '_EDAAny',blocked: '_EDAAny',mode: '_EDAAny') -> 'dict[str, _EDAAny]':
    s,g,b=inputs(rows,cols,start,goal,blocked)
    pred=[-1]*(rows*cols);dist=[-1]*(rows*cols);dist[s]=0
    def h(x: '_EDAAny') -> '_EDAAny':r,c=divmod(x,cols);return abs(r-goal[0])+abs(c-goal[1])
    q=deque([s]) if mode!='astar' else [(h(s),0,s)]
    visits=0
    while q:
        if mode=='astar':
            _,neg,x=heapq.heappop(q)
            if -neg!=dist[x]:continue
        else:x=q.popleft()
        visits+=1
        if x==g:
            path=[x]
            while x!=s:x=pred[x];path.append(x)
            return result(dict(length=dist[g],visited=visits),path=[list(divmod(x,cols)) for x in path[::-1]],blocked=blocked,grid=[rows,cols])
        for y in neighbors(x,rows,cols):
            if y in b:continue
            d=dist[x]+1
            if dist[y]>=0 and dist[y]<=d:continue
            dist[y]=d;pred[y]=x
            if mode=='astar':heapq.heappush(q,(d+h(y),-d,y))
            else:q.append(y)
    require(False,'No legal grid path')
def lee(rows: '_EDAAny',cols: '_EDAAny',start: '_EDAAny',goal: '_EDAAny',blocked: '_EDAAny') -> '_EDAAny':return route(rows,cols,start,goal,blocked,'lee')
def astar(rows: '_EDAAny',cols: '_EDAAny',start: '_EDAAny',goal: '_EDAAny',blocked: '_EDAAny') -> '_EDAAny':return route(rows,cols,start,goal,blocked,'astar')
def certify(p: '_EDAAny',o: '_EDAAny') -> '_EDAAny':
    R,C=p['rows'],p['cols'];s,g,b=inputs(R,C,p['start'],p['goal'],p['blocked'])
    # Sparse-graph shortest path independent of integer search implementation.
    nodes=np.arange(R*C).reshape(R,C)
    a=np.r_[nodes[:,:-1].ravel(),nodes[:-1,:].ravel()];z=np.r_[nodes[:,1:].ravel(),nodes[1:,:].ravel()]
    mask=~np.isin(a,list(b))&~np.isin(z,list(b));a,z=a[mask],z[mask]
    graph=csr_matrix((np.ones(len(a)),(a,z)),shape=(R*C,R*C))
    d=shortest_path(graph,directed=False,indices=s,unweighted=True)[g]
    path=o['path']
    return path[0]==p['start'] and path[-1]==p['goal'] and all(0<=r<R and 0<=c<C and r*C+c not in b for r,c in path) and all(abs(a[0]-z[0])+abs(a[1]-z[1])==1 for a,z in zip(path,path[1:])) and len(path)-1==o['metrics']['length']==d
