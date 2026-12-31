from typing import Any as _EDAAny
from eda.architecture import handled_error as _eda_handled_error
import math,time
import numpy as np
from ..models import MODELS
from ..spec import clean
from . import kernels as k
N={}
D={
'D05-F15':(k.rtl,dict(width=32,initial=7,inputs=[3]*10000,enables=[True]*10000,resets=[False]*10000),'Segmented modular prefix-scan'),
'D05-F20':(k.schedule,dict(operations=[{'id':str(i),'deps':[str(i-1)] if i else [],'cycles':1} for i in range(500)]),'Linear-time dataflow DAG scheduling'),
'D06-F13':(k.dram,dict(arrivals=list(range(10000)),rows=[i//3 for i in range(10000)],hit=2,miss=5),'Max-plus prefix timing'),
'D08-F15':(k.reconfig,dict(rows=1000,cols=1000,regions=[[0,0,500,1000],[500,0,500,1000]]),'2D difference-array occupancy'),
'D09-F02':(k.seqpair,dict(sizes={str(i):[1.,1.] for i in range(200)},positive_seq=[str(i) for i in range(200)],negative_seq=[str(i) for i in range(200)]),'Fenwick-tree precedence packing'),
'D09-F17':(k.legalize,dict(widths={str(i):2 for i in range(40)},targets={str(i):[i*2,0] for i in range(40)},rows=10,sites=100),'Prefix-occupancy site legalization'),
'D09-F13':(k.congestion,dict(positions=[[0.,0.],[100.,100.]],nets=[[0,1]]*1000,bins=100,width=100.,height=100.,capacity=1.),'Difference-array RUDY rasterization'),
'D19-F11':(k.graph_embedding,dict(features=[[float(i%3),1.] for i in range(1000)],edges_spec=[[i,i+1] for i in range(999)],weights=[[1.,0.],[0.,1.]]),'Sparse adjacency mean message passing'),
'D20-F08':(k.orchestrate,dict(tasks=[{'id':str(i),'deps':[str(i-1)] if i else [],'tool':'check'} for i in range(1000)],allowlist=['check'],budget=1000),'Levelized dependency scheduling'),
'D07-F08':(k.delay_map,dict(stages=1000,span=list(range(1,51)),delay=[float(x) for x in range(1,51)],area=[float(x) for x in range(1,51)]),'Compact optimal mapping dynamic program'),
}
def certify(fid: '_EDAAny',p: '_EDAAny',o: '_EDAAny') -> '_EDAAny':
    m=o['metrics']
    if fid=='D05-F15':
        q=p['initial'];a=[q]
        for x,e,r in zip(p['inputs'],p['enables'],p['resets']):
            q=0 if r else (q+x)%(2**p['width']) if e else q;a.append(q)
        return o['series']['register']==a and m['final']==q
    if fid=='D05-F20':
        v=o['schedule'];ops={x['id']:x for x in p['operations']}
        return set(v)==set(ops) and all(v[i]['start']==max((v[j]['end'] for j in x['deps']),default=0) and v[i]['end']==v[i]['start']+x['cycles'] for i,x in ops.items()) and m['makespan']==max(x['end'] for x in v.values())
    if fid=='D06-F13':
        t=0;prev=None;end=[];hits=0
        for a,r in zip(p['arrivals'],p['rows']):
            h=r==prev;t=max(t,a)+(p['hit'] if h else p['miss']);prev=r;end.append(t);hits+=h
        return m['row_hits']==hits and math.isclose(m['finish'],t,rel_tol=1e-10) and np.allclose(o['end'],end,rtol=1e-10,atol=1e-12)
    if fid=='D08-F15':
        # Independent rectangle union area by compressed sweep, not tile sets.
        rs=p['regions'];xs=sorted({x for x,y,w,h in rs for x in (x,x+w)});area=0
        for x,X in zip(xs,xs[1:]):
            intervals=sorted((y,y+h) for a,y,w,h in rs if a<=x and X<=a+w)
            covered=0;end=-1
            for y,Y in intervals:
                covered+=max(0,Y-max(end,y));end=max(end,Y)
            area+=(X-x)*covered
        return m['tile_count']==area and m['legal']==(area==sum(w*h for x,y,w,h in rs))
    if fid=='D09-F02':
        v=o['locations'];s=p['sizes'];a=p['positive_seq'];b={x:i for i,x in enumerate(p['negative_seq'])};x={i:0. for i in a};y=x.copy()
        for i,u in enumerate(a):
            for w in a[i+1:]:
                if b[u]<b[w]:x[w]=max(x[w],x[u]+s[u][0])
        for i in range(len(a)-1,-1,-1):
            u=a[i]
            for w in a[:i]:
                if b[u]<b[w]:y[w]=max(y[w],y[u]+s[u][1])
        W=max(x[i]+s[i][0] for i in a);H=max(y[i]+s[i][1] for i in a)
        return all(np.allclose(v[i],[x[i],y[i]],rtol=1e-12) for i in a) and math.isclose(m['area'],W*H,rel_tol=1e-12)
    if fid=='D09-F17':
        occ=set();v=o['positions'];w=p['widths'];rows=p['rows'];sites=p['sites']
        for i in sorted(w,key=lambda k:(p['targets'][k][0],k)):
            x,r=v[i];target=p['targets'][i];best=min((abs(a-target[0])+abs(b-target[1]),b,a) for b in range(rows) for a in range(sites-w[i]+1) if all((b,j) not in occ for j in range(a,a+w[i])))
            if (r,x)!=best[1:]:return False
            occ.update((r,j) for j in range(x,x+w[i]))
        return m['placed']==len(w) and not m['overlap'] and len(occ)==m['used_sites']
    if fid=='D09-F13':
        B=p['bins'];a=np.asarray(p['positions']);g=np.zeros((B,B))
        for net in p['nets']:
            lo=a[net].min(0);hi=a[net].max(0);x,X=[min(B-1,int(v/(p['width']/B))) for v in (lo[0],hi[0])];y,Y=[min(B-1,int(v/(p['height']/B))) for v in (lo[1],hi[1])]
            g[y:Y+1,x:X+1]+=sum(hi-lo)/((X-x+1)*(Y-y+1))
        return np.allclose(g,o['demand'],rtol=1e-9,atol=1e-10) and math.isclose(g.sum(),m['total_demand'],rel_tol=1e-9,abs_tol=1e-10) and math.isclose(np.maximum(g-p['capacity'],0).sum(),m['overflow'],rel_tol=1e-9,abs_tol=1e-10)
    if fid=='D19-F11':
        X=np.asarray(p['features']);W=np.asarray(p['weights']);adj=[set() for _ in X]
        for i,j in p['edges_spec']:adj[i].add(j);adj[j].add(i)
        Y=np.maximum(0,np.asarray([X[i]+(X[list(a)].mean(0) if a else 0) for i,a in enumerate(adj)])@W)
        return np.allclose(Y,o['embedding'],rtol=1e-10,atol=1e-12) and math.isclose(Y[0,0],m['first_embedding'],rel_tol=1e-10,abs_tol=1e-12)
    if fid=='D20-F08':
        p0={t['id']:set(t['deps']) for t in p['tasks']};done=[]
        while p0:
            ready=sorted(i for i,d in p0.items() if d<=set(done))
            if not ready:return False
            done+=ready
            for i in ready:del p0[i]
        return o['plan']==done and m['tasks']==len(done) and m['complete'] and o['approval_required'] and not o['executed_external_effects']
    if fid=='D07-F08':
        z=o['cells'];s=p['span'];d=p['delay'];a=p['area'];n=p['stages'];dp={0:(0.,0.)}
        for j in range(1,n+1):
            q=[(dp[j-x][0]+d[i],dp[j-x][1]+a[i]) for i,x in enumerate(s) if j-x in dp]
            if q:dp[j]=min(q)
        return sum(s[i] for i in z)==n and math.isclose(sum(d[i] for i in z),m['delay'],rel_tol=1e-12) and math.isclose(sum(a[i] for i in z),m['area'],rel_tol=1e-12) and np.allclose(dp[n],[m['delay'],m['area']],rtol=1e-12)
    raise KeyError(fid)
def compare(fid: '_EDAAny',parameters: '_EDAAny'=None,*,include_output: 'bool'=True) -> 'dict[_EDAAny, _EDAAny]':
    model=MODELS[fid];p=model.parameters(parameters);fn,_,principle=D[fid];rows=[];outputs={}
    for name,f in [('core',model.solver),('upgrade',fn)]:
        try:
            t=[]
            for _ in range(3):
                start=time.perf_counter();o=clean(f(**p));t.append(time.perf_counter()-start)
            ok=bool(certify(fid,p,o));rows.append(dict(option=name,grade=100. if ok else 0.,error=0. if ok else 1.,eligible=ok,checks={'exact_independent_verification':ok},seconds=float(np.median(t))));outputs[name]=o
        except Exception as e:rows.append(dict(option=name,grade=None,eligible=False,failure=type(e).__name__,message=_eda_handled_error(e)[:160]))
    c,u=rows;better=u['eligible'] and (not c['eligible'] or u['seconds']*2<c['seconds']);pick='upgrade' if better else 'core' if c['eligible'] else None
    r=dict(family_id=fid,upgrade_id=fid+'-U039',principle=principle,comparison=rows,material_improvement=better,selected=pick,scope=model.scope)
    if include_output:r['output']=outputs.get(pick)
    return r
