"""Batched deterministic genetic solver replay. Every input is freshly evolved.
A batch shares the random draws only when seed, shape and generation count
match, which is exactly the seeded per-input stream. Each output must reproduce
the original solver digest and pass an independently implemented tournament
reference, otherwise the original per-input replay is used.
"""
from typing import Any as _EDAAny
from eda.architecture import handled_error as _eda_handled_error
from eda.observability import instrument as _eda_instrument
import argparse,collections,gzip,hashlib,json
from pathlib import Path
import numpy as np
from ..spec import require,result
from ..catalog import hash_value
from ..family_grid import configuration
from ..upgrade087.replay import source,replay_one,store,aggregate,read_chunk

from ..upgrade052.reference import close

FID='D19-F21'
def key(p: '_EDAAny') -> 'tuple[_EDAAny, ...]':return p['population'],p['generations'],p['seed'],len(p['target'])
def batch(params: '_EDAAny') -> 'list[_EDAAny]':
    n,g,seed,d=key(params[0]);require(all(key(p)==(n,g,seed,d) for p in params),"Shared deterministic stream")
    b=np.array([p['bound'] for p in params],float);t=np.array([p['target'] for p in params],float)/b[:,None];B=len(t)
    require(6<=n<=300 and 1<=g<=500 and 1<=d<=20 and np.all(b>0) and np.all(abs(t)<=1) and 0<=seed<2**32,"GA batch domain")
    rng=np.random.default_rng(seed);P=np.repeat(rng.uniform(-1,1,(n,d))[None],B,axis=0);ix=np.arange(B)[:,None]
    hist=[];div=[]
    phys=lambda f:np.asarray(f.astype(np.longdouble)*b.astype(np.longdouble)**2,float)
    for k in range(g):
        f=np.sum((P-t[:,None,:])**2,axis=-1);order=np.argsort(f,axis=1,kind='stable');hist.append(phys(f[np.arange(B),order[:,0]]));div.append(np.mean(np.std(P,axis=1),axis=1))
        tours=rng.integers(n,size=(n-2,2,3));picks=np.take_along_axis(np.broadcast_to(tours,(B,)+tours.shape),np.argmin(f[:,tours],axis=3)[...,None],axis=3)[...,0]
        a=P[ix,picks[:,:,0]];z=P[ix,picks[:,:,1]];w=rng.random((n-2,d));noise=rng.normal(0,max(.002,.1*(1-k/g)),(n-2,d))
        P=np.concatenate([P[ix,order[:,:2]],np.clip(w*a+(1-w)*z+noise,-1,1)],axis=1)
    f=np.sum((P-t[:,None,:])**2,axis=-1);j=np.argmin(f,axis=1);best=P[np.arange(B),j];val=f[np.arange(B),j];v=phys(val);hist.append(v)
    return [result(dict(best_objective=v[i],near_optimum=bool(v[i]<.01)),series=dict(generation=list(range(g+1)),best_objective=[h[i] for h in hist]),best=best[i]*b[i],normalized_optimality_gap=val[i],objective_lower_bound=0.,population_diversity=[x[i] for x in div],evaluations=n*(g+1)) for i in range(B)]

def reference(params: '_EDAAny',outputs: '_EDAAny') -> 'list[_EDAAny]':
    """Independent tournament selection: pairwise compare the three candidates
    with stable ties, explicit clipping by minimum/maximum and elitist copy."""
    n,g,seed,d=key(params[0]);b=np.array([p['bound'] for p in params]);target=np.array([p['target'] for p in params])/b[:,None];B=len(params)
    rng=np.random.default_rng(seed);X=np.tile(rng.uniform(-1,1,(n,d)),(B,1,1));ib=np.arange(B)[:,None]
    def score(x: '_EDAAny') -> '_EDAAny':
        delta=x-target[:,None,:];return np.sum(delta*delta,axis=-1)
    def physical(f: '_EDAAny') -> '_EDAAny':return np.asarray(f.astype(np.longdouble)*b.astype(np.longdouble)**2,float)
    histories=[]
    for k in range(g):
        f=score(X);order=np.argsort(f,axis=1,kind='stable');histories.append(physical(f[np.arange(B),order[:,0]]))
        tours=rng.integers(n,size=(n-2,2,3));w=rng.random((n-2,d));noise=rng.normal(0,max(.002,.1*(1-k/g)),(n-2,d))
        winners=[]
        for parent in (0,1):
            a,c,z=(tours[:,parent,j] for j in range(3))
            q=np.where(f[:,c]<f[:,a],c,a);q=np.where(f[:,z]<f[ib,q],z,q)
            winners.append(X[ib,q])
        y=w*winners[0]+(1-w)*winners[1]+noise
        X=np.concatenate([X[ib,order[:,:2]],np.maximum(-1,np.minimum(1,y))],axis=1)
    f=score(X);ix=np.argmin(f,axis=1);best=X[np.arange(B),ix];val=f[np.arange(B),ix];v=physical(val);histories.append(v)
    return [bool(close(o['best'],best[i]*b[i]) and close(o['series']['best_objective'],[h[i] for h in histories]) and close(o['metrics']['best_objective'],v[i]) and o['metrics']['near_optimum']==bool(v[i]<.01) and close(o['normalized_optimality_gap'],val[i]) and o['objective_lower_bound']==0 and o['evaluations']==n*(g+1)) for i,o in enumerate(outputs)]

@_eda_instrument("upgrade091.ga_batch.execute")
def execute(root: '_EDAAny',pairs: '_EDAAny',batch_size: 'int'=96) -> '_EDAAny':
    require(1<=batch_size<=256,"Batch budget")
    mask=bytearray(10001)
    for records,summary in pairs:
        p=Path(records);m=json.loads(Path(summary).read_text());require(hashlib.sha256(p.read_bytes()).hexdigest()==m['fresh_records_sha256'],"Prior archive digest")
        n=0
        with gzip.open(p,'rb') as f:
            for line in f:
                if b'"family":"D19-F21"' not in line:continue
                r=json.loads(line);require(r['family']==FID and 1<=r['slot']<=10000 and not mask[r['slot']] and r['status']=='passed' and r['grade']>=95,"Prior family allocation");mask[r['slot']]=1;n+=1
        require(n==m['families'].get(FID,{}).get('attempted',0),"Prior family count")
    old=source(FID,52);folder=Path(root)/FID;folder.mkdir(parents=True,exist_ok=True)
    done=bytearray(mask)
    for p in folder.glob('*.json'):
        _,records=read_chunk(p)
        for r in records:require(not done[r['slot']],"Existing slot overlap");done[r['slot']]=1
    entries=collections.defaultdict(list)
    for slot,(v,row) in sorted(old.items()):
        if done[slot]:continue
        cfg=configuration(FID,slot);p=cfg['parameters'];require(v==52 and cfg['id']==row['id'] and hash_value(p)==row['input_hash'],"Canonical batch input")
        entries[key(p)].append((slot,row,p))
    print(json.dumps(dict(stage='batch_plan',remaining=sum(map(len,entries.values())),groups=len(entries))),flush=True)
    rows=[];accelerated=0;fallback=0
    for group in entries.values():
        for i in range(0,len(group),batch_size):
            block=group[i:i+batch_size];params=[x[2] for x in block]
            try:outputs=batch(params);checks=reference(params,outputs)
            except Exception as _eda_exc:_eda_handled_error(_eda_exc);outputs=[None]*len(block);checks=[False]*len(block)
            for (slot,oldrow,p),o,ok in zip(block,outputs,checks):
                digest=hash_value(o) if o is not None else None
                if ok and digest==oldrow['solver_output_sha256']:
                    row=dict(slot=slot,id=oldrow['id'],input_hash=oldrow['input_hash'],version=52,grade=100.,status='passed',output_sha256=digest,digest_match=True);accelerated+=1
                else:row=replay_one(FID,slot,52,oldrow);fallback+=1
                rows.append(row)
            if len(rows)%1000<batch_size:print(json.dumps(dict(completed=len(rows),accelerated=accelerated,fallback=fallback)),flush=True)
    rows.sort(key=lambda r:r['slot'])
    # Sorted, nonoverlapping canonical slot records for existing archive format.
    for i in range(0,len(rows),250):store(folder,rows[i:i+250])
    out=aggregate(root);out.update(accelerated=accelerated,fallback=fallback);print(json.dumps({k:v for k,v in out.items() if k!='families'}),flush=True)
    return out
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root');p.add_argument('--prior',nargs=2,action='append',required=True);p.add_argument('--batch-size',type=int,default=96);a=p.parse_args();execute(a.root,a.prior,a.batch_size)
