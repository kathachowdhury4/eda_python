"""Bounded independent-chunk worker pool for the remaining extension catalogue.

Reserve distinct input identities before execution across all in-flight jobs.
The coordinator alone commits rows after the original campaign audit; duplicate
candidates are deferred for the existing audited repair path, never counted.
"""
import collections,concurrent.futures,json,sys,time
from campaign017 import OUT,R,PREV,candidates,prior,read_commit,commit
from eda.family_grid import configuration,validate
CHUNK=200

def reserve(fid, pending, reserved, limit=CHUNK):
    """Return next unique candidate list plus deferred duplicate slots."""
    jobs=[];deferred=[]
    while pending and len(jobs)<limit:
        slot=pending.popleft();cfg=configuration(fid,slot);h=cfg["input_hash"]
        if h in reserved:deferred.append(slot);continue
        reserved.add(h);jobs.append((slot,h))
    return jobs,deferred

def execute(job):
    fid,items,deadline=job;rows=[]
    for slot,h in items:
        if time.monotonic()>=deadline:break
        aid=f"EDA4-{fid}-{slot:05d}"
        try:
            x=validate(fid,slot)
            if x.get("passed") is True:
                if x["id"]!=aid or x["input_hash"]!=h or not x["checks"] or not all(q["passed"] is True for q in x["checks"].values()):
                    raise ValueError("invalid worker evidence")
                if x["grade"] is not None and not 95<=x["grade"]<=100:raise ValueError("below 95")
        except Exception as e:x={"id":aid,"family_id":fid,"passed":False,"error":f"{type(e).__name__}: {str(e)[:300]}"}
        rows.append(x)
    return fid,rows

def main():
    seconds=float(sys.argv[1]);workers=int(sys.argv[2]);deadline=time.monotonic()+seconds
    assert 1<=workers<=16 and seconds>0
    OUT.mkdir(exist_ok=True);states={};cost={}
    for per,fid,n in candidates():
        folder=OUT/fid
        prev=PREV/(fid+".json")
        if prev.exists():n-=json.loads(prev.read_text())["counts"]["checked"]
        n-=sum(json.loads(p.read_text())["counts"]["checked"] for p in folder.glob("[0-9]*/manifest.json"))
        if n<=0:continue
        folder.mkdir(exist_ok=True)
        seen,slots=prior(fid);seq=0
        for p in sorted(folder.glob("[0-9]*")):
            assert p.name==f"{seq:05d}";read_commit(p,fid,seen,slots);seq+=1
        pending=collections.deque(s for s in range(201,10001) if s not in slots)
        if pending:
            states[fid]=dict(seen=seen,slots=slots,reserved=set(seen),pending=pending,folder=folder,seq=seq,deferred=[])
            cost[fid]=per
    def dispatch(pool,active):
        eligible=[fid for fid,s in states.items() if s["pending"]]
        while eligible and time.monotonic()<deadline:
            # Longest remaining estimated work first, balanced at chunk granularity.
            fid=max(eligible,key=lambda f:len(states[f]["pending"])*cost[f]);s=states[fid]
            items,dups=reserve(fid,s["pending"],s["reserved"]);s["deferred"].extend(dups)
            if items:
                future=pool.submit(execute,(fid,items,deadline));active[future]=(fid,items);return True
            eligible=[f for f,s in states.items() if s["pending"]]
        return False
    with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as pool:
        active={}
        for _ in range(workers):
            if not dispatch(pool,active):break
        while active:
            done,_=concurrent.futures.wait(active,return_when=concurrent.futures.FIRST_COMPLETED)
            for future in done:
                fid,items=active.pop(future);got,rows=future.result();assert got==fid
                s=states[fid]
                if rows:
                    # Atomic serial commit; auditor rechecks exact canonical hashes and grades.
                    commit(fid,s["folder"],s["seq"],rows,{},set(s["seen"]),set(s["slots"]))
                    # commit() already audits rows using copy sets. Advance the
                    # authoritative sets only after successful atomic rename.
                    for row in rows:
                        s["slots"].add(int(row["id"].rsplit("-",1)[1]))
                        if row.get("passed") is True:s["seen"].add(row["input_hash"])
                    s["seq"]+=1
                dispatch(pool,active)
    print("DEFERRED_DUPLICATES",json.dumps({f:s["deferred"] for f,s in states.items() if s["deferred"]}),flush=True)
if __name__=="__main__":main()
