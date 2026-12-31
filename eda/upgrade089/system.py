"""Typed automotive scheduling, safety and manufacturing checks.
Not production ECU software, standards certification, or live vehicle integration.
"""
from typing import Any as _EDAAny
import math,heapq
import numpy as np
from ..spec import require
def bind_ports(components: '_EDAAny',connections: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    p={}
    for comp in components:
        for port in comp['ports']:
            k=comp['id']+'.'+port['id'];require(k not in p and port['direction'] in ('in','out'),"Unique port");p[k]=port
    bound=set()
    for a,b in connections:
        require(a in p and b in p and p[a]['direction']=='out' and p[b]['direction']=='in' and p[a]['interface']==p[b]['interface'] and b not in bound,"Port mismatch");bound.add(b)
    return dict(unbound=sorted(k for k,v in p.items() if v['direction']=='in' and k not in bound),connections=connections)
def rte_schedule(runnables: '_EDAAny',events: '_EDAAny',duration: '_EDAAny') -> 'list[_EDAAny]':
    require(duration>0 and len(runnables)<=1000,"RTE schedule")
    r={x['id']:x for x in runnables};jobs=[]
    for item in events:
        key=item['runnable'];t=item['time'];require(key in r and 0<=t<=duration,"Event");jobs.append((t,r[key]['priority'],key))
    t=0.;result=[]
    for release,prio,key in sorted(jobs):
        start=max(t,release);end=start+r[key]['execution'];require(r[key]['execution']>=0 and r[key]['deadline']>=0,"Runnable")
        result.append(dict(runnable=key,release=release,start=start,end=end,miss=end>release+r[key]['deadline']));t=end
    return result
def uds_session(events: '_EDAAny',timeout: '_EDAAny') -> 'list[_EDAAny]':
    require(timeout>0,"Timeout")
    state='default';last=-math.inf;out=[]
    for e in events:
        t=e['time'];require(t>=last,"Nonmonotone diagnostic events")
        if t-last>timeout:state='default'
        service=e['service'];accepted=False
        if service=='session_default':state='default';accepted=True
        elif service=='session_extended':state='extended';accepted=True
        elif service=='tester_present':accepted=True
        elif service=='read_data':accepted=state in ('default','extended')
        elif service=='extended_read':accepted=state=='extended'
        out.append(dict(time=t,session=state,accepted=accepted));last=t
    return out
def service_discovery(offers: '_EDAAny',queries: '_EDAAny') -> 'list[_EDAAny]':
    result=[]
    for q in queries:
        matches=[o for o in offers if (o['service'],o['instance'],o['major'])==(q['service'],q['instance'],q['major']) and o['time']<=q['time']<o['time']+o['ttl']]
        result.append(dict(query=q,providers=sorted(set(o['provider'] for o in matches))))
    return result
def virtual_ecu(runnables: '_EDAAny',events: '_EDAAny',duration: '_EDAAny',initial: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    """Deterministic typed state update on RTE dispatch, no native ECU binary."""
    schedule=rte_schedule(runnables,events,duration);byid={x['id']:x for x in runnables};state=dict(initial);trace=[]
    for e in schedule:
        r=byid[e['runnable']];require(r['state'] in state and r['operation'] in ('add','multiply'),"Runnable operation")
        key=r['state'];state[key]=state[key]+r['value'] if r['operation']=='add' else state[key]*r['value'];trace.append(dict(event=e,state=dict(state)))
    return dict(final=state,trace=trace)
def hazard_register(hazards: '_EDAAny') -> 'list[_EDAAny]':
    out=[];ids=set()
    for h in hazards:
        require(h['id'] not in ids and all(h.get(k) for k in ['hazard','scenario','assumptions','mitigation']) and all(type(h[k]) is int and 0<=h[k]<=4 for k in ['severity','exposure','controllability']),"Hazard documentation")
        ids.add(h['id']);out.append(dict(h,review_priority=h['severity']*h['exposure']*h['controllability']))
    return out
def independence(components: '_EDAAny',dependencies: '_EDAAny',channels: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(len(components)==len(set(components)) and len(channels)>=2 and all(c in components for c in channels),"Dependency graph")
    g={x:set() for x in components}
    for a,b in dependencies:require(a in g and b in g,"Dependency");g[a].add(b)
    closures=[]
    for k in channels:
        seen={k};q=[k]
        for u in q:
            for v in g[u]-seen:seen.add(v);q.append(v)
        closures.append(seen)
    common=set().union(*(a&b for i,a in enumerate(closures) for b in closures[:i]))
    return dict(shared_dependencies=sorted(common),independent_in_graph=not common,scope="declared dependency graph only; not ASIL decomposition certification")
def safety_manual(operations: '_EDAAny',limitations: '_EDAAny',assumptions: '_EDAAny') -> '_EDAAny':
    require(len(operations)>0 and all(isinstance(s,str) and s.strip() for s in operations+limitations+assumptions) and len(limitations)>0,"Manual requires limits")
    return '# Research tool safety manual\n\nNot safety-certified.\n\n## Functions\n'+'\n'.join('- '+s for s in operations)+'\n\n## Limitations\n'+'\n'.join('- '+s for s in limitations)+'\n\n## Assumptions\n'+'\n'.join('- '+s for s in assumptions)
def packet_cosim(packets: '_EDAAny',links: '_EDAAny') -> 'list[_EDAAny]':
    """Discrete event serialized links; each path is explicitly supplied."""
    byid={l['id']:l for l in links};require(len(byid)==len(links),"Link identities");ready=dict.fromkeys(byid,0.);q=[];done=[]
    for i,p in enumerate(packets):
        require(p['time']>=0 and p['bytes']>0 and len(p['path'])>0 and all(x in byid for x in p['path']),"Packet")
        heapq.heappush(q,(p['time'],i,0))
    while q:
        time,i,j=heapq.heappop(q);p=packets[i];k=p['path'][j];l=byid[k];require(l['bps']>0 and l['delay']>=0,"Link")
        start=max(time,ready[k]);end=start+8*p['bytes']/l['bps'];ready[k]=end;arrival=end+l['delay']
        if j+1<len(p['path']):heapq.heappush(q,(arrival,i,j+1))
        else:done.append(dict(id=p['id'],arrival=arrival,latency=arrival-p['time']))
    return done
def thermal_relief(mask: '_EDAAny',center: '_EDAAny',radius: '_EDAAny',spoke_width: '_EDAAny',clearance: '_EDAAny') -> '_EDAAny':
    a=np.asarray(mask,bool).copy();require(a.ndim==2 and a.size<=1000000 and radius>0 and spoke_width>0 and clearance>0,"Relief grid")
    y,x=np.indices(a.shape);dy=y-center[0];dx=x-center[1];r=np.hypot(dx,dy);ring=(r>radius)&(r<=radius+clearance);spokes=(abs(dx)<=spoke_width/2)|(abs(dy)<=spoke_width/2)
    a[ring&~spokes]=False;a[r<=radius]=True;return a.astype(int)
