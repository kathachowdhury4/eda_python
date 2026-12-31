"""Vehicle communication and safety evidence primitives, not ECU access or certification."""
from typing import Any as _EDAAny
import math
from ..spec import require
def canfd_duration(payload_bytes: 'int',nominal_bps: '_EDAAny',data_bps: '_EDAAny',nominal_bits: '_EDAAny',data_overhead_bits: '_EDAAny',stuffing_factor: 'float'=1.2) -> 'dict[_EDAAny, _EDAAny]':
    """Explicit frame field lengths from caller, conservative bit-stuff approximation."""
    require(type(payload_bytes) is int and 0<=payload_bytes<=64 and nominal_bps>0 and data_bps>=nominal_bps and nominal_bits>0 and data_overhead_bits>=0 and 1<=stuffing_factor<=1.25,"CAN-FD duration")
    a=math.ceil(nominal_bits*stuffing_factor);b=math.ceil((8*payload_bytes+data_overhead_bits)*stuffing_factor)
    return dict(nominal_bits=a,data_bits=b,duration_s=a/nominal_bps+b/data_bps,scope="bit-count budget, not bit-exact ISO CAN-FD controller")
def lin_schedule(slots: '_EDAAny',cycles: 'int',jitter: '_EDAAny') -> 'list[_EDAAny]':
    require(type(cycles) is int and 1<=cycles<=10000 and len(slots)>0 and len(slots)*cycles<=1000000 and len(jitter)==len(slots),"LIN schedule")
    t=0.;out=[]
    for c in range(cycles):
        for i,(name,period) in enumerate(slots):
            require(period>0 and abs(jitter[i])<period,"LIN slot")
            out.append(dict(cycle=c,slot=name,scheduled=t,actual=t+jitter[i]));t+=period
    require(all(a['actual']<=b['actual'] for a,b in zip(out,out[1:])),"Jitter reordered slots")
    return out
def transport_segments(payload: 'list[_EDAAny]',chunk: 'int'=7) -> 'dict[_EDAAny, _EDAAny]':
    """Ordered bounded packet fragment/reassembly, J1939-style 7-byte data."""
    require(type(payload) is list and 1<=len(payload)<=1785 and type(chunk) is int and 1<=chunk<=7 and all(type(x) is int and 0<=x<=255 for x in payload),"Transport bytes")
    frames=[[i+1,*payload[j:j+chunk]] for i,j in enumerate(range(0,len(payload),chunk))]
    require(len(frames)<=255,"Sequence byte overflow")
    return dict(frames=frames,reassembled=[x for frame in frames for x in frame[1:]],scope="ordered transport fragment budget; no full J1939 session protocol")
def static_bus_schedule(cycle: '_EDAAny',slots: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(cycle>0 and len(slots)<=100000,"Static schedule")
    out=[];end=0.
    for name,start,duration in sorted(slots,key=lambda x:x[1]):
        require(start>=end and duration>0 and start+duration<=cycle,"Slot collision or cycle overflow");end=start+duration;out.append(dict(name=name,start=start,end=end))
    return dict(slots=out,utilization=sum(x['end']-x['start'] for x in out)/cycle)
def packet_fault_replay(packets: '_EDAAny',faults: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    """Deterministic offline network fault replay of caller-supplied packets."""
    require(len(packets)<=100000 and len({p['id'] for p in packets})==len(packets),"Packet identity")
    lookup={p['id']:dict(p) for p in packets};drops=set()
    for f in faults:
        p=f['id'];require(p in lookup and f['kind'] in ('drop','delay','duplicate'),"Known replay fault")
        if f['kind']=='drop':drops.add(p)
        elif f['kind']=='delay':require(f['seconds']>=0,"Replay delay");lookup[p]['time']+=f['seconds']
        else:require(f['seconds']>=0,"Duplicate delay");new=p+'__duplicate';require(new not in lookup,"Duplicate ID collision");lookup[new]=dict(lookup[p],id=new,time=lookup[p]['time']+f['seconds'])
    return dict(packets=sorted((v for k,v in lookup.items() if k not in drops),key=lambda x:(x['time'],x['id'])),dropped=sorted(drops))
def safety_trace(requirements: '_EDAAny',tests: '_EDAAny',links: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    r={x['id']:x for x in requirements};t={x['id']:x for x in tests};require(len(r)==len(requirements) and len(t)==len(tests) and all(r) and all(t),"Unique safety trace IDs")
    coverage={k:[] for k in r}
    for a,b in links:require(a in r and b in t,"Trace endpoint");coverage[a].append(b)
    return dict(unlinked=sorted(k for k,v in coverage.items() if not v),failed=sorted(k for k,v in coverage.items() if v and not all(t[x]['passed'] for x in v)),coverage=coverage,scope="traceability evidence, not functional safety assessment")
def fmea(items: '_EDAAny') -> '_EDAAny':
    require(len(items)<=100000 and len({r['id'] for r in items})==len(items),"FMEA identity");out=[]
    for r in items:
        require(r['effect'] and r['failure_mode'] and r['component'] and all(type(r[k]) is int and 1<=r[k]<=10 for k in ('severity','occurrence','detection')),"FMEA rating")
        out.append(dict(r,rpn=r['severity']*r['occurrence']*r['detection']))
    return sorted(out,key=lambda x:(-x['rpn'],x['id']))
def memory_isolation(regions: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    """Check declared address intervals for unintended overlap across partitions."""
    require(len(regions)<=100000,"Partition budget");r=sorted(regions,key=lambda x:x['start']);viol=[]
    for i,a in enumerate(r):
        require(type(a['start']) is int and type(a['size']) is int and a['start']>=0 and a['size']>0,"Address region")
        for b in r[i+1:]:
            if b['start']>=a['start']+a['size']:break
            if a['partition']!=b['partition'] and not(a.get('shared',False) and b.get('shared',False)):viol.append([a['name'],b['name']])
    return dict(violations=viol,pass_check=not viol)
