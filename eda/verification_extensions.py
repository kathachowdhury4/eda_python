"""Restricted digital simulation and verification kernels; no arbitrary HDL eval."""
from typing import Any as _EDAAny
import heapq,itertools
from collections import deque
from .spec import alternate_model as model,result,require
from .digital import order

def logic(op: '_EDAAny',args: '_EDAAny') -> '_EDAAny':
    require(all(type(a) is str and a in ('0','1','X','Z') for a in args),'Four-state bit required');a=[v if v in ('0','1') else 'X' for v in args]
    require(op in ('NOT','BUF','AND','OR','XOR','NAND','NOR') and (len(a)==1 if op in ('NOT','BUF') else 2<=len(a)<=16),'Operator arity')
    if op=='BUF':return a[0]
    if op=='NOT':return {'0':'1','1':'0','X':'X'}[a[0]]
    if op in ('AND','NAND'):v='0' if '0' in a else '1' if 'X' not in a else 'X'
    elif op in ('OR','NOR'):v='1' if '1' in a else '0' if 'X' not in a else 'X'
    else:v='X' if 'X' in a else str(sum(v=='1' for v in a)%2)
    return logic('NOT',[v]) if op in ('NAND','NOR') else v

@model('D05-F10','Four-valued logic','Scalar gate truth tables with Z converted to unknown on gate inputs; no bus strength resolution','logic',dict(op='AND',args=['0','X']),dict(value='0'))
def four(op: 'str',args: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':return result(dict(value=logic(op,args)))

EVENT_NET=dict(inputs=['a','b'],gates=[dict(id='y',op='AND',args=['a','b'])],outputs=['y'])
@model('D16-F01','Event-driven gate simulation','Acyclic scalar gates, integer time ticks, transport delays, batched simultaneous changes; deterministic four-state output trace','ticks',dict(net=EVENT_NET,delays={'y':2},events=[dict(time=0,signal='a',value='1'),dict(time=0,signal='b',value='1'),dict(time=3,signal='a',value='0')]),dict(final_output='0',first_known_time=2,last_event_time=5))
def eventsim(net: '_EDAAny',delays: 'dict[str, _EDAAny]',events: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    gates=order(net);require(len(gates)<=250 and len(events)<=1000 and set(delays)=={g['id'] for g in gates} and all(type(d) is int and 1<=d<=10000 for d in delays.values()),'Gate/delay budget');require(net['outputs'],'At least one output');fanout={s:[] for s in net['inputs']+[g['id'] for g in gates]};byid={g['id']:g for g in gates}
    for g in gates:
        for a in g['args']:fanout[a].append(g['id'])
    values={s:'X' for s in fanout};q=[];serial=itertools.count();seen=set();traces={s:[] for s in net['outputs']};processed=0
    for e in events:
        require(isinstance(e,dict) and set(e)=={'time','signal','value'} and type(e['time']) is int and 0<=e['time']<=1_000_000 and e['signal'] in net['inputs'] and e['value'] in ('0','1','X','Z'),'Invalid input event');key=(e['time'],e['signal']);require(key not in seen,'Ambiguous simultaneous input writes');seen.add(key);heapq.heappush(q,(e['time'],next(serial),e['signal'],e['value']))
    while q:
        now=q[0][0];changed=set();batch={}
        while q and q[0][0]==now:
            _,_,s,v=heapq.heappop(q);batch[s]=v;processed+=1;require(processed<=100000,'Event budget exceeded')
        for s,v in batch.items():
            if values[s]!=v:
                values[s]=v;changed.update(fanout[s]);
                if s in traces:traces[s].append([now,v])
        for s in sorted(changed):
            g=byid[s];v=logic(g['op'],[values[a] for a in g['args']]);heapq.heappush(q,(now+delays[s],next(serial),s,v))
    first=traces[net['outputs'][0]];known=[t for t,v in first if v in ('0','1')];return result(dict(final_output=values[net['outputs'][0]],first_known_time=known[0] if known else None,last_event_time=first[-1][0] if first else None,events_processed=processed),waveforms=traces)

FSM=dict(transitions={'idle':{'0':'idle','1':'busy'},'busy':{'0':'idle','1':'busy'}},outputs={'idle':{'0':'0','1':'1'},'busy':{'0':'1','1':'0'}},initial='idle',inputs=['1','1','0'])
def fsm_check(transitions: '_EDAAny',initial: '_EDAAny',inputs: '_EDAAny') -> None:
    require(1<=len(transitions)<=100 and initial in transitions and len(inputs)<=10000,'FSM state/input budget');alphabet=set(transitions[initial]);require(1<=len(alphabet)<=32 and all(isinstance(row,dict) and set(row)==alphabet and all(v in transitions for v in row.values()) for row in transitions.values()) and all(i in alphabet for i in inputs),'Incomplete or invalid FSM')
@model('D05-F13','Mealy machine','Finite explicit total transition and state/input output table','logic',FSM,dict(final_state='idle',output_trace='101'))
def mealy(transitions: '_EDAAny',outputs: '_EDAAny',initial: '_EDAAny',inputs: '_EDAAny') -> 'dict[str, _EDAAny]':
    fsm_check(transitions,initial,inputs);require(set(outputs)==set(transitions) and all(set(outputs[s])==set(transitions[s]) and all(v in ('0','1') for v in outputs[s].values()) for s in transitions),'Invalid Mealy outputs');s=initial;y=[];states=[s]
    for x in inputs:y.append(outputs[s][x]);s=transitions[s][x];states.append(s)
    return result(dict(final_state=s,output_trace=''.join(y)),states=states)

@model('D05-F14','Moore machine','Finite explicit total transition table with output sampled after each transition','logic',dict(transitions=FSM['transitions'],outputs={'idle':'0','busy':'1'},initial='idle',inputs=['1','1','0']),dict(final_state='idle',output_trace='110'))
def moore(transitions: '_EDAAny',outputs: 'dict[str, _EDAAny]',initial: 'str',inputs: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    fsm_check(transitions,initial,inputs);require(set(outputs)==set(transitions) and all(v in ('0','1') for v in outputs.values()),'Invalid Moore outputs');s=initial;y=[];states=[s]
    for x in inputs:s=transitions[s][x];states.append(s);y.append(outputs[s])
    return result(dict(final_state=s,output_trace=''.join(y)),states=states)

@model('D16-F05','Bounded response assertion monitor','For every true request sample, acknowledgement at same sample or within bound; incomplete suffix reported pending, never passed silently','ticks',dict(request=[0,1,0,0,1],ack=[0,0,1,0,0],bound=2),dict(violations=0,pending=1,passed=False))
def assertions(request: 'list[_EDAAny]',ack: 'list[_EDAAny]',bound: 'int') -> 'dict[str, _EDAAny]':
    require(len(request)==len(ack) and 1<=len(request)<=10000 and 0<=bound<=1000 and all(type(x) is int and x in (0,1) for x in request+ack),'Binary trace and bound required');bad=[];pending=[]
    for i,x in enumerate(request):
        if not x:continue
        if any(ack[i:min(i+bound+1,len(ack))]):continue
        (bad if i+bound<len(ack) else pending).append(i)
    return result(dict(violations=len(bad),pending=len(pending),passed=not bad and not pending),failed_samples=bad,pending_samples=pending)

@model('D16-F08','Finite-state inductive invariant check','Explicit state graph; verifies initial membership and one-step closure of supplied safe invariant set; not symbolic SMT','logic',dict(transitions=FSM['transitions'],initial='idle',invariant=['idle','busy']),dict(inductive=True))
def invariant(transitions: '_EDAAny',initial: 'str',invariant: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    fsm_check(transitions,initial,[]);safe=set(invariant);require(safe<=set(transitions),'Unknown invariant state');bad=[]
    for s in sorted(safe):
        for inp,v in transitions[s].items():
            if v not in safe:bad.append([s,inp,v])
    return result(dict(inductive=initial in safe and not bad,initial_invariant=initial in safe,closure_violations=len(bad)),counterexamples=bad)

@model('D09-F17','Tetris row legalization','Single-height integer cells; greedy sorted placement on a single row, preserving order, no macros or multilevel rows','sites',dict(cells=[dict(id='a',x=0,width=3),dict(id='b',x=1,width=2),dict(id='c',x=6,width=2)],row_width=10),dict(overlaps=0,total_displacement=2))
def legalize(cells: 'list[_EDAAny]',row_width: 'int') -> 'dict[str, _EDAAny]':
    require(1<=len(cells)<=1000 and 1<=row_width<=1000000 and all(isinstance(c,dict) and set(c)=={'id','x','width'} and isinstance(c['id'],str) and type(c['x']) is int and type(c['width']) is int and c['width']>0 for c in cells) and len({c['id'] for c in cells})==len(cells),'Cell schema');require(sum(c['width'] for c in cells)<=row_width,'Row capacity exceeded');ordered=sorted(cells,key=lambda c:(c['x'],c['id']));remain=sum(c['width'] for c in ordered);edge=0;placed=[];disp=0
    for c in ordered:
        x=max(edge,min(c['x'],row_width-remain));remain-=c['width'];edge=x+c['width'];disp+=abs(x-c['x']);placed.append(dict(c,x=x))
    return result(dict(overlaps=0,total_displacement=disp),placement=placed)
