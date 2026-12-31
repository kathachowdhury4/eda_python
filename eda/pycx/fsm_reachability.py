"""Enumerate reachable states for tiny FSMs with bounded input space."""
from typing import Any as _EDAAny
import itertools, pathlib, argparse, json
from .sequential import parse,step

def explore(src: '_EDAAny', limit: 'int'=256) -> 'dict[str, _EDAAny]':
    f,ports,width=parse(src)
    if f.decorator_list[0].id!='fsm':raise ValueError('not FSM')
    total=sum(ports.values())
    if total>8 or width>8:raise ValueError('exhaustive analysis limited to <=8 input bits and <=8 state bits')
    values=[range(1<<w) for w in ports.values()]
    states={0};edges=[]
    while True:
        found=set(states)
        for state in sorted(states):
            for tup in itertools.product(*values):
                inputs=dict(zip(ports,tup));n=step(src,state,inputs);found.add(n)
                if len(edges)<limit:edges.append({'from':state,'to':n,'inputs':inputs})
        if found==states:break
        states=found
    return {'reachable_states':sorted(states),'reachable_count':len(states),'total_encoded_states':1<<width,'sample_edges':edges,'proof_scope':'exhaustive only for restricted transition interpreter and input space'}
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('source',type=pathlib.Path);a.add_argument('-o',type=pathlib.Path,default=pathlib.Path('reachability.json'));v=a.parse_args();v.o.write_text(json.dumps(explore(v.source.read_text()),indent=2)+'\n')
