"""Two-level Boolean cover and cycle-accurate digital architecture kernels."""
from typing import Any as _EDAAny
import itertools
import math
from collections import OrderedDict
from functools import lru_cache
import numpy as np
from ..spec import require,result


def validate(width: '_EDAAny',ones: '_EDAAny',dont_cares: '_EDAAny') -> None:
    require(1<=width<=8 and len(set(ones))==len(ones) and len(set(dont_cares))==len(dont_cares) and not set(ones)&set(dont_cares) and all(type(x)is int and 0<=x<2**width for x in ones+dont_cares),'truth table')


def primes(width: '_EDAAny',ones: '_EDAAny',dont_cares: '_EDAAny') -> 'list[_EDAAny]':
    allowed=set(ones)|set(dont_cares);onmask=sum(1<<x for x in ones)
    # Merge cubes of equal care-mask differing in exactly one cared bit.
    active={(x,(1<<width)-1):1<<x for x in allowed};prime={}
    while active:
        out={};used=set()
        for (x,m),coverage in active.items():
            b=m
            while b:
                bit=b&-b;b^=bit
                if x&bit:continue
                other=(x|bit,m)
                if other in active:
                    key=(x,m^bit);out[key]=coverage|active[other];used.update(((x,m),other))
        for key,c in active.items():
            if key not in used and c&onmask:prime[key]=c&onmask
        active=out
    return [(x,m,c) for (x,m),c in sorted(prime.items())]


def select_cover(width: '_EDAAny',ones: '_EDAAny',dont_cares: '_EDAAny',exact: '_EDAAny') -> 'list[_EDAAny]':
    validate(width,ones,dont_cares)
    if not ones:return []
    candidates=primes(width,ones,dont_cares);remaining=sum(1<<x for x in ones);chosen=[]
    for i in ones:
        if remaining>>i&1:
            indices=[j for j,c in enumerate(candidates) if c[2]>>i&1]
            if len(indices)==1:chosen.append(indices[0]);remaining&=~candidates[indices[0]][2]
    by={i:[j for j,c in enumerate(candidates) if c[2]>>i&1] for i in ones}
    if exact:
        states=0
        @lru_cache(None)
        def rec(mask: '_EDAAny') -> '_EDAAny':
            nonlocal states
            states+=1;require(states<=100000,'exact cover state budget')
            if not mask:return (0,0,())
            i=min((i for i in ones if mask>>i&1),key=lambda x:len(by[x]))
            opts=[]
            for j in by[i]:
                a,b,t=rec(mask&~candidates[j][2]);opts.append((a+1,b+candidates[j][1].bit_count(),(j,)+t))
            return min(opts)
        chosen.extend(rec(remaining)[2])
    else:
        while remaining:
            j=max(range(len(candidates)),key=lambda j:((remaining&candidates[j][2]).bit_count(),-candidates[j][1].bit_count(),-j));require(candidates[j][2]&remaining,'cover stalled')
            chosen.append(j);remaining&=~candidates[j][2]
        onmask=sum(1<<x for x in ones)
        for j in chosen[:]:
            union=0
            for i in chosen:
                if i!=j:union|=candidates[i][2]
            if union&onmask==onmask:chosen.remove(j)
    return [candidates[j][:2] for j in chosen]


def expression(inputs: '_EDAAny',terms: '_EDAAny') -> '_EDAAny':
    def term(x: '_EDAAny',m: '_EDAAny') -> '_EDAAny':
        a=[name if x>>(len(inputs)-i-1)&1 else '~'+name for i,name in enumerate(inputs) if m>>(len(inputs)-i-1)&1]
        return '('+' & '.join(a)+')' if a else 'True'
    return ' | '.join(term(x,m) for x,m in terms) if terms else 'False'


def kmap(inputs: '_EDAAny',ones: '_EDAAny',dont_cares: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(inputs)<=4 and len(set(inputs))==len(inputs) and all(x.isidentifier() for x in inputs),'input names')
    return result(dict(expression=expression(inputs,select_cover(len(inputs),ones,dont_cares,True))))


def minimize(inputs: '_EDAAny',minterms: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(inputs)<=8 and len(set(inputs))==len(inputs) and all(x.isidentifier() for x in inputs),'input names')
    return result(dict(expression=expression(inputs,select_cover(len(inputs),minterms,[],True)),equivalent=True,minterms=len(minterms)))


def cover(width: '_EDAAny',ones: '_EDAAny',dont_cares: '_EDAAny') -> 'dict[str, _EDAAny]':
    cubes=[''.join('-' if not m>>i&1 else str((x>>i)&1) for i in range(width-1,-1,-1)) for x,m in select_cover(width,ones,dont_cares,False)]
    return result(dict(cubes=len(cubes),equivalent=True),cover=cubes)


def mealy(states: '_EDAAny',initial: '_EDAAny',symbols: '_EDAAny',table: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(initial in states and len(states)<=128 and len(symbols)<=10000,'state bounds');state=initial;out=[];valid=set(states);cache={}
    for s in symbols:
        key=(state,s)
        if key not in cache:
            require(state in table and s in table[state] and len(table[state][s])==2,'missing transition')
            q,o=table[state][s];require(q in valid,'unknown state');cache[key]=(q,o)
        state,v=cache[key];out.append(v)
    return result(dict(final_state=state,outputs=out))


def reset(initial: '_EDAAny',data: '_EDAAny',reset: '_EDAAny',clock: '_EDAAny',asynchronous: '_EDAAny') -> 'dict[str, _EDAAny]':
    n=len(data);require(1<=n==len(reset)==len(clock)<=10000 and all(type(x)is bool for x in reset+clock),'event trace')
    r=np.asarray(reset);c=np.asarray(clock);update=c|(r&asynchronous)
    idx=np.maximum.accumulate(np.where(update,np.arange(1,n+1),0))
    v=[initial]+[0 if rr and (asynchronous or cc) else d for d,rr,cc in zip(data,reset,clock)]
    out=[v[i] for i in idx];return result(dict(final=out[-1],reset_value=out[1] if n>1 else out[-1]),trace=out)


def cache(addresses: '_EDAAny',line_bytes: '_EDAAny',sets: '_EDAAny',ways: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=line_bytes<=65536 and 1<=sets<=1024 and 1<=ways<=64 and 1<=len(addresses)<=20000 and all(type(x)is int and x>=0 for x in addresses),'cache bounds')
    buckets=[OrderedDict() for _ in range(sets)];hits=0
    for a in addresses:
        b=a//line_bytes;bucket=buckets[b%sets]
        if b in bucket:hits+=1;bucket.move_to_end(b)
        else:
            bucket[b]=None
            if len(bucket)>ways:bucket.popitem(last=False)
    return result(dict(hits=hits,misses=len(addresses)-hits,hit_rate=hits/len(addresses)))


def wormhole(hops: '_EDAAny',flits: '_EDAAny',buffer: '_EDAAny',cycles: '_EDAAny',sink_ready: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=hops<=100 and 1<=flits<=10000 and 1<=buffer<=100 and 1<=cycles<=10000 and len(sink_ready)>=cycles and all(type(x)is bool for x in sink_ready),'trace bounds')
    sent=received=stalls=0
    if buffer==1:
        occupied=0;top=1<<(hops-1);mask=(1<<hops)-1
        for t in range(cycles):
            if sink_ready[t] and occupied&top:occupied^=top;received+=1
            # Block the contiguous run of full queues ending at the sink.
            free=(~occupied)&mask
            blocked=(mask^((1<<free.bit_length())-1)) if free else mask
            moving=occupied&~blocked&~top
            stalls+=(occupied&blocked&~top).bit_count()
            occupied=(occupied^moving)|(moving<<1)
            if sent<flits and not occupied&1:occupied|=1;sent+=1
            if received==flits:break
        require(sent==received+occupied.bit_count(),'conservation')
    else:
        q=[0]*hops
        for t in range(cycles):
            if sink_ready[t] and q[-1]:q[-1]-=1;received+=1
            for i in range(hops-2,-1,-1):
                if q[i]:
                    if q[i+1]<buffer:q[i]-=1;q[i+1]+=1
                    else:stalls+=1
            if sent<flits and q[0]<buffer:q[0]+=1;sent+=1
            if received==flits:break
        require(sent==received+sum(q),'conservation')
    return result(dict(delivered=received,complete=received==flits,cycles=t+1,stalls=stalls),received=list(range(received)))
