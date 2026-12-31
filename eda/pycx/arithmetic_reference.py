"""Independent bit-vector interpreter; does not call RTL emitter."""
from typing import Any as _EDAAny, Iterator as _EDAIterator
import ast, itertools, random
from .unified import inspect_source

def mask(width: '_EDAAny') -> '_EDAAny':return (1<<width)-1
def interpret(ir: '_EDAAny', inputs: '_EDAAny') -> '_EDAAny':
    def ev(node: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        op=node['op']
        if op=='input':
            t=ir['ports'][node['name']]; w=t['width']; raw=inputs[node['name']]&mask(w)
            return (raw-(1<<w) if t['signed'] and raw>>(w-1) else raw),w,t['signed']
        if op=='constant':
            v=node['value'];return v,max(1,v.bit_length()),False
        a,aw,sa=ev(node['args'][0]);b,bw,sb=ev(node['args'][1]);signed=sa and sb
        w=aw+bw if op=='mul' else max(aw,bw)+(1 if op in ('add','sub') else 0)
        if w>256:raise ValueError('width')
        # Unsigned/mixed operands are interpreted as bit patterns, matching RTL zero extension.
        if not signed:a&=mask(aw);b&=mask(bw)
        if op=='add':v=a+b
        elif op=='sub':v=a-b
        elif op=='mul':v=a*b
        elif op=='div':v=0 if b==0 else (abs(a)//abs(b))*(-1 if (a<0)!=(b<0) else 1)
        elif op=='and':v=a&b
        elif op=='or':v=a|b
        elif op=='xor':v=a^b
        else:raise ValueError(op)
        v&=mask(w)
        return (v-(1<<w) if signed and v>>(w-1) else v),w,signed
    v,w,sg=ev(ir['expression'])
    out=ir['output']; ow=out['width']
    # Only signed-to-signed widening sign-extends; unsigned destinations zero-extend bits.
    if ow>w and not (sg and out['signed']):v&=mask(w)
    return v&mask(ow)

def vectors(ir: '_EDAAny', count: 'int'=256, seed: 'int'=42) -> '_EDAIterator[_EDAAny]':
    ports=ir['ports']; rng=random.Random(seed)
    boundaries=[{k:x&mask(t['width']) for k,t in ports.items()} for x in (0,1,-1,2,127,128,255,256)]
    for row in boundaries:yield row
    for _ in range(count):yield {k:rng.getrandbits(t['width']) for k,t in ports.items()}
