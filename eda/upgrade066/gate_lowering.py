"""Bit-level synthesis to the existing EDA D05 combinational JSON netlist.
No arbitrary HDL execution, toolchain signoff or physical mapping.
"""
from typing import Any as _EDAAny
from itertools import product
import hashlib,json
from ..digital import eval_net
from .netlist import order,packed_evaluate,MAX_INPUT_BITS,MAX_GATES,MAX_OUTPUT_BITS
from ..errors import UnsupportedError,ValidationError
from ..pycx.ir_bridge import validate
from ..pycx.arithmetic_reference import interpret
from ..pycx.sequential import step as single_step
from ..pycx.multireg import step as multi_step


def need(ok: '_EDAAny',msg: '_EDAAny') -> None:
    if not ok:raise UnsupportedError(msg)

class Builder:
    def __init__(self: 'Builder',types: '_EDAAny') -> None:
        self.types=types
        self.inputs=[f'i{k}_{bit}' for k,(name,t) in enumerate(types.items()) for bit in range(t['width'])]
        need(1<=len(self.inputs)<=MAX_INPUT_BITS,'Gate proof requires 1..16 total input/state/reset bits')
        self.words={}
        pos=0
        for n,t in types.items():
            self.words[n]=self.inputs[pos:pos+t['width']];pos+=t['width']
        self.gates=[];self.memo={};self.zero=self.gate('XOR',self.inputs[0],self.inputs[0]);self.one=self.gate('NOT',self.zero)
    def gate(self: 'Builder',op: '_EDAAny',*args: '_EDAAny') -> '_EDAAny':
        if op in ('AND','OR','XOR'):args=tuple(sorted(args))
        if len(args)==2 and args[0]==args[1]:
            if op in ('AND','OR'):return args[0]
        key=(op,args)
        if key in self.memo:return self.memo[key]
        need(len(self.gates)<MAX_GATES,'Bounded gate network exceeds 512 gates')
        name=f'g{len(self.gates)}';self.gates.append({'id':name,'op':op,'args':list(args)});self.memo[key]=name
        return name
    def const(self: 'Builder',value: '_EDAAny',width: '_EDAAny') -> 'list[_EDAAny]':return [self.one if value>>i&1 else self.zero for i in range(width)]
    def resize(self: 'Builder',bits: '_EDAAny',width: '_EDAAny',signed: 'bool'=False) -> '_EDAAny':
        return (bits+[bits[-1] if signed else self.zero]*max(0,width-len(bits)))[:width]
    def add(self: 'Builder',a: '_EDAAny',b: '_EDAAny',carry: '_EDAAny'=None) -> 'list[_EDAAny]':
        carry=self.zero if carry is None else carry;out=[]
        for x,y in zip(a,b):
            t=self.gate('XOR',x,y);out.append(self.gate('XOR',t,carry))
            carry=self.gate('OR',self.gate('AND',x,y),self.gate('AND',t,carry))
        return out
    def not_word(self: 'Builder',a: '_EDAAny') -> 'list[_EDAAny]':return [self.gate('NOT',x) for x in a]
    def reduce_or(self: 'Builder',a: '_EDAAny') -> '_EDAAny':
        q=self.zero
        for x in a:q=self.gate('OR',q,x)
        return q
    def mux(self: 'Builder',sel: '_EDAAny',a: '_EDAAny',b: '_EDAAny') -> 'list[_EDAAny]':
        n=self.gate('NOT',sel)
        return [self.gate('OR',self.gate('AND',sel,x),self.gate('AND',n,y)) for x,y in zip(a,b)]
    def multiply(self: 'Builder',a: '_EDAAny',b: '_EDAAny') -> '_EDAAny':
        w=len(a);q=self.const(0,w)
        for j,y in enumerate(b):
            if j>=w:break
            row=[self.zero]*j+[self.gate('AND',x,y) for x in a[:w-j]]
            q=self.add(q,row)
        return q
    def negate(self: 'Builder',a: '_EDAAny') -> '_EDAAny':
        return self.add(self.not_word(a),self.const(0,len(a)),self.one)
    def sub_with_carry(self: 'Builder',a: '_EDAAny',b: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        carry=self.one;out=[]
        for x,y in zip(a,self.not_word(b)):
            t=self.gate('XOR',x,y);out.append(self.gate('XOR',t,carry))
            carry=self.gate('OR',self.gate('AND',x,y),self.gate('AND',t,carry))
        return out,carry
    def divide_unsigned(self: 'Builder',a: '_EDAAny',b: '_EDAAny') -> '_EDAAny':
        w=len(a);remainder=self.const(0,w+1);divisor=b+[self.zero];quotient=self.const(0,w)
        for i in reversed(range(w)):
            remainder=[a[i]]+remainder[:-1]
            difference,ge=self.sub_with_carry(remainder,divisor)
            remainder=self.mux(ge,difference,remainder);quotient[i]=ge
        nonzero=self.reduce_or(b)
        return self.mux(nonzero,quotient,self.const(0,w))
    def divide(self: 'Builder',a: '_EDAAny',b: '_EDAAny',signed: '_EDAAny') -> '_EDAAny':
        if not signed:return self.divide_unsigned(a,b)
        sa,sb=a[-1],b[-1]
        mag_a=self.mux(sa,self.negate(a),a);mag_b=self.mux(sb,self.negate(b),b)
        q=self.divide_unsigned(mag_a,mag_b)
        return self.mux(self.gate('XOR',sa,sb),self.negate(q),q)
    def visit(self: 'Builder',n: '_EDAAny',sequential: 'bool'=False) -> 'tuple[_EDAAny, ...]':
        op=n['op']
        if op=='input':
            name=n['name'];return self.words[name],self.types[name]['signed']
        if op=='constant':
            v=n['value'];need(v.bit_length()<=MAX_OUTPUT_BITS,'Gate constant width exceeds limit')
            return self.const(v,max(1,v.bit_length())),False
        if op=='select':
            t,_=self.visit(n['test'],sequential);a,sa=self.visit(n['true'],sequential);b,sb=self.visit(n['false'],sequential)
            w=max(len(a),len(b));sg=sa and sb
            return self.mux(self.reduce_or(t),self.resize(a,w,sg),self.resize(b,w,sg)),sg
        a,sa=self.visit(n['args'][0],sequential);b,sb=self.visit(n['args'][1],sequential)
        signed=sa and sb
        need(not sequential or op!='sub','Sequential subtraction requires a separate signed unbounded-state proof')
        need(not sequential or op not in ('mul','div'),'Sequential multiply/divide outside verified subset')
        w=len(a)+len(b) if op=='mul' else max(len(a),len(b))+int(op in ('add','sub'))
        need(w<=MAX_OUTPUT_BITS,'Gate intermediate width exceeds limit')
        a,b=self.resize(a,w,signed),self.resize(b,w,signed)
        if op=='add':q=self.add(a,b)
        elif op=='sub':q=self.add(a,self.not_word(b),self.one)
        elif op=='mul':q=self.multiply(a,b)
        elif op=='div':q=self.divide(a,b,signed)
        elif op in ('and','or','xor'):q=[self.gate(op.upper(),x,y) for x,y in zip(a,b)]
        elif op in ('eq','ne'):
            mismatch=self.reduce_or([self.gate('XOR',x,y) for x,y in zip(a,b)])
            return [self.gate('NOT',mismatch) if op=='eq' else mismatch],False
        else:raise UnsupportedError('Unsupported gate operator')
        return q,signed
    def finish(self: 'Builder',words: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        outputs=[];port_map={}
        for name,bits in words.items():
            ids=[]
            for bit in bits:
                # Unique BUF outputs, even if two requested bits share the same node.
                need(len(self.gates)<MAX_GATES,'Bounded gate network exceeds 512 gates')
                ident=f'g{len(self.gates)}';self.gates.append({'id':ident,'op':'BUF','args':[bit]});outputs.append(ident);ids.append(ident)
            port_map[name]=ids
        need(len(outputs)<=MAX_OUTPUT_BITS,'Output limit exceeded')
        net={'inputs':self.inputs,'gates':self.gates,'outputs':outputs}
        return net,port_map

def lower(ir: '_EDAAny') -> 'dict[str, _EDAAny]':
    validate(ir);kind=ir['kind'];types=dict(ir['ports'])
    if kind in ('sequential','fsm'):types['state']=ir['output']
    if kind=='multisequential':types.update({r['name']:{'width':r['width'],'signed':False} for r in ir['registers']})
    if kind!='hardware':types['rst']={'width':1,'signed':False}
    b=Builder(types)
    if kind=='hardware':
        q,sg=b.visit(ir['expression']);words={'result':b.resize(q,ir['output']['width'],sg and ir['output']['signed'])}
    else:
        transitions=ir['transitions'] if kind=='multisequential' else [ir['expression']]
        regs=ir['registers'] if kind=='multisequential' else [{'name':'state','width':ir['output']['width']}]
        words={}
        for j,(r,t) in enumerate(zip(regs,transitions)):
            q,_=b.visit(t,sequential=True);w=r['width'];need(w<=MAX_OUTPUT_BITS,'Register width exceeds output gate limit')
            q=b.resize(q,w);words[f'result{j}' if kind=='multisequential' else 'result']=b.mux(b.words['rst'][0],b.const(0,w),q)
    net,outputs=b.finish(words)
    return {'netlist':net,'input_map':b.words,'output_map':outputs,'input_types':types,'kind':kind}

def verify(ir: '_EDAAny',source: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    data=lower(ir);net=data['netlist'];seq=order(net);types=data['input_types'];h=hashlib.sha256();failures=[];checks=0;failure_count=0
    word_count=1<<len(net['inputs']);packed={key:value.to_bytes((word_count+7)//8,'little') for key,value in packed_evaluate(net,seq).items()}
    eda_agreement=0;use_eda=len(net['inputs'])<=12 and len(seq)<=256
    for vals in product(*(range(1<<t['width']) for t in types.values())):
        env=dict(zip(types,vals));bits={pin:(env[n]>>i)&1 for n,pins in data['input_map'].items() for i,pin in enumerate(pins)}
        index=0
        for pin in net['inputs']:index=(index<<1)|bits[pin]
        y={p:(raw[index>>3]>>(index&7))&1 for p,raw in packed.items()}
        if use_eda:
            original=eval_net(net,bits,sequence=seq)
            if original!=y:raise ValidationError('Packed gate evaluator disagrees with existing EDA scalar kernel')
            eda_agreement+=1
        got=tuple(sum(y[p]<<i for i,p in enumerate(pins)) for pins in data['output_map'].values())
        ports={k:env[k] for k in ir['ports']}
        if ir['kind']=='hardware':expected=(interpret(ir,ports),)
        elif ir['kind']=='multisequential':expected=multi_step(source,tuple(env[r['name']] for r in ir['registers']),ports,bool(env['rst']))
        else:expected=(single_step(source,env['state'],ports,bool(env['rst'])),)
        if got!=expected:
            failure_count+=1
            if len(failures)<8:failures.append({'input':env,'gate':got,'reference':expected})
        h.update(json.dumps([vals,got],separators=(',',':')).encode()+b'\n');checks+=1
    return {**data,'status':'PASS' if not failure_count else 'FAIL','checked':checks,'failed':failure_count,'failure_samples':failures,'truth_sha256':h.hexdigest(),'eda_scalar_crosschecks':eda_agreement,'packed_gate_engine':True,'scope':'exhaustive abstract binary gate-netlist versus DSL reference; sequential comparison covers one synchronous transition, not event-driven RTL simulation'}
