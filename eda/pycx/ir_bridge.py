"""Strict, bounded schema and expression validator; not CIRCT lowering."""
from typing import Any as _EDAAny
import json,pathlib,shutil,sys
from .sv_names import valid_port
def validate(ir: 'dict[_EDAAny, _EDAAny]') -> 'bool':
    def require(x: '_EDAAny',msg: '_EDAAny') -> None:
        if not x:raise ValueError(msg)
    def width(w: '_EDAAny') -> '_EDAAny':return type(w) is int and 1<=w<=256
    def typ(t: '_EDAAny') -> '_EDAAny':return type(t) is dict and set(t)=={'width','signed'} and width(t['width']) and type(t['signed']) is bool
    require(type(ir) is dict and ir.get('format')=='NeuroSiliconIR' and ir.get('kind') in ('hardware','sequential','fsm','multisequential'),'invalid IR header')
    kind=ir['kind'];version=2 if kind=='multisequential' else 1
    require('version' not in ir or (type(ir['version']) is int and ir['version']==version),'invalid IR version')
    require(valid_port(ir.get('module')),'invalid module')
    ports=ir.get('ports')
    require(type(ports) is dict and 1<=len(ports)<=32,'invalid ports')
    require(all(valid_port(n) and typ(t) for n,t in ports.items()),'invalid port name or type')
    require(kind=='hardware' or all(not t['signed'] for t in ports.values()),'sequential ports must be unsigned')
    env=dict(ports);count=0
    def visit(node: 'dict[_EDAAny, _EDAAny]',depth: 'int'=0) -> 'tuple[_EDAAny, ...]':
        nonlocal count
        count+=1;require(depth<=256 and count<=10000,'expression complexity limit')
        require(type(node) is dict and type(node.get('op')) is str,'invalid expression node')
        op=node['op']
        if op=='input':
            require(set(node)=={'op','name'} and type(node['name']) is str and node['name'] in env,'invalid input reference')
            t=env[node['name']];return t['width'],t['signed']
        if op=='constant':
            require(set(node)=={'op','value'} and type(node['value']) is int and 0<=node['value']<2**256,'invalid constant')
            return max(1,node['value'].bit_length()),False
        if op=='select':
            require(kind!='hardware' and set(node)=={'op','test','true','false'},'invalid select')
            visit(node['test'],depth+1);w1,s1=visit(node['true'],depth+1);w2,s2=visit(node['false'],depth+1);return max(w1,w2),s1 and s2
        allowed={'add','sub','mul','div','and','or','xor'} if kind=='hardware' else {'add','sub','and','or','xor','eq','ne'}
        require(op in allowed and set(node)=={'op','args'} and type(node['args']) is list and len(node['args'])==2,'invalid operator or arity')
        (a,sa),(b,sb)=[visit(x,depth+1) for x in node['args']]
        w=a+b if op=='mul' else 1 if op in ('eq','ne') else max(a,b)+(op in ('add','sub'))
        require(kind!='hardware' or w<=256,'intermediate width exceeds 256')
        return w,sa and sb
    if kind=='multisequential':
        regs,trans=ir.get('registers'),ir.get('transitions')
        require(type(regs) is list and 2<=len(regs)<=16 and type(trans) is list and len(trans)==len(regs) and type(ir.get('transition_count')) is int and ir['transition_count']==len(regs),'invalid multireg transitions')
        for i,r in enumerate(regs):
            require(type(r) is dict and set(r)=={'name','width'} and r['name']==f'state{i}' and width(r['width']),'invalid register')
            env[r['name']]={'width':r['width'],'signed':False}
        for term in trans:visit(term)
    else:
        out=ir.get('output')
        require(typ(out),'invalid output type')
        if kind!='hardware':
            require(not out['signed'],'sequential output must be unsigned');env['state']=out
        visit(ir.get('expression'))
    return True
if __name__=='__main__':
    ir=json.loads(pathlib.Path(sys.argv[1]).read_text());validate(ir);print(json.dumps({'IR':'VALID','circt_opt':shutil.which('circt-opt') or 'NOT_INSTALLED','mlir_opt':shutil.which('mlir-opt') or 'NOT_INSTALLED','lowering':'NOT_IMPLEMENTED'}))
