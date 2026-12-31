"""Multi-register synchronous design subset, explicit tuple of next-state values."""
from typing import Any as _EDAAny
import ast,re
from .sequential import CompileError
from .sv_names import valid_port

def parse(source: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    tree=ast.parse(source)
    if len(tree.body)!=1 or not isinstance(tree.body[0],ast.FunctionDef):raise CompileError('Exactly one function')
    fn=tree.body[0]
    if len(fn.decorator_list)!=1 or not isinstance(fn.decorator_list[0],ast.Name) or fn.decorator_list[0].id!='multisequential':raise CompileError('Use @multisequential')
    if not valid_port(fn.name):raise CompileError('Invalid module')
    if len(fn.body)!=1 or not isinstance(fn.body[0],ast.Return) or not isinstance(fn.body[0].value,ast.Tuple):raise CompileError('Return tuple of next states')
    if fn.args.defaults or fn.args.kwonlyargs or fn.args.posonlyargs or fn.args.vararg or fn.args.kwarg:raise CompileError('Only positional inputs')
    def ann(node: '_EDAAny') -> '_EDAAny':
        if not isinstance(node,ast.Subscript) or not isinstance(node.value,ast.Name) or node.value.id!='UInt' or not isinstance(node.slice,ast.Constant) or type(node.slice.value)!=int or not 1<=node.slice.value<=256:raise CompileError('Use UInt[N]')
        return node.slice.value
    ret=fn.returns
    if not isinstance(ret,ast.Subscript) or not isinstance(ret.value,ast.Name) or ret.value.id!='Registers' or not isinstance(ret.slice,ast.Tuple):raise CompileError('Use Registers[width0, width1, ...]')
    widths=[]
    for n in ret.slice.elts:
        if not isinstance(n,ast.Constant) or type(n.value)!=int or not 1<=n.value<=256:raise CompileError('Register widths must be 1..256')
        widths.append(n.value)
    if not 2<=len(widths)<=16 or len(widths)!=len(fn.body[0].value.elts):raise CompileError('Register count mismatch (2..16)')
    ports={}
    for arg in fn.args.args:
        if not valid_port(arg.arg) or arg.arg in ports:raise CompileError('Invalid port')
        ports[arg.arg]=ann(arg.annotation)
    if not ports or len(ports)>32:raise CompileError('Expected 1..32 inputs')
    return fn,ports,widths

def expr(n: '_EDAAny',names: '_EDAAny') -> '_EDAAny':
    if isinstance(n,ast.Name) and n.id in names:return n.id
    if isinstance(n,ast.Constant) and type(n.value)==int and 0<=n.value<2**256:return str(n.value)
    if isinstance(n,ast.BinOp):
        op={ast.Add:'+',ast.Sub:'-',ast.BitAnd:'&',ast.BitOr:'|',ast.BitXor:'^'}.get(type(n.op))
        if op:return f'({expr(n.left,names)} {op} {expr(n.right,names)})'
    if isinstance(n,ast.Compare) and len(n.ops)==1 and len(n.comparators)==1:
        op={ast.Eq:'==',ast.NotEq:'!='}.get(type(n.ops[0]))
        if op:return f'({expr(n.left,names)} {op} {expr(n.comparators[0],names)})'
    if isinstance(n,ast.IfExp):return f'({expr(n.test,names)} ? {expr(n.body,names)} : {expr(n.orelse,names)})'
    raise CompileError('Unsupported multi-register expression')

def compile_source(source: '_EDAAny') -> '_EDAAny':
    fn,ports,widths=parse(source)
    names=set(ports)|{f'state{i}' for i in range(len(widths))}
    expressions=[expr(n,names) for n in fn.body[0].value.elts]
    pins=['    input logic clk','    input logic rst']+[f'    input logic [{w-1}:0] {name}' for name,w in ports.items()]+[f'    output logic [{w-1}:0] result{i}' for i,w in enumerate(widths)]
    lines=[f'module {fn.name} (',',\n'.join(pins),');']
    for i,w in enumerate(widths):
        lines += [f'    logic [{w-1}:0] state{i};',f'    logic [{w-1}:0] next_state{i};',f'    assign next_state{i} = {expressions[i]};']
    lines.append('    always_ff @(posedge clk) begin')
    lines.append('        if (rst) begin')
    for i,w in enumerate(widths):lines.append(f"            state{i} <= {w}'d0;")
    lines+=['        end else begin']
    for i in range(len(widths)):lines.append(f'            state{i} <= next_state{i};')
    lines+=['        end','    end']
    for i in range(len(widths)):lines.append(f'    assign result{i} = state{i};')
    lines.append('endmodule')
    return '\n'.join(lines)+'\n'

def step(source: '_EDAAny',states: '_EDAAny',inputs: '_EDAAny',rst: 'bool'=False) -> 'tuple[_EDAAny, ...]':
    fn,ports,widths=parse(source)
    if len(states)!=len(widths) or set(inputs)!=set(ports):raise CompileError('State/input count mismatch')
    for i,(value,w) in enumerate(zip(states,widths)):
        if type(value)!=int or not 0<=value<(1<<w):raise CompileError('State out of range')
    for name,w in ports.items():
        if type(inputs[name])!=int or not 0<=inputs[name]<(1<<w):raise CompileError('Input out of range')
    if rst:return tuple(0 for _ in widths)
    environment={**inputs,**{f'state{i}':v for i,v in enumerate(states)}}
    def ev(n: '_EDAAny') -> '_EDAAny':
        if isinstance(n,ast.Name) and n.id in environment:return environment[n.id]
        if isinstance(n,ast.Constant) and type(n.value)==int and n.value>=0:return n.value
        if isinstance(n,ast.BinOp):
            a,b=ev(n.left),ev(n.right)
            if isinstance(n.op,ast.Add):return a+b
            if isinstance(n.op,ast.Sub):return a-b
            if isinstance(n.op,ast.BitAnd):return a&b
            if isinstance(n.op,ast.BitOr):return a|b
            if isinstance(n.op,ast.BitXor):return a^b
        if isinstance(n,ast.Compare) and len(n.ops)==1 and len(n.comparators)==1:
            a,b=ev(n.left),ev(n.comparators[0])
            if isinstance(n.ops[0],ast.Eq):return int(a==b)
            if isinstance(n.ops[0],ast.NotEq):return int(a!=b)
        if isinstance(n,ast.IfExp):return ev(n.body) if ev(n.test) else ev(n.orelse)
        raise CompileError('Unsupported transition expression')
    return tuple(ev(n)&((1<<w)-1) for n,w in zip(fn.body[0].value.elts,widths))
