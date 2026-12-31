"""Unified experimental Python-first hardware compiler and inspectable JSON IR."""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
from eda.architecture import run_cli as _eda_run_cli
import ast,argparse,json,pathlib,re
from .sequential import compile_sequential,CompileError
from .sv_names import valid_name,valid_port
from .multireg import parse as parse_multireg, compile_source as compile_multireg
OPS={ast.Add:'add',ast.Sub:'sub',ast.Mult:'mul',ast.Div:'div',ast.FloorDiv:'div',ast.BitAnd:'and',ast.BitOr:'or',ast.BitXor:'xor'}
SIGNS={'UInt':False,'SInt':True}

def annotation(node: '_EDAAny') -> 'dict[str, _EDAAny]':
 if not isinstance(node,ast.Subscript) or not isinstance(node.value,ast.Name) or node.value.id not in SIGNS or not isinstance(node.slice,ast.Constant) or type(node.slice.value)!=int or not 1<=node.slice.value<=256:raise CompileError('Use UInt[N] or SInt[N], N=1..256')
 return {'width':node.slice.value,'signed':SIGNS[node.value.id]}

def inspect_source(source: '_EDAAny') -> 'dict[str, _EDAAny]':
 tree=ast.parse(source)
 if len(tree.body)!=1 or not isinstance(tree.body[0],ast.FunctionDef):raise CompileError('Exactly one function')
 f=tree.body[0]
 if len(f.decorator_list)!=1 or not isinstance(f.decorator_list[0],ast.Name):raise CompileError('One hardware decorator required')
 mode=f.decorator_list[0].id
 if mode not in ('hardware','sequential','fsm','multisequential'):raise CompileError('Unsupported decorator')
 if mode=='multisequential':
  mf,ports,widths=parse_multireg(source)
  names=set(ports)|{f'state{i}' for i in range(len(widths))}
  def transition(n: '_EDAAny') -> 'dict[str, _EDAAny]':
   if isinstance(n,ast.Name) and n.id in names:return {'op':'input','name':n.id}
   if isinstance(n,ast.Constant) and type(n.value)==int and 0<=n.value<2**256:return {'op':'constant','value':n.value}
   if isinstance(n,ast.BinOp) and type(n.op) in OPS and OPS[type(n.op)] in ('add','sub','and','or','xor'):return {'op':OPS[type(n.op)],'args':[transition(n.left),transition(n.right)]}
   if isinstance(n,ast.IfExp):return {'op':'select','test':transition(n.test),'true':transition(n.body),'false':transition(n.orelse)}
   if isinstance(n,ast.Compare) and len(n.ops)==len(n.comparators)==1 and isinstance(n.ops[0],(ast.Eq,ast.NotEq)):return {'op':'eq' if isinstance(n.ops[0],ast.Eq) else 'ne','args':[transition(n.left),transition(n.comparators[0])]}
   raise CompileError('Unsupported multi-register expression')
  return {'format':'NeuroSiliconIR','version':2,'module':mf.name,'kind':mode,'ports':{n:{'width':w,'signed':False} for n,w in ports.items()},'registers':[{'name':f'state{i}','width':w} for i,w in enumerate(widths)],'transition_count':len(widths),'transitions':[transition(n) for n in mf.body[0].value.elts]}
 if not valid_port(f.name):raise CompileError('Reserved module name')
 if len(f.body)!=1 or not isinstance(f.body[0],ast.Return) or not f.args.args or f.args.defaults or f.args.kwonlyargs or f.args.posonlyargs or f.args.vararg or f.args.kwarg:raise CompileError('One return and required positional inputs only')
 if len(f.args.args)>32:raise CompileError('Too many inputs')
 ports={}
 for a in f.args.args:
  if not valid_port(a.arg) or a.arg in ports:raise CompileError('Invalid input')
  ports[a.arg]=annotation(a.annotation)
 out=annotation(f.returns)
 if mode!='hardware' and (out['signed'] or any(t['signed'] for t in ports.values())):raise CompileError('Sequential subset unsigned only')
 def node(n: '_EDAAny') -> 'dict[str, _EDAAny]':
  if isinstance(n,ast.Name) and (n.id in ports or (mode!='hardware' and n.id=='state')):return {'op':'input','name':n.id}
  if isinstance(n,ast.Constant) and type(n.value)==int and n.value>=0 and n.value.bit_length()<=256:return {'op':'constant','value':n.value}
  if isinstance(n,ast.BinOp) and type(n.op) in OPS:return {'op':OPS[type(n.op)],'args':[node(n.left),node(n.right)]}
  if mode!='hardware':
   if isinstance(n,ast.IfExp):return {'op':'select','test':node(n.test),'true':node(n.body),'false':node(n.orelse)}
   if isinstance(n,ast.Compare) and len(n.ops)==1 and len(n.comparators)==1 and isinstance(n.ops[0],(ast.Eq,ast.NotEq)):
    return {'op':'eq' if isinstance(n.ops[0],ast.Eq) else 'ne','args':[node(n.left),node(n.comparators[0])]}
  raise CompileError('Unsupported AST operation')
 ir={'format':'NeuroSiliconIR','version':1,'module':f.name,'kind':mode,'ports':ports,'output':out,'expression':node(f.body[0].value)}
 return ir

def compile_comb(ir: '_EDAAny') -> '_EDAAny':
 if ir['kind']!='hardware':raise CompileError('Not combinational')
 lines=[];counter=0
 def emit(n: '_EDAAny') -> 'tuple[_EDAAny, ...]':
  nonlocal counter
  op=n['op']
  if op=='input':
   t=ir['ports'][n['name']];return n['name'],t['width'],t['signed']
  if op=='constant':
   v=n['value'];w=max(1,v.bit_length());return f"{w}'d{v}",w,False
  a,aw,asig=emit(n['args'][0]);b,bw,bsig=emit(n['args'][1]);signed=asig and bsig
  width=aw+bw if op=='mul' else max(aw,bw)+(1 if op in ('add','sub') else 0)
  if width>256:raise CompileError('Intermediate exceeds 256 bits')
  def ext(value: '_EDAAny',w: '_EDAAny',s: '_EDAAny') -> '_EDAAny':
   diff=width-w
   if not diff:return value
   bit=f'{value}[{w-1}]' if signed and s else "1'b0"
   return f'{{{{{diff}{{{bit}}}}}, {value}}}'
  a=ext(a,aw,asig);b=ext(b,bw,bsig)
  if signed:a=f'$signed({a})';b=f'$signed({b})'
  operator={'add':'+','sub':'-','mul':'*','and':'&','or':'|','xor':'^','div':'/'}[op]
  counter+=1;name=f'_ns_{counter}'
  lines.append(f"    logic {'signed ' if signed else ''}[{width-1}:0] {name};")
  lines.append(f"    assign {name} = ({b} == {width}'d0) ? {width}'d0 : ({a} {operator} {b});" if op=='div' else f'    assign {name} = ({a} {operator} {b});')
  return name,width,signed
 value,w,signed=emit(ir['expression']);out=ir['output'];ow=out['width']
 if ow>w:
  diff=ow-w;bit=f'{value}[{w-1}]' if signed and out['signed'] else "1'b0"
  value=f'{{{{{diff}{{{bit}}}}}, {value}}}'
 pins=[f"    input logic {'signed ' if t['signed'] else ''}[{t['width']-1}:0] {n}" for n,t in ir['ports'].items()]
 pins.append(f"    output logic {'signed ' if out['signed'] else ''}[{ow-1}:0] result")
 return f"module {ir['module']} (\n"+',\n'.join(pins)+'\n);\n'+'\n'.join(lines)+f'\n    assign result = {value};\nendmodule\n'

def compile_source(source: '_EDAAny') -> 'tuple[_EDAAny, ...]':
 ir=inspect_source(source)
 from .ir_bridge import validate
 try:validate(ir)
 except ValueError as ex:raise CompileError(str(ex)) from ex
 if ir['kind']=='hardware':return compile_comb(ir),ir
 if ir['kind']=='multisequential':return compile_multireg(source),ir
 # Sequential compiler validates its own narrower expression subset.
 return compile_sequential(source),ir

@_eda_instrument("pycx.unified.main")
def main() -> None:
 p=argparse.ArgumentParser();p.add_argument('source',type=pathlib.Path);p.add_argument('-o','--output',type=pathlib.Path);p.add_argument('--ir',type=pathlib.Path);a=p.parse_args()
 try:
  rtl,ir=compile_source(a.source.read_text())
  target=a.output or a.source.with_suffix('.sv');target.write_text(rtl)
  if a.ir:a.ir.write_text(json.dumps(ir,indent=2)+'\n')
  print('Generated',target,'mode:',ir['kind'])
 except (CompileError,SyntaxError,OSError) as ex:p.exit(1,f'Compilation failed: {ex}\n')
if __name__=="__main__":
    raise SystemExit(_eda_run_cli(main))
