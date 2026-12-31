"""Restricted Python sequential hardware compiler: single unsigned state register."""
from typing import Any as _EDAAny
import ast,argparse,pathlib,re
from .sv_names import valid_port
class CompileError(ValueError):pass

def parse(src: '_EDAAny') -> 'tuple[_EDAAny, ...]':
 t=ast.parse(src)
 if len(t.body)!=1 or not isinstance(t.body[0],ast.FunctionDef):raise CompileError('One function required')
 f=t.body[0]
 if len(f.decorator_list)!=1 or not isinstance(f.decorator_list[0],ast.Name) or f.decorator_list[0].id not in ('sequential','fsm'):raise CompileError('Use @sequential or @fsm')
 if len(f.body)!=1 or not isinstance(f.body[0],ast.Return):raise CompileError('One return required')
 if f.args.defaults or f.args.kwonlyargs or f.args.vararg or f.args.kwarg or f.args.posonlyargs:raise CompileError('Only required positional inputs')
 def valid(name: '_EDAAny') -> '_EDAAny':return valid_port(name)
 def width(n: '_EDAAny') -> '_EDAAny':
  if not isinstance(n,ast.Subscript) or not isinstance(n.value,ast.Name) or n.value.id!='UInt' or not isinstance(n.slice,ast.Constant) or type(n.slice.value)!=int or not 1<=n.slice.value<=256:raise CompileError('Use UInt[1..256]')
  return n.slice.value
 if not valid(f.name) or not 1<=len(f.args.args)<=32:raise CompileError('Invalid module or ports')
 ports={}
 for a in f.args.args:
  if not valid(a.arg) or a.arg in ports:raise CompileError('Invalid input')
  ports[a.arg]=width(a.annotation)
 return f,ports,width(f.returns)

def expr(n: '_EDAAny',names: '_EDAAny') -> '_EDAAny':
 if isinstance(n,ast.Name) and n.id in names:return n.id
 if isinstance(n,ast.Constant) and type(n.value)==int and n.value>=0:return str(n.value)
 if isinstance(n,ast.BinOp):
  op={ast.Add:'+',ast.Sub:'-',ast.BitAnd:'&',ast.BitOr:'|',ast.BitXor:'^'}.get(type(n.op))
  if op:return '('+expr(n.left,names)+' '+op+' '+expr(n.right,names)+')'
 if isinstance(n,ast.Compare) and len(n.ops)==1 and len(n.comparators)==1:
  op={ast.Eq:'==',ast.NotEq:'!='}.get(type(n.ops[0]))
  if op:return '('+expr(n.left,names)+' '+op+' '+expr(n.comparators[0],names)+')'
 if isinstance(n,ast.IfExp):return '('+expr(n.test,names)+' ? '+expr(n.body,names)+' : '+expr(n.orelse,names)+')'
 raise CompileError('Unsupported sequential expression')

def compile_sequential(src: '_EDAAny') -> '_EDAAny':
 f,ports,w=parse(src); body=expr(f.body[0].value,set(ports)|{'state'})
 pins=['    input logic clk','    input logic rst']+[f'    input logic [{bits-1}:0] {name}' for name,bits in ports.items()]+[f'    output logic [{w-1}:0] result']
 return (f'module {f.name} (\n'+',\n'.join(pins)+'\n);\n'+f'    logic [{w-1}:0] state;\n'+f'    logic [{w-1}:0] next_state;\n'+f'    assign next_state = {body};\n'+'    always_ff @(posedge clk) begin\n'+f"        if (rst) state <= {w}'d0;\n"+'        else state <= next_state;\n    end\n    assign result = state;\nendmodule\n')

def step(src: '_EDAAny',state: '_EDAAny',inputs: '_EDAAny',rst: 'bool'=False) -> '_EDAAny':
 f,ports,w=parse(src);mask=(1<<w)-1
 if type(state)!=int or not 0<=state<=mask or set(inputs)!=set(ports):raise CompileError('Invalid state/inputs')
 for name,bits in ports.items():
  if type(inputs[name])!=int or not 0<=inputs[name]<(1<<bits):raise CompileError('Input range')
 if rst:return 0
 def ev(n: '_EDAAny') -> '_EDAAny':
  if isinstance(n,ast.Name) and n.id=='state':return state
  if isinstance(n,ast.Name) and n.id in inputs:return inputs[n.id]
  if isinstance(n,ast.Constant) and type(n.value)==int and n.value>=0:return n.value
  if isinstance(n,ast.BinOp):
   a,b=ev(n.left),ev(n.right)
   for typ,fn in [(ast.Add,lambda:a+b),(ast.Sub,lambda:a-b),(ast.BitAnd,lambda:a&b),(ast.BitOr,lambda:a|b),(ast.BitXor,lambda:a^b)]:
    if isinstance(n.op,typ):return fn()
  if isinstance(n,ast.Compare) and len(n.ops)==1 and len(n.comparators)==1:
   a,b=ev(n.left),ev(n.comparators[0])
   if isinstance(n.ops[0],ast.Eq):return int(a==b)
   if isinstance(n.ops[0],ast.NotEq):return int(a!=b)
  if isinstance(n,ast.IfExp):return ev(n.body) if ev(n.test) else ev(n.orelse)
  raise CompileError('Unsupported expression')
 return ev(f.body[0].value)&mask
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('source',type=pathlib.Path);p.add_argument('-o','--output',type=pathlib.Path);a=p.parse_args()
 try:
  path=a.output or a.source.with_suffix('.sv');path.write_text(compile_sequential(a.source.read_text()));print('Generated',path)
 except (CompileError,SyntaxError,OSError) as ex:p.exit(1,f'Compilation failed: {ex}\n')
