"""Narrow, fail-closed C++ unsigned combinational function frontend."""
from typing import Any as _EDAAny
import re, pathlib, argparse
from .sv_names import valid_port

def parse_cpp(source: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    pattern=r'\s*uint(8|16|32|64)_t\s+([A-Za-z_]\w*)\s*\(\s*uint\1_t\s+([A-Za-z_]\w*)\s*,\s*uint\1_t\s+([A-Za-z_]\w*)\s*\)\s*\{\s*return\s+([A-Za-z_]\w*)\s*([+*\-&|^])\s*([A-Za-z_]\w*)\s*;\s*\}\s*'
    m=re.fullmatch(pattern,source)
    if not m:raise ValueError('only uintN_t f(uintN_t a, uintN_t b) { return a OP b; } supported')
    width,name,a,b,x,op,y=m.groups()
    if not all(valid_port(i) for i in (name,a,b)) or x not in (a,b) or y not in (a,b) or a==b or len({name,a,b})!=3:raise ValueError('invalid identifiers')
    return int(width),name,a,b,x,op,y

def inspect_cpp(source: '_EDAAny') -> 'dict[str, _EDAAny]':
    w,name,a,b,x,op,y=parse_cpp(source)
    mapping={'+':'add','-':'sub','*':'mul','&':'and','|':'or','^':'xor'}
    t={'width':w,'signed':False}
    return {'format':'NeuroSiliconIR','version':1,'module':name,'kind':'hardware','ports':{a:t.copy(),b:t.copy()},'output':t.copy(),'expression':{'op':mapping[op],'args':[{'op':'input','name':x},{'op':'input','name':y}]}}

def compile_cpp(source: '_EDAAny') -> 'str':
    w,name,a,b,x,op,y=parse_cpp(source)
    ops={'+':'+','-':'-','*':'*','&':'&','|':'|','^':'^'}
    rtl=f"""module {name}(input logic [{w-1}:0] {a}, input logic [{w-1}:0] {b}, output logic [{w-1}:0] result);
  assign result = {x} {ops[op]} {y};
endmodule
"""
    return rtl
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('source',type=pathlib.Path);p.add_argument('-o',type=pathlib.Path,required=True);a=p.parse_args();a.o.write_text(compile_cpp(a.source.read_text()))
