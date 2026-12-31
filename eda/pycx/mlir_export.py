"""Restricted combinational MLIR module emission (arith dialect). Not CIRCT lowering."""
from typing import Any as _EDAAny
import json, pathlib, argparse
from .ir_bridge import validate

def export(ir: '_EDAAny') -> '_EDAAny':
    validate(ir)
    if ir['kind']!='hardware':raise ValueError('combinational only')
    ports=ir['ports'];out=ir['output'];widths={t['width'] for t in ports.values()}
    if len(widths)!=1 or out['width'] not in widths or any(t['signed'] for t in ports.values()) or out['signed']:raise ValueError('uniform unsigned width only')
    w=next(iter(widths));names=list(ports)
    args=', '.join(f'%arg{i}: i{w}' for i in range(len(names)))
    lines=[];counter=[0]
    def ev(n: '_EDAAny') -> '_EDAAny':
        op=n['op']
        if op=='input':return '%arg'+str(names.index(n['name']))
        if op=='constant':
            counter[0]+=1;v=f'%c{counter[0]}';lines.append(f'    {v} = arith.constant {n["value"] % (1<<w)} : i{w}');return v
        mapping={'add':'addi','sub':'subi','mul':'muli','and':'andi','or':'ori','xor':'xori'}
        if op not in mapping:raise ValueError('unsupported MLIR op '+op)
        a,b=map(ev,n['args']);counter[0]+=1;v=f'%v{counter[0]}'
        lines.append(f'    {v} = arith.{mapping[op]} {a}, {b} : i{w}');return v
    value=ev(ir['expression'])
    return 'module {\n  func.func @'+ir['module']+'('+args+f') -> i{w} {{\n'+'\n'.join(lines)+f'\n    return {value} : i{w}\n  }}\n}}\n'
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('ir',type=pathlib.Path);a.add_argument('-o',type=pathlib.Path,required=True);v=a.parse_args();v.o.write_text(export(json.loads(v.ir.read_text())))
