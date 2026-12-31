"""Static analysis of restricted FSM conditional structure; not minimization."""
from typing import Any as _EDAAny
import ast,argparse,json,pathlib
from .sequential import parse, CompileError

def analyze(source: '_EDAAny') -> 'dict[str, _EDAAny]':
    f,ports,width=parse(source)
    if f.decorator_list[0].id!='fsm':raise CompileError('not @fsm')
    expr=f.body[0].value
    tests=[n for n in ast.walk(expr) if isinstance(n,ast.Compare)]
    literals=sorted({n.value for n in ast.walk(expr) if isinstance(n,ast.Constant) and type(n.value)==int})
    return {'module':f.name,'state_bits':width,'conditional_count':sum(isinstance(n,ast.IfExp) for n in ast.walk(expr)),'comparison_count':len(tests),'literal_values':literals,'warnings':(['No explicit state comparison detected'] if not tests else []),'optimization':'analysis only; no state minimization'}
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('source',type=pathlib.Path);a.add_argument('-o',type=pathlib.Path,default=pathlib.Path('fsm_report.json'));v=a.parse_args();v.o.write_text(json.dumps(analyze(v.source.read_text()),indent=2)+'\n')
