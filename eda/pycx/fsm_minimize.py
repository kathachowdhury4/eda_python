"""Conservative reachability reduction report; no unsafe RTL state rewrite."""
from typing import Any as _EDAAny
import json,pathlib,argparse
from .fsm_reachability import explore

def reduction(src: '_EDAAny') -> '_EDAAny':
    r=explore(src);r['unreachable_count']=r['total_encoded_states']-r['reachable_count']
    r['minimum_encoding_bits']=max(1,(r['reachable_count']-1).bit_length())
    r['rewrite_status']='NOT_APPLIED: output exposes state, recoding requires equivalence proof'
    return r
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('source',type=pathlib.Path);a.add_argument('-o',type=pathlib.Path,default=pathlib.Path('fsm_minimize.json'));v=a.parse_args();v.o.write_text(json.dumps(reduction(v.source.read_text()),indent=2)+'\n')
