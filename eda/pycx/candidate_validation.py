"""Reject unmeasured/invalid candidate data before PPA ranking."""
from typing import Any as _EDAAny
import json,math,pathlib,argparse
from .ml_search import pareto,rank

def validate(rows: '_EDAAny') -> '_EDAAny':
    if not isinstance(rows,list) or not rows:raise ValueError('nonempty candidate list required')
    ids=set()
    for r in rows:
        if not isinstance(r,dict) or not isinstance(r.get('id'),str) or not r['id'] or r['id'] in ids:raise ValueError('unique id required')
        ids.add(r['id'])
        for k in ('area','delay','power'):
            v=r.get(k)
            if type(v) not in (float,int) or not math.isfinite(v) or v<0:raise ValueError('invalid '+k)
        if not r.get('measurement_source'):raise ValueError('measurement provenance required')
    return rows
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('input',type=pathlib.Path);a.add_argument('-o',type=pathlib.Path,default=pathlib.Path('ranked.json'));v=a.parse_args();rows=validate(json.loads(v.input.read_text()));v.o.write_text(json.dumps({'pareto':pareto(rows),'ranked':rank(rows,{'area':1,'delay':1,'power':1})},indent=2)+'\n')
