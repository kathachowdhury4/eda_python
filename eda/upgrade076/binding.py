"""Revision U076: executable bindings for originally empty planning slots.
Historical EDA IDs and source records are immutable. A new binding revision
uses a formerly supplemental, non-duplicate physical operating point; the
superseded supplemental result is not counted again. Original profile labels
are preserved as planning intent, not asserted as executed profile tests.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import gzip,hashlib,json
from copy import deepcopy
from functools import lru_cache
from pathlib import Path
from ..family_grid import allocation_id,parse,originals,all_families
from ..catalog import hash_value
from ..upgrade055.candidates import evaluate
from ..spec import require

ROOT=Path(__file__).resolve().parents[2]/'reports'
REVISION='U076'
@lru_cache(maxsize=400)
def bindings(fid: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    directory=ROOT/'upgrade076'/'bindings'/fid
    path=directory/'bindings.jsonl.gz';manifest=directory/'manifest.json'
    require(path.is_file() and manifest.is_file(),'No admitted revised bindings for family')
    m=json.loads(manifest.read_text());require(hashlib.sha256(path.read_bytes()).hexdigest()==m['sha256'],'Binding manifest digest mismatch')
    out={};seen=set()
    with gzip.open(path,'rt') as stream:
        for row in map(json.loads,stream):
            s=row['slot'];require(row['family_id']==fid and row['allocation_id']==allocation_id(fid,s) and row['binding_revision']==REVISION and s not in out and row['input_hash'] not in seen and row['input_hash']==hash_value(row['parameters']),'Binding identity, uniqueness or hash mismatch')
            require(row['status']=='passed' and row['grade']>=95 and all(row['physical_checks'].values()),'Rejected binding')
            out[s]=row;seen.add(row['input_hash'])
    require(len(out)==m['passed'],'Binding record count mismatch')
    return out

def resolve(aid: '_EDAAny') -> '_EDAAny':
    fid,slot=parse(aid);require(slot<=200,'Only original empty planning allocations can be bound by U076')
    row=bindings(fid).get(slot);require(row is not None,'No revised binding at requested allocation')
    source=originals()[all_families().index(fid)*200+slot-1]
    require(source['parameter_values'] is None and source['source_reference'] is None and row['historical_record_sha256']==hash_value(source),'Original planning record changed')
    return deepcopy(row)
def execute_allocation(aid: '_EDAAny') -> 'dict[str, _EDAAny]':
    row=resolve(aid)
    proof=evaluate(row['family_id'],row['solver_checkpoint'],row['parameters'],include_output=True)
    require(proof['status']=='passed' and proof['grade']>=95,'Revised binding revalidation failed')
    return {'allocation_id':aid,'binding_revision':REVISION,'binding_id':row['binding_id'],'historical_profile_id':row['historical_profile_id'],'parameters':row['parameters'],'input_hash':row['input_hash'],'result':proof['output'],'grade':proof['grade'],'physical_checks':proof['physical_checks'],'reference':proof['reference'],'qualifications':row['qualification'],'original_profile_qualified':False,'exact_historical_original':False}

@_eda_instrument("upgrade076.binding.execute")
def execute(project: 'dict[_EDAAny, _EDAAny]',dest: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    from ..workflow031 import seal
    require(type(project) is dict and set(project)=={'allocation_id'},'Revised allocation project schema')
    out=execute_allocation(project['allocation_id']);d=Path(dest);d.mkdir()
    (d/'binding.json').write_text(json.dumps(out,indent=2,allow_nan=False));seal(d)
    return {k:out[k] for k in ('allocation_id','binding_revision','binding_id','grade','physical_checks','qualifications','original_profile_qualified','exact_historical_original')}
