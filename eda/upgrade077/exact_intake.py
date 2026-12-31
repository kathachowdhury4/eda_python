"""Local authority-signed batch qualification for 18 exact-release families.

No release sources are generated or guessed. Each supplied family needs its
authorized source, model card, independent complete per-slot reference data,
trusted signature and executable deck. All outputs and all 10,000 distinct
slots must pass; incomplete families are retained as blocked/partial.
"""
from typing import Any as _EDAAny
from eda.architecture import handled_error as _eda_handled_error
from eda.observability import instrument as _eda_instrument
from eda.architecture import run_cli as _eda_run_cli
import argparse,base64,gzip,hashlib,json,os,time
from pathlib import Path
from ..compact_provider import BLOCKED_FAMILIES
from ..compact_release import ReleaseTrust,admit
from ..catalog import hash_value
from ..family_grid import allocation_id
from ..spec import require
from ..signoff import safe_file

def load_json(p: '_EDAAny') -> '_EDAAny':
    def unique(pairs: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
        out={}
        for k,v in pairs:
            require(k not in out,'Duplicate JSON field');out[k]=v
        return out
    return json.loads(p.read_text(),object_pairs_hook=unique,parse_constant=lambda _:(_ for _ in ()).throw(ValueError('Nonfinite JSON')))
def qualify(root: '_EDAAny',trust_path: '_EDAAny',dest: '_EDAAny') -> 'dict[str, _EDAAny]':
    root=Path(root).resolve();dest=Path(dest);require(root.is_dir() and not dest.exists(),'Existing authorized release directory and new output required')
    t=load_json(Path(trust_path));require(set(t)=={'keys','permitted'},'Trust policy schema')
    trust=ReleaseTrust({k:base64.b64decode(v,validate=True) for k,v in t['keys'].items()},frozenset(tuple(v) for v in t['permitted']))
    dest.mkdir(parents=True);family_rows=[]
    for fid in sorted(BLOCKED_FAMILIES):
        directory=root/fid;start=time.monotonic();rows=[];status='blocked_missing_release';failure=None;receipt=None
        try:
            if not directory.exists():raise FileNotFoundError('Authorized exact release not supplied')
            require(directory.is_dir() and not directory.is_symlink(),'Release directory must not be a symlink')
            manifest=load_json(safe_file(directory,'manifest.json'));sig=safe_file(directory,'signature.txt').read_text().strip()
            require(manifest['family_id']==fid,'Wrong family folder')
            bundle,receipt=admit(directory,manifest,sig,trust)
            outputs=set(bundle._backend.outputs) # Full response vector, not one selected scalar.
            for slot in range(1,10001):
                aid=allocation_id(fid,slot);cfg=bundle.configuration(slot)
                if cfg['parameters'] is None:
                    rows.append({'allocation_id':aid,'slot':slot,'status':'missing_reference'});continue
                if set(cfg['expected'])!=outputs:
                    rows.append({'allocation_id':aid,'slot':slot,'status':'incomplete_reference_metrics','missing_metrics':sorted(outputs-set(cfg['expected']))});continue
                try:
                    r=bundle.validate(slot)
                    ok=r['passed'] is True and r['grade']>=95 and all(x['passed'] for x in r['checks'].values())
                    rows.append({'allocation_id':aid,'slot':slot,'family_id':fid,'input_hash':r['input_hash'],'reference_hash':r['reference_hash'],'output_hash':r['output_hash'],'grade':r['grade'],'checks':r['checks'],'status':'passed' if ok else 'failed_grade_or_reference'})
                except Exception as exc:_eda_handled_error(exc);rows.append({'allocation_id':aid,'slot':slot,'status':'execution_failure','error_type':type(exc).__name__})
            status='supplied_reference_passed' if all(x['status']=='passed' for x in rows) and len(rows)==10000 else 'partial_or_failed'
        except Exception as exc:
            if directory.exists():status='blocked_invalid_release'
            failure={'error_type':type(exc).__name__,'reason':_eda_handled_error(exc)[:200]}
        folder=dest/fid;folder.mkdir()
        out=folder/'qualification.jsonl.gz'
        with gzip.open(out,'wt',compresslevel=3) as fp:
            for row in rows:fp.write(json.dumps(row,separators=(',',':'),allow_nan=False)+'\n')
        passed=sum(x['status']=='passed' for x in rows)
        family={'family_id':fid,'status':status,'passed':passed,'missing_or_failed':10000-passed,'minimum_grade':min((x['grade'] for x in rows if x['status']=='passed'),default=None),'receipt':receipt,'failure':failure,'evidence_sha256':hashlib.sha256(out.read_bytes()).hexdigest(),'elapsed_s':time.monotonic()-start}
        (folder/'summary.json').write_text(json.dumps(family,indent=2));family_rows.append(family)
    result={'family_total':18,'target_slots':180000,'supplied_reference_passed':sum(x['passed'] for x in family_rows),'remaining':180000-sum(x['passed'] for x in family_rows),'fully_passing_families':sum(x['status']=='supplied_reference_passed' for x in family_rows),'families':family_rows,'qualification':'Local trusted authorized release and supplied independent fixtures; not automatic foundry/industry certification'}
    (dest/'summary.json').write_text(json.dumps(result,indent=2));return result

@_eda_instrument("upgrade077.exact_intake.main")
def main() -> 'int':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('release_root');p.add_argument('trust_policy');p.add_argument('output');a=p.parse_args();r=qualify(a.release_root,a.trust_policy,a.output);print(json.dumps(r,indent=2));return int(r['remaining']>0)
if __name__=="__main__":
    raise SystemExit(_eda_run_cli(main))
