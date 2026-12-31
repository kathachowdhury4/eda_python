"""Batch-run all supplied versioned exact compact-model bundles.

This is a reference-comparison workflow, not a source-authenticity certification.
Missing, invalid, or failing release decks remain unaccepted. Test-only
fixtures are excluded from ordinary execution.
"""
from typing import Any as _EDAAny
from eda.architecture import handled_error as _eda_handled_error
from eda.observability import instrument as _eda_instrument
from eda.architecture import run_cli as _eda_run_cli
from pathlib import Path
import argparse, gzip, hashlib, json, os
from .compact_grid import CompactGridBundle
from .compact_provider import BLOCKED_FAMILIES
from .spec import require

def evaluate_manifest(manifest: '_EDAAny', base: '_EDAAny', destination: '_EDAAny', *, allow_test_only: 'bool'=False) -> 'dict[str, _EDAAny]':
    require(isinstance(manifest,dict) and set(manifest)=={'schema_version','bundles'} and manifest['schema_version']==1,'Compact campaign manifest schema')
    require(isinstance(manifest['bundles'],list) and len(manifest['bundles'])<=18,'Bundle list')
    entries={}
    for entry in manifest['bundles']:
        require(isinstance(entry,dict) and set(entry)=={'family_id','file','approved_bundle_digest'},'Bundle entry schema')
        fid=entry['family_id']
        require(fid in BLOCKED_FAMILIES and fid not in entries,'Unknown or duplicate family')
        require(isinstance(entry['file'],str) and entry['file'].strip(),'Bundle file')
        digest=entry['approved_bundle_digest']
        require(isinstance(digest,str) and len(digest)==64 and all(c in '0123456789abcdef' for c in digest),'Pinned lowercase SHA256')
        entries[fid]=entry
    base=Path(base).resolve(); destination=Path(destination)
    destination.mkdir(parents=True,exist_ok=True)
    families=[]
    for fid in sorted(BLOCKED_FAMILIES):
        row={'family_id':fid,'allocated':10000,'supplied':0,'passed':0,'failed':0,'blocked':10000,'status':'missing_bundle'}
        if fid in entries:
            e=entries[fid]
            try:
                p=(base/e['file']).resolve()
                require(p.is_relative_to(base),'Bundle must be inside manifest folder')
                bundle=CompactGridBundle.load(p,e['approved_bundle_digest'])
                require(bundle.family_id==fid,'Bundle family mismatch')
                inv=bundle.inventory()
                labels=str(inv['source'])+' '+inv['version']
                require(allow_test_only or not any(x in labels.lower() for x in ('test-only','test_only','synthetic-test')),'Test-only deck excluded')
                row.update(supplied=inv['fixture_slots'],blocked=inv['missing_slots'],status='supplied_reference_comparison',bundle_digest=inv['bundle_digest'],version=inv['version'])
                tmp=destination/f'.{fid}.tmp'; final=destination/f'{fid}.jsonl.gz'
                with gzip.open(tmp,'wt',compresslevel=3) as stream:
                    for slot in range(1,10001):
                        cfg=bundle.configuration(slot)
                        if cfg['parameters'] is None:continue
                        try: v=bundle.validate(slot)
                        except Exception as exc:v={'id':cfg['id'],'family_id':fid,'passed':False,'error':f'{type(exc).__name__}: {_eda_handled_error(exc)[:300]}'}
                        row['passed' if v.get('passed') is True else 'failed']+=1
                        stream.write(json.dumps(v,allow_nan=False,separators=(',',':'))+'\n')
                os.replace(tmp,final);row['evidence_sha256']=hashlib.sha256(final.read_bytes()).hexdigest()
            except Exception as e:
                row.update(status='rejected_bundle',error=f'{type(e).__name__}: {_eda_handled_error(e)[:300]}',supplied=0,passed=0,failed=0,blocked=10000)
        require(row['passed']+row['failed']+row['blocked']==row['allocated'],'Compact count invariant')
        families.append(row)
    summary={'total_allocated':180000,'supplied_reference_passes':sum(r['passed'] for r in families),'failed':sum(r['failed'] for r in families),'blocked':sum(r['blocked'] for r in families),'qualification':'supplied_reference_only_not_authenticity_or_foundry_qualification','families':families}
    tmp=destination/'.summary.tmp';tmp.write_text(json.dumps(summary,indent=2));os.replace(tmp,destination/'summary.json')
    return summary

@_eda_instrument("compact_campaign.main")
def main(argv: '_EDAAny'=None) -> 'int':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('manifest');p.add_argument('output');a=p.parse_args(argv)
    manifest=Path(a.manifest);result=evaluate_manifest(json.loads(manifest.read_text()),manifest.parent,a.output)
    print(json.dumps(result,indent=2));return int(result['failed']+result['blocked']>0)
if __name__=="__main__":
    raise SystemExit(_eda_run_cli(main))
