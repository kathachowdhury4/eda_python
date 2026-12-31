"""Fresh replay of the 19,755 U076 substitute bindings, no double counting.
Re-executes production kernels, compares the stored input and output digest,
numerical reference grade and physical checks; does not certify missing
original profile records or qualify external reference data.
"""
from typing import Any as _EDAAny
from eda.architecture import handled_error as _eda_handled_error
import concurrent.futures,hashlib,json,time
from pathlib import Path
from ..upgrade076.binding import bindings
from ..upgrade055.candidates import evaluate
from ..spec import require
def family(fid: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    rows=bindings(fid);fail=[];minimum=100.;mismatch=0;hashes=hashlib.sha256()
    for slot,row in sorted(rows.items()):
        try:
            proof=evaluate(fid,row['solver_checkpoint'],row['parameters']);grade=proof['grade'];minimum=min(minimum,grade)
            same=all(row.get(k)==proof[k] for k in ('actual_sha256','solver_output_sha256','reference_sha256'))
            mismatch+=not same
            passed=proof['status']=='passed' and grade>=95 and all(proof['physical_checks'].values())
            if not passed:fail.append(dict(slot=slot,reason='grade/physics',grade=grade))
            hashes.update(json.dumps([slot,proof['grade'],proof['solver_output_sha256'],passed],separators=(',',':')).encode())
        except Exception as e:fail.append(dict(slot=slot,reason=_eda_handled_error(e)))
    return dict(family=fid,attempted=len(rows),passed=len(rows)-len(fail),minimum_grade=minimum,digest_mismatches=mismatch,failures=fail,replay_sha256=hashes.hexdigest())
def run(output: '_EDAAny',workers: 'int'=6) -> 'dict[_EDAAny, _EDAAny]':
    start=time.monotonic();root=Path('reports/upgrade076/bindings');families=sorted(p.name for p in root.iterdir() if p.is_dir() and (p/'manifest.json').exists());require(len(families)==358,'Revised family inventory')
    rows=[]
    with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as pool:
        for i,r in enumerate(pool.map(family,families),1):
            rows.append(r)
            if i%50==0:print('Replayed families',i,flush=True)
    report=dict(families=len(rows),attempted=sum(r['attempted'] for r in rows),passed=sum(r['passed'] for r in rows),minimum_grade=min(r['minimum_grade'] for r in rows),digest_mismatches=sum(r['digest_mismatches'] for r in rows),elapsed_s=time.monotonic()-start,scope='fresh execution of revised U076 substitute bindings; not original historical profiles or independent industrial qualification',rows=rows)
    require(report['attempted']==19755,'Revised slot reconciliation');Path(output).write_text(json.dumps(report,indent=2,allow_nan=False));return report
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('output');p.add_argument('--workers',type=int,default=6);a=p.parse_args();r=run(a.output,a.workers)
    print(json.dumps({k:v for k,v in r.items() if k!='rows'}));raise SystemExit(r['passed']!=r['attempted'])
