"""Execute U085 acceptance cases and write the exact 1,000-point traceable register."""
import json, math, time
from pathlib import Path
import numpy as np
from eda.upgrade083.project import dispatch
from eda.upgrade085.project import OPS
from eda.upgrade085.cases import cases
from eda.upgrade085.open_requirements import open_rows

def evaluate(case):
    op=case['operation'];domain,fn=OPS[op]
    result=dict(case,domain=domain,code=f'{fn.__module__.replace(".","/")}.py::{op}',priority='P1')
    try:
        actual=dispatch({'kind':'coverage85','parameters':{'operation':op,'parameters':case['parameters']}})['result']
        a=np.asarray(actual,float);b=np.asarray(case['expected'],float)
        if a.shape!=b.shape or not np.isfinite(a).all():raise ValueError('Output shape or nonfinite mismatch')
        scale=max(float(np.linalg.norm(b.ravel())),1e-30)
        err=float(np.linalg.norm((a-b).ravel())/scale)
        # Exact-zero reference requires absolute tolerance, never a loose relative grade.
        if np.all(b==0):err=float(np.linalg.norm(a.ravel()))
        passed=err<=1e-7
        result.update(actual=actual,grade=max(0.,100*(1-err)),status='Verified scoped' if passed else 'Failed',evidence=f'Analytic benchmark; normalized error {err:.3g}; threshold 1e-7')
    except Exception as e:
        result.update(actual=None,grade=0.,status='Failed',evidence=f'{type(e).__name__}: {e}')
    return result

def main():
    start=time.monotonic();rows=[evaluate(c) for c in cases()]+open_rows()
    assert len(rows)==1000 and len({r['id'] for r in rows})==1000
    counts={s:sum(r['status']==s for r in rows) for s in sorted({r['status'] for r in rows})}
    summary=dict(counts=counts,operations=len(OPS),elapsed_seconds=round(time.monotonic()-start,3),
        scope='Analytic benchmark cases, not foundry or 4M model certification')
    dest=Path('reports/upgrade085');dest.mkdir(parents=True,exist_ok=True)
    (dest/'register.json').write_text(json.dumps(rows,indent=2,allow_nan=False))
    (dest/'summary.json').write_text(json.dumps(summary,indent=2))
    print(json.dumps(summary));print([(r['id'],r['operation'],r['evidence'],r['expected'],r['actual']) for r in rows if r['status']=='Failed'])
    return int(counts.get('Failed',0)>0)
if __name__=='__main__':raise SystemExit(main())
