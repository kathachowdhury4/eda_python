"""Dependency-free executable-line coverage (not branch coverage)."""
import sys,dis,types,unittest,json
from pathlib import Path
ROOT=Path('eda/upgrade085').resolve()
FILES={p.resolve() for p in ROOT.glob('*.py') if p.stem not in ('cases','open_requirements','__init__')}
hit={p:set() for p in FILES}
def trace(frame,event,arg):
    if event=='call':
        p=Path(frame.f_code.co_filename).resolve() if 'upgrade085/' in frame.f_code.co_filename else None
        if p not in hit:return None
        def local(f,e,a):
            if e=='line':hit[p].add(f.f_lineno)
            return local
        return local
    return None
def executable(code):
    lines={n for _,n in dis.findlinestarts(code) if n>0}
    for c in code.co_consts:
        if isinstance(c,types.CodeType):lines.update(executable(c)-{c.co_firstlineno})
    return lines
sys.settrace(trace)
try:result=unittest.TextTestRunner(verbosity=1).run(unittest.defaultTestLoader.discover('tests',pattern='test_upgrade085.py'))
finally:sys.settrace(None)
rows=[]
for p in sorted(FILES):
    possible=executable(compile(p.read_text(),str(p),'exec'));seen=possible & hit[p]
    rows.append(dict(file=p.name,executed=len(seen),executable=len(possible),uncovered=sorted(possible-seen)))
total=sum(r['executable'] for r in rows);seen=sum(r['executed'] for r in rows)
data=dict(method='Python trace line events vs compiler executable line table; not branch coverage',executed=seen,executable=total,line_pct=100*seen/total,files=rows,tests_run=result.testsRun,success=result.wasSuccessful())
Path('reports/upgrade085/coverage.json').write_text(json.dumps(data,indent=2));print(json.dumps(data))
raise SystemExit(not result.wasSuccessful())
