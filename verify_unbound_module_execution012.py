"""Numerically exercise every unbound implemented configuration surface with
the family's already independently verified nominal fixture. This is an API
execution/reference test, NOT a new independent profile-specific configuration.
Each execution uses the exact generated source bytes; no result is manufactured
by copying the baseline result. Current open profiles remain unbound.
"""
import collections,hashlib,json,logging,math,pathlib
from eda.catalog import DATA
from eda.models import MODELS
from eda.module_runtime import expected_binding
from generate_model_modules import TEMPLATE
from eda import __version__
ROOT=pathlib.Path(__file__).resolve().parent
R=ROOT/'reports'
logging.disable(logging.CRITICAL)
counts=collections.Counter()
with (DATA/'model_configuration_design_trace.jsonl').open() as design,(R/'model_custom_numerical_execution012.jsonl').open('w') as out:
 for line in design:
  r=json.loads(line);status,p,e=expected_binding(r)
  if status!='unbound_configuration':continue
  fid=r['family_id'];aid=r['model_allocation_id'];m=MODELS[fid]
  source=TEMPLATE.format(aid=aid,fid=fid,status=status,record=r,parameters=p,expected=e,revision=__version__).encode()
  try:
   ns={'__name__':'model_files.'+aid.lower().replace('-','_')};exec(compile(source,aid+'.py','exec'),ns)
   # Full nominal input is specified at this module's public custom solve port.
   run=ns['solve_custom'](m.parameters())
   metrics=run['result']['metrics'];checks={}
   for k,ref in m.reference.items():
    actual=metrics[k]
    ok=math.isclose(actual,ref,rel_tol=m.rtol,abs_tol=m.atol) if type(ref) is float and type(actual) in (int,float) else actual==ref
    checks[k]=dict(actual=actual,expected=ref,passed=bool(ok))
   passed=all(x['passed'] for x in checks.values());counts['pass' if passed else 'fail']+=1
   out.write(json.dumps(dict(allocation_id=aid,family_id=fid,profile_status=status,passed=passed,checks=checks,rtol=m.rtol,atol=m.atol,input_hash=run['input_hash'],output_hash=run['output_hash'],source_sha256=hashlib.sha256(source).hexdigest(),scope="repeated nominal family reference, numerical API execution only, not a distinct profile validation"),separators=(',',':'),allow_nan=False)+'\n')
  except Exception as exc:
   counts['fail']+=1
   out.write(json.dumps(dict(allocation_id=aid,family_id=fid,passed=False,error=type(exc).__name__+': '+str(exc)))+'\n')
  if sum(counts.values())%1000==0:print(dict(counts),flush=True)
summary=dict(counts,checked=sum(counts.values()),qualification='not_qualified',distinct_configuration_count_increment=0,scope='Repeated family nominal reference for unbound Python module API execution. Does not validate allocated profile.')
(R/'model_custom_numerical_execution012_summary.json').write_text(json.dumps(summary,indent=2))
print(json.dumps(summary,indent=2))
raise SystemExit(bool(counts['fail']))
