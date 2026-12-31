"""Repair the single physically continuous reference type after strict integer
checks exposed two roundoff mismatches. Recompile, rerun, and replace all 20
affected source modules; preserve and verify the exact bytes of every other
already-executed module. No solver input or previous input hash changes.
"""
import collections,hashlib,json,pathlib,sys,zipfile
from generate_model_modules import TEMPLATE
from eda.catalog import DATA
from eda.module_runtime import expected_binding
from eda import __version__
root=pathlib.Path(__file__).resolve().parent
archive=root.parent/'outputs/EDA_80K_Python_Model_Modules_010_Model_First.zip'
evidence=root/'reports/model_modules_010_evidence.jsonl'
summary=root/'reports/model_modules_010_summary.json'
assert archive.exists() and summary.exists(), "Wait for original generator"
affected={}
for line in (DATA/'model_configuration_design_trace.jsonl').open():
 r=json.loads(line)
 if (r['family_id'],r['profile_id'])==('D14-F02','P06'):
  aid=r['model_allocation_id'];status,p,e=expected_binding(r)
  assert type(e['phase_shift_cells']) is float
  src=TEMPLATE.format(aid=aid,fid=r['family_id'],status=status,record=r,parameters=p,expected=e,revision=__version__)
  path='eda_python/model_files/'+aid.lower().replace('-','_')+'.py'
  ns={'__name__':'model_files.'+aid.lower().replace('-','_')};exec(compile(src,path,'exec'),ns)
  checked=ns['validate']()
  assert checked['passed'] is True
  affected[path]=(src.encode(),{**checked,'file':path,'source_sha256':hashlib.sha256(src.encode()).hexdigest()})
assert len(affected)==20
counts=collections.Counter();seen=set();changed=0
temporary=archive.with_suffix('.repaired.zip');tmp_evidence=evidence.with_suffix('.repaired.jsonl')
with zipfile.ZipFile(archive) as old,zipfile.ZipFile(temporary,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=4) as new,evidence.open() as prior,tmp_evidence.open('w') as out:
 new.writestr('eda_python/model_files/__init__.py',old.read('eda_python/model_files/__init__.py'))
 for line in prior:
  row=json.loads(line);path=row['file'];src=old.read(path)
  assert hashlib.sha256(src).hexdigest()==row['source_sha256']
  if path in affected:
   src,replacement=affected[path];assert row['input_hash']==replacement['input_hash'];row=replacement;changed+=1
  assert row['passed'] is not False,(row['allocation_id'],row['checks'])
  new.writestr(path,src)
  assert row['allocation_id'] not in seen;seen.add(row['allocation_id'])
  counts['contract_pass']+=1;counts[row['status']]+=1
  counts['numerical_pass' if row['passed'] is True else 'numerical_not_run']+=1
  if row['status']!='blocked_missing_solver':counts['custom_input_execution_available']+=1
  out.write(json.dumps(row,separators=(',',':'),allow_nan=False)+'\n')
assert len(seen)==80000 and changed==20
with zipfile.ZipFile(temporary) as z:assert len(z.namelist())==80001 and z.testzip() is None
temporary.replace(archive);tmp_evidence.replace(evidence)
result=dict(counts,unique_configurations_numerically_passed=counts['numerical_pass'],model_python_files=len(seen),archive_integrity='passed',qualification='not_qualified',revision=__version__,note='20 continuous phase-shift references recompiled and rerun with float expected values; all other initially run source bytes checked against original hashes; all 80,000 modules retained.')
summary.write_text(json.dumps(result,indent=2))
print(json.dumps(result,indent=2))
