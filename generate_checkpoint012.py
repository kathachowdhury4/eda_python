"""Incremental 80k module delivery: rerun new numerical reference cases,
compile and check every actual delivered module; execute each unbound or
blocked module's fail-closed validation. Prior numerical results are reused
only when exact source bytes and input binding match, preserving earlier
reference evidence. The physical and model solver kernels are unchanged.
"""
import collections,hashlib,json,logging,pathlib,zipfile
from generate_model_modules import TEMPLATE
from eda.catalog import DATA,hash_value
from eda.module_runtime import expected_binding
from eda.errors import UnsupportedError,ValidationError
from eda import __version__
ROOT=pathlib.Path(__file__).resolve().parent
R=ROOT/'reports'
prior=ROOT.parent/'outputs/EDA_80K_Python_Model_Modules_010_Model_First.zip'
destination=ROOT.parent/'outputs/EDA_80K_Python_Model_Modules_012_Model_Validation.zip'
prior_evidence=R/'model_modules_010_evidence.jsonl'
evidence=R/'model_modules_012_evidence.jsonl'
counts=collections.Counter();ids=set();hashes=set();negative=collections.Counter()
# Verify the core solver sources are unchanged from the saved 011 checkpoint.
baseline=ROOT.parent/'outputs/EDA_Python_Implementation_Checkpoint_011_95_Stage.zip'
with zipfile.ZipFile(baseline) as z:
 manifest=json.loads(z.read('eda_python/CHECKPOINT_SHA256.json'))
 for filename,digest in manifest.items():
  if not filename.startswith('eda/') or not filename.endswith('.py') or filename=='eda/campaign.py':continue
  assert hashlib.sha256((ROOT/filename).read_bytes()).hexdigest()==digest, filename
logging.disable(logging.CRITICAL)
with zipfile.ZipFile(prior) as old, zipfile.ZipFile(destination,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=4) as z, prior_evidence.open() as prev,(DATA/'model_configuration_design_trace.jsonl').open() as design,evidence.open('w') as report,(R/'model_fail_closed_012.jsonl').open('w') as rejection_report:
 z.writestr('eda_python/model_files/__init__.py',old.read('eda_python/model_files/__init__.py'))
 for line,previous_line in zip(design,prev):
  r=json.loads(line);previous=json.loads(previous_line);aid=r['model_allocation_id'];fid=r['family_id'];status,p,e=expected_binding(r)
  assert previous['allocation_id']==aid and aid not in ids
  filename=previous['file'];src=TEMPLATE.format(aid=aid,fid=fid,status=status,record=r,parameters=p,expected=e,revision=__version__).encode()
  source_digest=hashlib.sha256(src).hexdigest()
  ns={'__name__':'model_files.'+aid.lower().replace('-','_')};exec(compile(src,filename,'exec'),ns)
  contract=ns['validate'](numerical=False)
  assert contract['module_contract']=='passed' and contract['allocation_id']==aid
  if previous['passed'] is True:
   assert source_digest==previous['source_sha256'] and old.read(filename)==src
   assert p is not None and previous['input_hash']==hash_value(p)
   checked={k:v for k,v in previous.items() if k not in ('file','source_sha256')}
   counts['prior_numerical_preserved']+=1
  elif p is not None:
   checked=ns['validate']()
   assert checked['passed'] is True,(aid,checked.get('checks'))
   counts['new_numerical_pass']+=1
  else:
   checked=contract
   # Exercise actual source APIs; do not infer failure from status labels.
   try:ns['solve']()
   except UnsupportedError:default_rejected=True
   else:default_rejected=False
   try:ns['solve_custom']({})
   except (UnsupportedError if status=='blocked_missing_solver' else ValidationError):custom_rejected=True
   else:custom_rejected=False
   assert default_rejected and custom_rejected and checked['passed'] is None,aid
   # A negative check proves absence of fabricated solver output, not accuracy.
   rejection_report.write(json.dumps(dict(allocation_id=aid,family_id=fid,status=status,default_solve_rejected=default_rejected,incomplete_custom_rejected=custom_rejected,numerical_validation='not_executed',negative_validation='passed'))+'\n')
   negative[status]+=1
  counts[status]+=1;counts['contract_pass']+=1;ids.add(aid)
  if status!='blocked_missing_solver':counts['custom_input_execution_available']+=1
  if checked['passed'] is True:
   kh=(fid,checked['input_hash']);assert kh not in hashes,(aid,'duplicate valid parameters')
   hashes.add(kh);counts['numerical_pass']+=1
  else:counts['numerical_not_run']+=1
  z.writestr(filename,src)
  report.write(json.dumps({**checked,'file':filename,'source_sha256':source_digest},separators=(',',':'),allow_nan=False)+'\n')
  if len(ids)%10000==0:print('checked',len(ids),'numerical_pass',counts['numerical_pass'],'negative',sum(negative.values()),flush=True)
 assert len(ids)==80000
with zipfile.ZipFile(destination) as z:assert len(z.namelist())==80001 and z.testzip() is None
summary=dict(counts,model_python_files=len(ids),unique_configurations_numerically_passed=len(hashes),archive_integrity='passed',qualification='not_qualified',negative_validation=dict(negative),negative_validation_passed=sum(negative.values()),all_allocation_test_dispositions=80000)
assert summary['numerical_pass']+summary['negative_validation_passed']==80000
(R/'model_modules_012_summary.json').write_text(json.dumps(summary,indent=2))
print(json.dumps(summary,indent=2))
