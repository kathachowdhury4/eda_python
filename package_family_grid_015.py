"""Versioned source/evidence packaging; earlier artifacts are not overwritten."""
from package_family_grid_013 import ROOT,pack,digest
from pathlib import Path
OUT=Path('/mnt/data/eda_checkpoint_015')
OUT.mkdir(exist_ok=True)
source=[];evidence=[]
for p in sorted(ROOT.rglob('*')):
    if not p.is_file() or any(x in p.relative_to(ROOT).parts for x in ('__pycache__','.pytest_cache','workspace','.venv','.git')) or p.suffix in ('.db','.pyc','.wal','.shm','.tmp') or p.name=='CHECKPOINT_SHA256.json':continue
    if p.suffix=='.gz' and p.parent.name.startswith(('family_grid_attempt','expansion500k_attempt','family_grid_extended014','family_grid_resume015')):
        if p.parent.name=='family_grid_resume015':evidence.append(p)
    else:source.append(p)
evidence.extend(sorted((ROOT/'reports/family_grid_resume015').glob('*.json')))
evidence.extend(ROOT/p for p in ('FAMILY_GRID_015.md','reports/original_reconciliation015.jsonl','reports/reconciliation015.json','reports/family_grid_4m_validation_015.json','reports/family_grid_4m_traceability_015.csv','reports/regression015.log','reports/audit015.log','reports/resume015_progress.log'))
pack(OUT/'EDA_400_Family_4M_Source_Checkpoint_015.zip',source)
pack(OUT/'EDA_68640_Incremental_Validation_Evidence_015.zip',evidence)
report=OUT/'EDA_4M_Model_Validation_Report_015.md';report.write_bytes((ROOT/'FAMILY_GRID_015.md').read_bytes())
checks=OUT/'EDA_Checkpoint_015_SHA256.txt'
checks.write_text(''.join(f'{digest(p)}  {p.name}\n' for p in sorted(OUT.iterdir()) if p.is_file() and p!=checks))
