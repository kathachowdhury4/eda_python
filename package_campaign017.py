from package_family_grid_013 import ROOT,pack
from pathlib import Path
OUT=ROOT.parent.parent/'deliverables';OUT.mkdir(exist_ok=True)
source=[];evidence=[]
for p in sorted(ROOT.rglob('*')):
    if not p.is_file() or any(x in p.relative_to(ROOT).parts for x in ('__pycache__','.pytest_cache','workspace','.venv','.git')) or p.suffix in ('.db','.pyc','.wal','.shm','.tmp') or p.name=='CHECKPOINT_SHA256.json':continue
    parts=p.relative_to(ROOT).parts
    if 'family_grid_campaign017' in parts:
        if not any(x.startswith('.') for x in parts):evidence.append(p)
        continue
    if p.suffix=='.gz' and p.parent.name.startswith(('family_grid_attempt','expansion500k_attempt','family_grid_extended014','family_grid_resume015','family_grid_resume016')):
        if p.parent.name=='family_grid_resume016':evidence.append(p)
        continue
    source.append(p)
evidence.extend(sorted((ROOT/'reports/family_grid_resume016').glob('*.json')))
evidence.extend(ROOT/p for p in ('FAMILY_GRID_017.md','reports/family_grid_4m_validation_017.json','reports/family_grid_4m_traceability_017.csv','reports/audit017.log','reports/regression017.log','reports/test_campaign017.log','reports/test_compact_campaign017.log','reports/campaign017.log','data/family_grid_duplicate_repairs.json'))
pack(OUT/'EDA_400_Family_4M_Source_Checkpoint_017.zip',source)
pack(OUT/'EDA_449082_Incremental_Validation_Evidence_017.zip',evidence)
(OUT/'EDA_4M_Model_Validation_Report_017.md').write_bytes((ROOT/'FAMILY_GRID_017.md').read_bytes())
