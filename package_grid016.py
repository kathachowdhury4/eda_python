"""Package source and separately verified incremental case evidence."""
from package_family_grid_013 import ROOT,pack
from pathlib import Path
import json
OUT=ROOT.parent.parent/'deliverables';OUT.mkdir(exist_ok=True)
source=[];evidence=[]
for p in sorted(ROOT.rglob('*')):
    if not p.is_file() or any(x in p.relative_to(ROOT).parts for x in ('__pycache__','.pytest_cache','workspace','.venv','.git')) or p.suffix in ('.db','.pyc','.wal','.shm','.tmp') or p.name=='CHECKPOINT_SHA256.json':continue
    if p.suffix=='.gz' and p.parent.name.startswith(('family_grid_attempt','expansion500k_attempt','family_grid_extended014','family_grid_resume015','family_grid_resume016')):
        if p.parent.name=='family_grid_resume016':evidence.append(p)
    else:source.append(p)
evidence.extend(sorted((ROOT/'reports/family_grid_resume016').glob('*.json')))
evidence.extend(ROOT/p for p in ('FAMILY_GRID_016.md','reports/family_grid_4m_validation_016.json','reports/family_grid_4m_traceability_016.csv','reports/audit016.log','reports/test_resume016.log','reports/repair016.log','reports/resume016_progress.log','data/family_grid_duplicate_repairs.json'))
pack(OUT/'EDA_400_Family_4M_Source_Checkpoint_016.zip',source)
pack(OUT/'EDA_96000_Incremental_Validation_Evidence_016.zip',evidence)
(OUT/'EDA_4M_Model_Validation_Report_016.md').write_bytes((ROOT/'FAMILY_GRID_016.md').read_bytes())
