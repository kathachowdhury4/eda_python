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
evidence.extend(ROOT/p for p in ('FAMILY_GRID_020.md','reports/family_grid_4m_validation_020.json','reports/family_grid_4m_traceability_020.csv','reports/audit020.log','reports/grade95_cumulative020.json','reports/grade95_family_matrix020.csv','reports/regression020.log','reports/project019_regression020.log','reports/project_import020_tests.log','reports/l_prism020.log','reports/campaign020.log','reports/original020_candidate_rows.jsonl','reports/original_profile020_evidence.jsonl','reports/original020_summary.json','reports/original_modules020.zip','data/family_grid_duplicate_repairs.json'))
pack(OUT/'EDA_400_Family_4M_Source_Checkpoint_020.zip',source)
pack(OUT/'EDA_49635_Incremental_Validation_Evidence_020.zip',evidence)
(OUT/'EDA_4M_95_Grade_Validation_Report_020.md').write_bytes((ROOT/'FAMILY_GRID_020.md').read_bytes())
(OUT/'EDA_400_Family_95_Grade_Matrix_020.csv').write_bytes((ROOT/'reports/grade95_family_matrix020.csv').read_bytes())
