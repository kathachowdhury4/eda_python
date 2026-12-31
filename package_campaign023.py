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
evidence.extend(ROOT/p for p in ('FAMILY_GRID_023.md','reports/family_grid_4m_validation_023.json','reports/family_grid_4m_traceability_023.csv','reports/audit023.log','reports/grade95_cumulative023.json','reports/grade95_family_matrix023.csv','reports/regression023.log','reports/cylindrical023_tests.log','reports/3d023_tests.log','reports/all3d023_tests.log','reports/dynamics023_tests.log','reports/electrostatic023_tests.log','reports/radiation024_tests.log','reports/campaign022.log','reports/campaign023.log','reports/original022_candidate_rows.jsonl','reports/original_profile022_evidence.jsonl','reports/original022_summary.json','reports/original_modules022.zip','reports/replay_original022_onto023.log','reports/competitor_gap_register023.csv','reports/competitor_scope023.json','data/family_grid_duplicate_repairs.json'))
pack(OUT/'EDA_400_Family_4M_Source_Checkpoint_023.zip',source)
pack(OUT/'EDA_27579_Incremental_Validation_Evidence_023.zip',evidence)
(OUT/'EDA_4M_95_Grade_Validation_Report_023.md').write_bytes((ROOT/'FAMILY_GRID_023.md').read_bytes())
(OUT/'EDA_400_Family_95_Grade_Matrix_023.csv').write_bytes((ROOT/'reports/grade95_family_matrix023.csv').read_bytes())
