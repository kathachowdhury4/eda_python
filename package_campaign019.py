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
evidence.extend(ROOT/p for p in ('FAMILY_GRID_019.md','reports/family_grid_4m_validation_019.json','reports/family_grid_4m_traceability_019.csv','reports/audit019.log','reports/grade95_cumulative019.json','reports/grade95_family_matrix019.csv','reports/regression019.log','reports/simulation_project019_tests.log','reports/simulation_demo019.log','reports/simulation_mechanical019.json','reports/campaign019.log','data/family_grid_duplicate_repairs.json'))
pack(OUT/'EDA_400_Family_4M_Source_Checkpoint_019.zip',source)
pack(OUT/'EDA_76657_Incremental_Validation_Evidence_019.zip',evidence)
(OUT/'EDA_4M_95_Grade_Validation_Report_019.md').write_bytes((ROOT/'FAMILY_GRID_019.md').read_bytes())
(OUT/'EDA_400_Family_95_Grade_Matrix_019.csv').write_bytes((ROOT/'reports/grade95_family_matrix019.csv').read_bytes())
