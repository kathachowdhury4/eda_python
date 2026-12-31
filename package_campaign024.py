from package_family_grid_013 import ROOT,pack
from pathlib import Path
import json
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
evidence.extend(ROOT/p for p in ('FAMILY_GRID_024.md','reports/family_grid_4m_validation_024.json','reports/family_grid_4m_traceability_024.csv','reports/audit024.log','reports/grade95_cumulative024.json','reports/grade95_family_matrix024.csv','reports/regression024.log','reports/frustum024_tests.log','reports/maxwell024_tests.log','reports/thermal_contact024_tests.log','reports/campaign024.log','reports/bind_original024.log','reports/original024_candidate_rows.jsonl','reports/original_profile024_evidence.jsonl','reports/original024_summary.json','reports/original_modules024.zip','reports/finalize_original024.log','reports/competitor_gap_register024.csv','reports/competitor_scope023.json','reports/demo024.log','reports/workbook024_check.log','data/family_grid_duplicate_repairs.json'))
summary=json.loads((ROOT/'reports/family_grid_4m_validation_024.json').read_text())
delta=summary['new_extension_distinct_validated']+summary['new_original_distinct_validated']
pack(OUT/'EDA_400_Family_4M_Source_Checkpoint_024.zip',source)
pack(OUT/f'EDA_{delta}_Incremental_Validation_Evidence_024.zip',evidence)
(OUT/'EDA_4M_95_Grade_Validation_Report_024.md').write_bytes((ROOT/'FAMILY_GRID_024.md').read_bytes())
(OUT/'EDA_400_Family_95_Grade_Matrix_024.csv').write_bytes((ROOT/'reports/grade95_family_matrix024.csv').read_bytes())
