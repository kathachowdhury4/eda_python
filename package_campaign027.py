from package_family_grid_013 import ROOT,pack
OUT=ROOT.parent.parent/'deliverables'
source=[]
for p in sorted(ROOT.rglob('*')):
    if not p.is_file() or any(x in p.relative_to(ROOT).parts for x in ('__pycache__','.pytest_cache','workspace','.venv','.git')) or p.suffix in ('.db','.pyc','.wal','.shm','.tmp') or p.name in ('CHECKPOINT_SHA256.json','package027.log'):continue
    if 'family_grid_campaign017' in p.relative_to(ROOT).parts:continue
    if p.suffix=='.gz' and p.parent.name.startswith(('family_grid_attempt','expansion500k_attempt','family_grid_extended014','family_grid_resume015','family_grid_resume016')):continue
    source.append(p)
evidence=[ROOT/'FAMILY_GRID_027.md',*(ROOT/'reports').glob('*027*.log'),*(ROOT/'reports').glob('competitor_gap_register027.*'),*(ROOT/'tests').glob('test_*027.py'),*(ROOT/'eda'/x for x in ('pressure_cooling_project.py','quadratic_thermal_project.py','advanced_mesh_project.py','engineering_project.py')),*(ROOT/'reports'/x for x in ('family_grid_4m_validation_026.json','grade95_family_matrix026.csv','grade95_cumulative026.json','competitor_scope023.json'))]
evidence=[p for p in evidence if p.name!='package027.log']
pack(OUT/'EDA_400_Family_4M_Source_Checkpoint_027.zip',source)
pack(OUT/'EDA_Capability_Verification_Evidence_027.zip',evidence)
(OUT/'EDA_Coding_Validation_Report_027.md').write_bytes((ROOT/'FAMILY_GRID_027.md').read_bytes())
