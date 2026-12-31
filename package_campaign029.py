from package_family_grid_013 import ROOT,pack
OUT=ROOT.parent.parent/'deliverables'
source=[]
for p in sorted(ROOT.rglob('*')):
    if not p.is_file() or any(x in p.relative_to(ROOT).parts for x in ('__pycache__','.pytest_cache','workspace','.venv','.git')) or p.suffix in ('.db','.pyc','.wal','.shm','.tmp') or p.name in ('CHECKPOINT_SHA256.json','package029.log'):continue
    if 'family_grid_campaign017' in p.relative_to(ROOT).parts:continue
    if p.suffix=='.gz' and p.parent.name.startswith(('family_grid_attempt','expansion500k_attempt','family_grid_extended014','family_grid_resume015','family_grid_resume016')):continue
    source.append(p)
evidence=[ROOT/'FAMILY_GRID_029.md',ROOT/'EDA_BRD_23_Domain_Extension_029.md',*(ROOT/'reports').glob('*029*.log'),*(ROOT/'reports').glob('competitor_gap_register029.*'),*(ROOT/'tests').glob('test_*029.py'),*(ROOT/'tests').glob('test_*028.py'),*(ROOT/'eda'/x for x in ('mesh_material029.py','brep_assembly029.py','digital_project029.py','spice_project029.py','automotive_loop029.py','automotive_simulation.py','native/mil_limiter.c','engineering_project.py')),*(ROOT/'reports'/x for x in ('brd_23_domain_trace029.csv','automotive028_final.log','family_grid_4m_validation_026.json','grade95_family_matrix026.csv','grade95_cumulative026.json','competitor_scope023.json'))]
evidence=[p for p in evidence if p.name!='package029.log']
pack(OUT/'EDA_400_Family_4M_Source_Checkpoint_029.zip',source)
pack(OUT/'EDA_Capability_Verification_Evidence_029.zip',evidence)
(OUT/'EDA_Coding_Validation_Report_029.md').write_bytes((ROOT/'FAMILY_GRID_029.md').read_bytes())
