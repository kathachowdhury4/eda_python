from package_family_grid_013 import ROOT,pack
OUT=ROOT.parent.parent/'deliverables'
source=[]
for p in sorted(ROOT.rglob('*')):
    if not p.is_file() or any(x in p.relative_to(ROOT).parts for x in ('__pycache__','.pytest_cache','workspace','.venv','.git')) or p.suffix in ('.db','.pyc','.wal','.shm','.tmp') or p.name in ('CHECKPOINT_SHA256.json','archive030.log'):continue
    if 'family_grid_campaign017' in p.relative_to(ROOT).parts:continue
    if p.suffix=='.gz' and p.parent.name.startswith(('family_grid_attempt','expansion500k_attempt','family_grid_extended014','family_grid_resume015','family_grid_resume016')):continue
    source.append(p)
evidence=[ROOT/'FAMILY_GRID_030.md',ROOT/'EDA_BRD_23_Domain_Extension_030.md',*(ROOT/'reports').glob('*030*.log'),*(ROOT/'reports').glob('competitor_gap_register030.*'),*(ROOT/'tests').glob('test_*030.py'),*(ROOT/'eda'/x for x in ('package_layout030.py','physical_signoff030.py','field_models030.py','rf_analysis030.py','fpga_dft030.py','vehicle_interfaces030.py','reliability030.py')),*(ROOT/'reports'/x for x in ('brd_23_domain_trace030.csv','family_grid_4m_validation_026.json','grade95_family_matrix026.csv','grade95_cumulative026.json','competitor_scope023.json'))]
evidence=[p for p in evidence if p.name!='archive030.log']
pack(OUT/'EDA_400_Family_4M_Source_Checkpoint_030.zip',source)
pack(OUT/'EDA_Capability_Verification_Evidence_030.zip',evidence)
(OUT/'EDA_Coding_Validation_Report_030.md').write_bytes((ROOT/'FAMILY_GRID_030.md').read_bytes())
