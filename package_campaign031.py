from package_family_grid_013 import ROOT,pack
OUT=ROOT.parent.parent/'deliverables'
source=[]
for p in sorted(ROOT.rglob('*')):
    if not p.is_file() or any(x in p.relative_to(ROOT).parts for x in ('__pycache__','.pytest_cache','workspace','.venv','.git')) or p.suffix in ('.db','.pyc','.wal','.shm','.tmp') or p.name in ('CHECKPOINT_SHA256.json','archive031.log'):continue
    if 'family_grid_campaign017' in p.relative_to(ROOT).parts:continue
    if p.suffix=='.gz' and p.parent.name.startswith(('family_grid_attempt','expansion500k_attempt','family_grid_extended014','family_grid_resume015','family_grid_resume016')):continue
    source.append(p)
evidence=[ROOT/'FAMILY_GRID_031.md',ROOT/'EDA_BRD_23_Domain_Extension_031.md',*(ROOT/'reports').glob('*031*.log'),*(ROOT/'reports').glob('competitor_gap_register031.*'),*(ROOT/'tests').glob('test_*031.py'),*(ROOT/'eda'/x for x in ('cooling_channel031.py','workflow031.py','integration031.py','project_clients031.py','decomposition031.py','brd_digital031.py','brd_optical031.py','brd_schematic031.py','web.py','desktop.py')),*(ROOT/'reports'/x for x in ('brd_23_domain_trace031.csv','family_grid_4m_validation_026.json','grade95_family_matrix026.csv','grade95_cumulative026.json','competitor_scope023.json'))]
evidence=[p for p in evidence if p.name!='archive031.log']
pack(OUT/'EDA_400_Family_4M_Source_Checkpoint_031.zip',source)
pack(OUT/'EDA_Capability_Verification_Evidence_031.zip',evidence)
(OUT/'EDA_Coding_Validation_Report_031.md').write_bytes((ROOT/'FAMILY_GRID_031.md').read_bytes())
