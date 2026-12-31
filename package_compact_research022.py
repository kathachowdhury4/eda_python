"""Verified complete source archive plus separate incremental research evidence."""
from pathlib import Path
from package_family_grid_013 import ROOT,pack
OUT=ROOT.parent/"outputs";OUT.mkdir(exist_ok=True)
source=[];evidence=[]
for p in sorted(ROOT.rglob("*")):
    if not p.is_file() or any(x in p.relative_to(ROOT).parts for x in ("__pycache__",".pytest_cache","workspace",".venv",".git")) or p.suffix in (".db",".pyc",".wal",".shm",".tmp") or p.name=="CHECKPOINT_SHA256.json":continue
    parts=p.relative_to(ROOT).parts
    if ({"compact_research022","compact_research022_final"} & set(parts)) and p.suffix==".gz":
        if "compact_research022_final" in parts:evidence.append(p)
        continue
    if "family_grid_campaign017" in parts:continue
    if p.suffix==".gz" and p.parent.name.startswith(("family_grid_attempt","expansion500k_attempt","family_grid_extended014","family_grid_resume015","family_grid_resume016")):continue
    source.append(p)
evidence.extend((ROOT/"reports/compact_research022_final").glob("*.json"))
evidence.extend(ROOT/x for x in ("FAMILY_GRID_022.md","reports/compact_research022_final.log","reports/compact_research022_final_targeted.log","reports/regression022.log","reports/compact_research_family_matrix022.csv","data/compact_research_trace022.json"))
pack(OUT/"EDA_400_Family_4M_Source_Checkpoint_022.zip",source)
pack(OUT/"EDA_180000_Compact_Research_Validation_Evidence_022.zip",evidence)
(OUT/"EDA_4M_Coding_Completion_Checkpoint_022.md").write_bytes((ROOT/"FAMILY_GRID_022.md").read_bytes())
