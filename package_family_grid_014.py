"""Verify complete source and incremental evidence archives for checkpoint 014."""
from package_family_grid_013 import ROOT,OUT,pack
def main():
    source=[];evidence=[]
    for p in sorted(ROOT.rglob("*")):
        if not p.is_file() or any(x in p.relative_to(ROOT).parts for x in ("__pycache__","workspace",".venv",".git")) or p.suffix in (".db",".pyc",".wal",".shm",".tmp"):continue
        if p.name=="CHECKPOINT_SHA256.json":continue
        if p.suffix==".gz" and p.parent.name.startswith(("family_grid_attempt","expansion500k_attempt","family_grid_extended014")):
            if p.parent.name=="family_grid_extended014":evidence.append(p)
        else:source.append(p)
    evidence+=[p for p in (ROOT/"reports/family_grid_extended014").glob("*.json")]
    evidence+=[ROOT/"FAMILY_GRID_014.md",ROOT/"reports/extension014_progress.log",ROOT/"reports/regression014.log"]
    pack(OUT/"EDA_400_Family_4M_Source_Checkpoint_014.zip",source)
    pack(OUT/"EDA_58800_Extension_Validation_Evidence_014.zip",evidence)
if __name__=="__main__":main()
