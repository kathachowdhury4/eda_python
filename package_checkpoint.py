"""Create a fresh ZIP; no workspace DB, cache, secrets, or virtual environment included."""
import pathlib,zipfile,hashlib,sys,json
ROOT=pathlib.Path(__file__).resolve().parent
def package(destination):
    dest=pathlib.Path(destination).resolve();dest.parent.mkdir(parents=True,exist_ok=True)
    if dest.exists():raise FileExistsError("Choose a new checkpoint filename")
    include=[p for p in ROOT.rglob("*") if p.is_file() and not any(x in p.relative_to(ROOT).parts for x in ("__pycache__","workspace",".venv",".git")) and p.suffix not in (".db",".pyc",".wal",".shm") and p.name!="CHECKPOINT_SHA256.json"]
    manifest={p.relative_to(ROOT).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in include}
    with zipfile.ZipFile(dest,"x",compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for p in include:z.write(p,"eda_python/"+p.relative_to(ROOT).as_posix())
        z.writestr("eda_python/CHECKPOINT_SHA256.json",json.dumps(manifest,indent=2))
    with zipfile.ZipFile(dest) as z:
        assert z.testzip() is None
        for p,h in manifest.items():assert hashlib.sha256(z.read("eda_python/"+p)).hexdigest()==h
    print(dest, dest.stat().st_size, len(include))
if __name__=="__main__":package(sys.argv[1])
