"""Create separately verified source and detailed numerical evidence ZIPs."""
import pathlib,zipfile,hashlib,json,sys
ROOT=pathlib.Path(__file__).resolve().parent
OUT=ROOT.parent/'outputs'
def digest(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1<<20),b''):h.update(b)
    return h.hexdigest()
def pack(dest,paths,compresslevel=4):
    hashes={}
    with zipfile.ZipFile(dest,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=compresslevel) as z:
        for p in paths:
            name='eda_python/'+p.relative_to(ROOT).as_posix()
            hashes[name]=digest(p)
            z.write(p,name,compress_type=zipfile.ZIP_STORED if p.suffix=='.gz' else zipfile.ZIP_DEFLATED)
        z.writestr('SHA256_MANIFEST.json',json.dumps(hashes,indent=2))
        if 'Source' in dest.name:z.writestr('eda_python/CHECKPOINT_SHA256.json',json.dumps({k.removeprefix('eda_python/'):v for k,v in hashes.items()},indent=2))
    with zipfile.ZipFile(dest) as z:
        assert z.testzip() is None
        for name,h in hashes.items():
            sha=hashlib.sha256()
            with z.open(name) as b:
                for chunk in iter(lambda:b.read(1<<20),b''):sha.update(chunk)
            assert sha.hexdigest()==h,name
    print(dest,len(hashes),dest.stat().st_size,flush=True)
def main():
    source=[];evidence=[]
    for p in sorted(ROOT.rglob('*')):
        if not p.is_file() or any(x in p.relative_to(ROOT).parts for x in ('__pycache__','workspace','.venv','.git')) or p.suffix in ('.db','.pyc','.wal','.shm'):continue
        if p.name=='CHECKPOINT_SHA256.json':continue
        # Gzip row evidence is large and separately delivered, not silently dropped.
        if p.suffix=='.gz' and p.parent.name.startswith(('family_grid_attempt','expansion500k_attempt')):
            if p.parent.name!='expansion500k_attempt1':evidence.append(p)
        else:source.append(p)
    for p in (ROOT/'data/family_grid_duplicate_repairs.json',
              ROOT/'reports/family_grid_4m_validation_summary.json',
              ROOT/'reports/family_grid_4m_traceability_summary.csv',
              ROOT/'reports/diode_sweep_revalidation.jsonl'):
        evidence.append(p)
    pack(OUT/'EDA_400_Family_4M_Configuration_Source_Checkpoint_013.zip',source)
    if '--source-only' not in sys.argv:pack(OUT/'EDA_4M_Configuration_Numerical_Evidence_013.zip',evidence)
if __name__=='__main__':main()
