"""Reproducible optional upstream install; explicit invocation, pinned archives."""
from typing import Any as _EDAAny
import argparse,hashlib,json,shutil,tarfile,tempfile,urllib.request
from pathlib import Path
from .catalog import ROOT,OSDI_MODELS,artifact,device
ASSETS={
 "osdi":("https://github.com/dwarning/VA-Models/releases/download/v2.2/VA-Models-osdilibs.tar.gz","79b4f34ee931bd64cffb7f0be46c48d331988981f6f20b783f9ee75ecac42487"),
 "code":("https://github.com/dwarning/VA-Models/releases/download/v2.2/VA-Models-code.tar.gz","d15b98e89c264ba71061bf99700029aa5d4746c0211bbe8f069af77e1340e3cf"),
 "tag":("https://github.com/dwarning/VA-Models/archive/refs/tags/v2.2.tar.gz","8e5271e8ba92b723d315e5bab96132b7ae7aa347c67e22c3880d2d825ad21174"),
}
def manifest() -> 'dict[str, _EDAAny]':
    return {"upstream":"VA-Models v2.2","archives":{k:{"url":u,"sha256":h} for k,(u,h) in ASSETS.items()},"modules":{f:{"path":str(artifact(f).relative_to(ROOT)),"sha256":r.sha256,"source":r.source,"release":r.release,"source_sha256":hashlib.sha256((ROOT/"tag"/"VA-Models-2.2"/r.source).read_bytes()).hexdigest(),"benchmark_card_sha256":hashlib.sha256(device(f).card.encode()).hexdigest()} for f,r in OSDI_MODELS.items()}}
def install() -> '_EDAAny':
    if ROOT.exists():raise FileExistsError("Vendor root already exists; verify instead of overwriting")
    ROOT.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=ROOT.parent) as tmp:
        tmp=Path(tmp);stage=tmp/"stage";stage.mkdir()
        for key,(url,expected) in ASSETS.items():
            path=tmp/(key+".tar.gz");h=hashlib.sha256();size=0
            with urllib.request.urlopen(url,timeout=45) as src,path.open("wb") as dst:
                while True:
                    data=src.read(1024*1024)
                    if not data:break
                    size+=len(data)
                    if size>30*1024*1024:raise ValueError("Unexpected archive size")
                    h.update(data);dst.write(data)
            if h.hexdigest()!=expected:raise ValueError("Upstream archive changed")
            target=stage/key;target.mkdir()
            with tarfile.open(path) as archive:archive.extractall(target,filter="data")
        shutil.move(stage,ROOT)
    return manifest()
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--install",action="store_true");a=p.parse_args()
    print(json.dumps(install() if a.install else manifest(),indent=2))
