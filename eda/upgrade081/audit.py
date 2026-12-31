"""Independently verify persisted full-resolution fields and frame provenance."""
from typing import Any as _EDAAny
import argparse,hashlib,json
from pathlib import Path
import numpy as np

def audit(folder: '_EDAAny') -> 'dict[str, _EDAAny]':
    folder=Path(folder);status=json.loads((folder/"status.json").read_text());manifest=json.loads((folder/"manifest.json").read_text())
    if status["status"]!="completed":raise ValueError("Run not complete")
    actual={p.name for p in folder.iterdir() if p.is_file() and p.name!="manifest.json"}
    if set(manifest)!=actual:raise ValueError("Manifest coverage")
    for name,digest in manifest.items():
        if hashlib.sha256((folder/name).read_bytes()).hexdigest()!=digest:raise ValueError("Manifest digest "+name)
    last=-1.;samples=0;field_count=0;full_count=0
    for i in range(status["frames"]):
        frame=json.loads((folder/f"frame_{i:04}.json").read_text())
        if frame["index"]!=i or frame["time_s"]<=last:raise ValueError("Frame order")
        last=frame["time_s"]
        with np.load(folder/f"frame_{i:04}.npz",allow_pickle=False) as data:
            ids=np.asarray(frame["indices"]);xyz=np.asarray(frame["coordinates_m"])
            if frame.get("geometry")=="tetra":
                expected=data["cell_centres_m"][ids[:,0]];index=ids[:,0];full=len(data["cell_centres_m"])
            else:
                expected=np.array([data["axis_"+a][ids[:,k]] for k,a in enumerate("xyz")]).T;index=tuple(ids.T);full=data["active"].size
                if not data["active"][index].all():raise ValueError("Inactive preview sample")
            if not np.allclose(expected,xyz,rtol=0,atol=1e-15):raise ValueError("Sample coordinates")
            for name,r in frame["fields"].items():
                if not np.array_equal(data[name][index],np.asarray(r["values"])):raise ValueError("Field samples mismatch")
                v=data[name] if frame.get("geometry")=="tetra" else data[name][data["active"]]
                if not np.isfinite(v).all() or float(v.min())!=r["minimum"] or float(v.max())!=r["maximum"]:raise ValueError("Field bounds")
            field_count+=len(frame["fields"]);samples+=len(ids);full_count+=full
    return {"verified_frames":status["frames"],"verified_field_arrays":field_count,"verified_preview_samples":samples,"full_cell_frame_samples":full_count,"manifest_files":len(manifest)}

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("folders",nargs="+");a=p.parse_args();print(json.dumps({str(x):audit(x) for x in a.folders},indent=2))
