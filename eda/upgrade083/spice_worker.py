from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
from eda.architecture import run_cli as _eda_run_cli
import ctypes as C,hashlib,json,sys
import numpy as np
from .spice import deck
from ..upgrade078.catalog import LIBRARY,LIBRARY_SHA256,ENGINE
from ..upgrade078.worker import Vector
@_eda_instrument("upgrade083.spice_worker.main")
def main() -> None:
    project=json.load(sys.stdin);lines,probes,kind=deck(project);digest=hashlib.sha256(open(LIBRARY,"rb").read()).hexdigest()
    if digest!=LIBRARY_SHA256:raise RuntimeError("Native engine identity")
    logs=[];fatal=[];lib=C.CDLL(LIBRARY)
    MSG=C.CFUNCTYPE(C.c_int,C.c_char_p,C.c_int,C.c_void_p);EXIT=C.CFUNCTYPE(C.c_int,C.c_int,C.c_bool,C.c_bool,C.c_int,C.c_void_p)
    @MSG
    def log(m: '_EDAAny',*_: '_EDAAny') -> 'int':
        if len(logs)<5000:logs.append(m.decode(errors="replace"))
        return 0
    @EXIT
    def exit(*a: '_EDAAny') -> 'int':fatal.append(str(a));return 0
    lib.ngSpice_Init.argtypes=[MSG,MSG,EXIT,C.c_void_p,C.c_void_p,C.c_void_p,C.c_void_p];lib.ngSpice_Init.restype=C.c_int
    lib.ngSpice_Circ.argtypes=[C.POINTER(C.c_char_p)];lib.ngSpice_Circ.restype=C.c_int
    lib.ngSpice_Command.argtypes=[C.c_char_p];lib.ngSpice_Command.restype=C.c_int
    lib.ngGet_Vec_Info.argtypes=[C.c_char_p];lib.ngGet_Vec_Info.restype=C.POINTER(Vector)
    if lib.ngSpice_Init(log,log,exit,None,None,None,None):raise RuntimeError("Native initialization")
    if not any("ngspice-"+ENGINE+" shared library" in x for x in logs):raise RuntimeError("Unexpected engine")
    lines+=[".end"];d=(C.c_char_p*(len(lines)+1))(*[x.encode() for x in lines],None)
    if lib.ngSpice_Circ(d) or lib.ngSpice_Command(b"run") or fatal:raise RuntimeError("Native execution: "+" ".join(logs[-20:]))
    if any(any(k in x.lower() for k in ("error:","fatal","unknown parameter","unrecognized","timestep too small","no convergence","aborted")) for x in logs):raise RuntimeError("Native diagnostics: "+" ".join(logs[-20:]))
    def vector(name: '_EDAAny') -> '_EDAAny':
        p=lib.ngGet_Vec_Info(name.encode())
        if not p or not 0<p.contents.length<=250000:raise RuntimeError("Missing vector "+name)
        v=p.contents
        a=np.ctypeslib.as_array(v.real,shape=(v.length,)).copy() if v.real else np.asarray([[v.complex[i].real,v.complex[i].imag] for i in range(v.length)])
        if not np.isfinite(a).all():raise RuntimeError("Nonfinite vector")
        return a.tolist()
    scale=vector({"dc":"v-sweep" if project["analysis"].get("source","v")[0].lower()=="v" else "i-sweep","tran":"time","ac":"frequency"}[kind]) if kind!="op" else None
    if kind=="ac":scale=[x[0] if isinstance(x,list) else x for x in scale]
    voltages={p:vector(p) for p in probes}
    if scale is not None and not all(len(v)==len(scale) for v in voltages.values()):raise RuntimeError("Incomplete sweep")
    print(json.dumps({"engine":ENGINE,"engine_sha256":digest,"deck_sha256":hashlib.sha256("\n".join(lines).encode()).hexdigest(),"analysis":kind,"scale":scale,"voltages":voltages,"diagnostics":[x for x in logs if "warning" in x.lower()]},allow_nan=False))
if __name__=="__main__":
    raise SystemExit(_eda_run_cli(main))
