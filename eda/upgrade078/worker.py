"""Isolated subprocess worker. No external netlists or arbitrary commands."""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
from eda.architecture import run_cli as _eda_run_cli
import ctypes as C
import hashlib
import json
import math
import sys
import numpy as np
from .catalog import LIBRARY, ENGINE, LIBRARY_SHA256
from ..upgrade079.catalog import ALL_FAMILIES,device,artifact

class Complex(C.Structure):
    _fields_=[("real",C.c_double),("imag",C.c_double)]
class Vector(C.Structure):
    _fields_=[("name",C.c_char_p),("type",C.c_int),("flags",C.c_short),("real",C.POINTER(C.c_double)),("complex",C.POINTER(Complex)),("length",C.c_int)]

def run(family: '_EDAAny', n: '_EDAAny', reverse: 'bool'=False, point: '_EDAAny'=None, analysis: 'str'="dc", excitation: 'str'="g", temperature: 'float'=27.) -> 'dict[str, _EDAAny]':
    if family not in ALL_FAMILIES or type(n) is not int or not 2<=n<=100 or type(reverse) is not bool:
        raise ValueError("Unknown family or invalid sweep")
    dev=device(family)
    if point is not None:
        if len(point)!=2 or not all(type(v) in (float,int) and math.isfinite(v) for v in point): raise ValueError("Invalid bias")
        if not dev.gate_range[0]<=point[0]<=dev.gate_range[1] or not dev.drain_range[0]<=point[1]<=dev.drain_range[1]: raise ValueError("Bias outside benchmark envelope")
    if analysis not in ("dc","ac","tran") or excitation not in ("g","d"):raise ValueError("Analysis/excitation")
    if analysis!="dc" and point is None:raise ValueError("Explicit bias required")
    if type(temperature) not in (int,float) or not math.isfinite(temperature) or not -55<=temperature<=150:raise ValueError("Temperature envelope")
    osdi=artifact(family)
    logs=[]; fatal=[]
    with open(LIBRARY,"rb") as f:digest=hashlib.sha256(f.read()).hexdigest()
    if digest!=LIBRARY_SHA256:raise RuntimeError("Native library digest mismatch")
    lib=C.CDLL(LIBRARY)
    MSG=C.CFUNCTYPE(C.c_int,C.c_char_p,C.c_int,C.c_void_p)
    EXIT=C.CFUNCTYPE(C.c_int,C.c_int,C.c_bool,C.c_bool,C.c_int,C.c_void_p)
    @MSG
    def log(msg: '_EDAAny',*_: '_EDAAny') -> 'int':
        if len(logs)<4000: logs.append(msg.decode(errors="replace"))
        return 0
    @EXIT
    def controlled_exit(*args: '_EDAAny') -> 'int':
        fatal.append(str(args));return 0
    lib.ngSpice_Init.argtypes=[MSG,MSG,EXIT,C.c_void_p,C.c_void_p,C.c_void_p,C.c_void_p]
    lib.ngSpice_Init.restype=C.c_int
    lib.ngSpice_Circ.argtypes=[C.POINTER(C.c_char_p)];lib.ngSpice_Circ.restype=C.c_int
    lib.ngSpice_Command.argtypes=[C.c_char_p];lib.ngSpice_Command.restype=C.c_int
    lib.ngGet_Vec_Info.argtypes=[C.c_char_p];lib.ngGet_Vec_Info.restype=C.POINTER(Vector)
    lib.ngSpice_CurPlot.restype=C.c_char_p
    if lib.ngSpice_Init(log,log,controlled_exit,None,None,None,None): raise RuntimeError("Native initialization failed")
    if not any("ngspice-"+ENGINE+" shared library" in x for x in logs): raise RuntimeError("Unexpected native engine version")
    if osdi is not None:
        # Absolute, pinned upstream module path; no arbitrary loader input.
        if lib.ngSpice_Command(("osdi "+str(osdi)).encode()) or fatal:raise RuntimeError("OSDI loader failure")
        if any("error" in x.lower() or "failed" in x.lower() or "no such command" in x.lower() for x in logs):raise RuntimeError("OSDI diagnostics: "+"; ".join(logs[-8:]))
    terminals=["g","d","s"]+(["b"] if dev.fourth else [])
    lines=["Native compact benchmark",".options reltol=1e-7 abstol=1e-13 vntol=1e-9",f".temp {temperature:.17g}"]
    power_tran=family=="D03-F24" and analysis=="tran"
    for t in terminals:
        # Independent second topology: ideal zero-voltage ammeter inserted between each supply and device.
        value=(point[0] if t=="g" else point[1] if t=="d" else 0.) if point else 0.
        source=f"{value:.17g}"
        if analysis=="ac":source+=f" ac {1 if t==excitation else 0}"
        if power_tran and t=="g":
            high=point[0]+(0.1*(dev.gate_range[1]-dev.gate_range[0]) if excitation=="g" else 0.)
            source=f"PWL(0 0 10u 0 20u {high:.17g} 70u {high:.17g} 80u 0 100u 0)"
        elif power_tran and t=="d" and excitation=="d":
            high=min(dev.drain_range[1],point[1]+0.1*(dev.drain_range[1]-dev.drain_range[0]))
            source=f"PWL(0 {point[1]:.17g} 30u {point[1]:.17g} 40u {high:.17g} 60u {high:.17g} 70u {point[1]:.17g} 100u {point[1]:.17g})"
        elif analysis=="tran" and t==excitation:
            bounds=dev.gate_range if t=="g" else dev.drain_range
            high=min(bounds[1],value+0.1*(bounds[1]-bounds[0]))
            source=f"PWL(0 {value:.17g} 1n {value:.17g} 3n {high:.17g} 8n {high:.17g} 10n {value:.17g} 15n {value:.17g})"
        if power_tran and t in ("g","d"):
            resistance=100 if t=="g" else 30
            if reverse:lines += [f"v{t} x{t} 0 {source}",f"rload{t} x{t} y{t} {resistance}",f"vmeasure{t} y{t} {t} 0"]
            else:lines += [f"v{t} x{t} 0 {source}",f"rload{t} x{t} {t} {resistance}"]
        elif reverse:
            lines += [f"v{t} x{t} 0 {source}",f"vmeasure{t} x{t} {t} 0"]
        else: lines.append(f"v{t} {t} 0 {source}")
    lines += [dev.instance]+dev.card.splitlines()
    if analysis=="ac":lines += [f".ac lin {n} 1 1e9"]
    elif power_tran:lines += [".options method=gear",f".tran 0.1u 100u 0 {0.0125 if reverse else 0.025}u uic"]
    elif analysis=="tran":lines += [f".tran 0.1n 15n 0 {0.025 if reverse else 0.05}n"]
    elif point is None:
        def axis(t: '_EDAAny',r: '_EDAAny') -> 'str':
            return f"v{t} {r[0]:.17g} {r[1]:.17g} {(r[1]-r[0])/(n-1):.17g}"
        a,b=axis("g",dev.gate_range),axis("d",dev.drain_range)
        lines += [".dc "+(b+" "+a if reverse else a+" "+b)]
    else: lines += [".op"]
    lines += [".end"]
    deck=(C.c_char_p*(len(lines)+1))(*[x.encode() for x in lines],None)
    if lib.ngSpice_Circ(deck) or lib.ngSpice_Command(b"run") or fatal: raise RuntimeError("Native run failed")
    bad=[]
    for i,x in enumerate(logs):
        lower=x.lower()
        if ("dynamic gmin stepping failed" in lower or "true gmin stepping failed" in lower) and any(("true gmin stepping completed" in y.lower() or "source stepping completed" in y.lower()) for y in logs[i+1:]):continue
        if any(k in lower for k in ("error:","fatal","unknown parameter","unrecognized","not supported","singular matrix","timestep too small","failed","no convergence","aborted")):bad.append(x)
    if bad: raise RuntimeError("Native diagnostics: "+"; ".join(logs[-18:]))
    expected=(None if analysis=="tran" else n if analysis=="ac" else 1 if point else n*n)
    def vector(name: '_EDAAny') -> '_EDAAny':
        p=lib.ngGet_Vec_Info(name.encode())
        if not p or p.contents.length<=0 or p.contents.length>20000 or (expected is not None and p.contents.length!=expected):
            raise RuntimeError("Invalid vector "+name)
        if p.contents.real:
            a=np.ctypeslib.as_array(p.contents.real,shape=(p.contents.length,)).copy()
            if not np.isfinite(a).all():raise RuntimeError("Nonfinite native vector")
            return a.tolist()
        if not p.contents.complex:raise RuntimeError("Missing data "+name)
        a=[[p.contents.complex[i].real,p.contents.complex[i].imag] for i in range(p.contents.length)]
        if not np.isfinite(a).all():raise RuntimeError("Nonfinite complex vector")
        return a
    volts={t:vector(t) for t in terminals}
    def signed(x: '_EDAAny') -> '_EDAAny':
        factor=1 if reverse else -1
        return [factor*y for y in x] if isinstance(x,list) else factor*x
    currents={t:[signed(x) for x in vector(("vmeasure" if reverse else "v")+t+"#branch")] for t in terminals}
    scale=vector("frequency" if analysis=="ac" else "time") if analysis!="dc" else None
    return {"family":family,"native_version":ENGINE,"native_sha256":digest,"release":dev.release,"deck_sha256":hashlib.sha256("\n".join(lines).encode()).hexdigest(),"voltages":volts,"currents":currents,"diagnostics":[x for x in logs if "warning" in x.lower()],"plot":lib.ngSpice_CurPlot().decode(),"scale":scale,"analysis":analysis,"excitation":excitation,"temperature_C":temperature,"osdi_sha256":hashlib.sha256(osdi.read_bytes()).hexdigest() if osdi else None}

@_eda_instrument("upgrade078.worker.main")
def main() -> None:
    args=json.load(sys.stdin)
    if set(args)!={"family","n","reverse","point","analysis","excitation","temperature"}: raise ValueError("Input keys")
    print(json.dumps(run(**args),allow_nan=False,separators=(",",":")))
if __name__=="__main__":
    raise SystemExit(_eda_run_cli(main))
