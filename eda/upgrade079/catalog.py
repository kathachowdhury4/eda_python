"""VA-Models upstream release v2.2; published OSDI and benchmark cards.

Third-party source and binaries retained unchanged with license notices.
These are exact executable model versions as distributed upstream, not a PDK
or independent foundry certification.
"""
from typing import Any as _EDAAny
from dataclasses import dataclass
from pathlib import Path
import hashlib
from types import MappingProxyType
from ..upgrade078.catalog import DEVICES, Device

ROOT=Path(__file__).resolve().parents[2]/"third_party"/"va_models078"
RELEASE_ROOT=ROOT/"tag"/"VA-Models-2.2"
BIN_ROOT=ROOT/"osdi"/"osdilibs"
@dataclass(frozen=True)
class OSDI:
    name:str
    release:str
    library:str
    sha256:str
    source:str
    instance:str
    card:str
    gate_range:tuple[float,float]
    drain_range:tuple[float,float]
    fourth:bool
    card_file:str=""
    card_sha256:str=""

OSDI_MODELS=MappingProxyType({
"D03-F07":OSDI("Mextram","505 upstream v2.2","bjt505.osdi","6cebaf7dac609e123c4ed12f166d58429956cf8f214ec91f5690bcf3cd096125","code/mextram/vacode/bjt505.va","N1 d g s b dut",".model dut bjt505_va",(.35,.95),(.10,2.),True),
"D03-F13":OSDI("BSIM-BULK","107.1.0","bsimbulk.osdi","8a095c6787236fa079ff373b444bf3682bdd17acfac28606294ed8feb4829809","code/bsimbulk/vacode/bsimbulk.va","N1 d g s b nmos W=10e-6 L=1e-6","",(.05,1.25),(.05,1.25),True,"examples/bsimbulk/Modelcards/model.l","dc1256fca450a4953081e819174e11e3273f6fa8770208493574b80e0f7771d4"),
"D03-F14":OSDI("BSIM-CMG","111.2.1","bsimcmg.osdi","58a7f8b2e8746f26531b23529e60f7a6ed4181dc5a4e3f92f7fd0f0a5a296d35","code/bsimcmg/vacode/bsimcmg.va","N1 d g s b nmos L=0.2u NF=10","",(.05,1.),(.05,1.),True,"examples/bsimcmg/Modelcards/modelcard.nmos","f5b7b221bdd682c90bedac1469cbcb83df5df83573aa8ebdf7716bf65eef1557"),
"D03-F15":OSDI("BSIM-IMG","102.9.6","bsimimg.osdi","9c7c0ca3066ed0dfc201aabb1e8b80b37ac9317520415420f5208c6616a53fcf","code/bsimimg/vacode/bsimimg.va","N1 d g s b dut W=1e-6 L=1e-7",".model dut bsimimg TYPE=1 RSC=10m RDC=10m",(.05,1.),(.05,1.2),True),
"D03-F18":OSDI("PSP","103.8.2","psp103.osdi","899cfa10719ec6f62dd964511b7cb7e7d56c844e30da281836d4e3daa470e69c","code/psp103/vacode/psp103.va","N1 d g s b nch l=0.1u w=1u sa=0 sb=0 absource=1e-12 lssource=1e-6 lgsource=1e-6 abdrain=1e-12 lsdrain=1e-6 lgdrain=1e-6 mult=1","",(.05,1.5),(.05,2.),True,"examples/psp103/Modelcards/psp103_nmos-2.mod","97a19819e2581f29a146d0e6442145a973bc1091112e9979609eae44bfb4bcb0"),
"D03-F24":OSDI("Hefner IGBT","igbt3 upstream v2.2","igbt3.osdi","40ca8f492ae06484230af7d002b5b81600b4888403b7cb822aff6c3bd2a6b879","code/IGBT/vacode/igbt3.va","N1 d g s dut",".model dut igbt3 kp1=0.1 vt1=-2e-3",(5.,15.),(.2,20.),False),
})
ALL_FAMILIES=frozenset(DEVICES)|frozenset(OSDI_MODELS)

def sha(path: '_EDAAny') -> '_EDAAny':
    return hashlib.sha256(path.read_bytes()).hexdigest()

def card_lines(path: '_EDAAny',digest: '_EDAAny') -> '_EDAAny':
    if sha(path)!=digest:raise ValueError("Upstream card digest mismatch")
    lines=[]
    for line in path.read_text(errors="strict").splitlines():
        line=line.strip()
        if not line or line.startswith("*"):continue
        if line.lower().startswith(".model "):
            if lines:break
            lines.append(line)
        elif line.startswith("+") and lines:lines.append(line)
        else:raise ValueError("Unexpected upstream card directive")
    if not lines:raise ValueError("Empty modelcard")
    return "\n".join(lines)

def device(fid: '_EDAAny') -> '_EDAAny':
    if fid in DEVICES:return DEVICES[fid]
    if fid not in OSDI_MODELS:raise ValueError("Unsupported family")
    r=OSDI_MODELS[fid]
    card=card_lines(RELEASE_ROOT/r.card_file,r.card_sha256) if r.card_file else r.card
    return Device(r.name,r.instance,card,r.gate_range,r.drain_range,r.fourth,r.release)

def artifact(fid: '_EDAAny') -> '_EDAAny':
    if fid not in OSDI_MODELS:return None
    r=OSDI_MODELS[fid];p=BIN_ROOT/r.library
    if sha(p)!=r.sha256:raise ValueError("OSDI binary digest mismatch")
    if p.read_bytes()[:4]!=b"\x7fELF":raise ValueError("Expected ELF OSDI")
    return p
