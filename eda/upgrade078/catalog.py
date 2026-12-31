"""Explicit model identities and synthetic benchmark cards for ngspice 44.2."""
from dataclasses import dataclass
from types import MappingProxyType

@dataclass(frozen=True)
class Device:
    name: str
    instance: str
    card: str
    gate_range: tuple[float,float]
    drain_range: tuple[float,float]
    fourth: bool = False
    release: str = ""

MOS = "M1 d g s b dut w=10u l=1u ad=10p as=10p pd=22u ps=22u"
DEVICES = MappingProxyType({
 "D03-F04":Device("Gummel-Poon BJT","Q1 d g s dut",".model dut npn level=1 is=1e-15 bf=100 vaf=100",(.35,.75),(.05,2.),release="native level 1"),
 "D03-F05":Device("VBIC","Q1 d g s dut",".model dut npn level=4 is=1e-15",(.35,.75),(.05,2.),release="native level 4"),
 "D03-F06":Device("HICUM","Q1 d g s dut",".model dut npn level=8",(.35,.75),(.05,2.),release="native level 8"),
 "D03-F09":Device("MOS2",MOS,".model dut nmos level=2 vto=.5 kp=50u",(.05,1.5),(.05,1.5),True,"native level 2"),
 "D03-F10":Device("MOS3",MOS,".model dut nmos level=3 vto=.5 kp=50u",(.05,1.5),(.05,1.5),True,"native level 3"),
 "D03-F11":Device("BSIM3",MOS,".model dut nmos level=49 version=3.3.0 vth0=.5",(.05,1.5),(.05,1.5),True,"3.3.0"),
 "D03-F12":Device("BSIM4",MOS,".model dut nmos level=54 version=4.8.3 vth0=.5",(.05,1.5),(.05,1.5),True,"4.8.3 requested"),
 "D03-F16":Device("BSIM-SOI",MOS,".model dut nmos level=58",(.05,1.5),(.05,1.5),True,"native level 58 (four-terminal configuration)"),
 "D03-F19":Device("HiSIM2",MOS,".model dut nmos level=68",(.05,1.5),(.05,1.5),True,"2.80 default"),
 "D03-F21":Device("Parker-Skellern JFET","J1 d g s dut",".model dut njf level=2 vto=-2 beta=.001",(-2.1,-.05),(.05,2.),release="native level 2"),
 "D03-F22":Device("VDMOS","M1 d g s dut",".model dut vdmos vto=2 kp=.5",(.1,4.),(.05,2.),release="native VDMOS"),
 "D03-F23":Device("HEMT / HFET1 candidate","Z1 d g s dut",".model dut nhfet level=5",(-.5,.1),(.05,1.5),release="native HFET1 level 5, not a mandated HEMT release"),
})
UNAVAILABLE = MappingProxyType({
 "D03-F07":"Mextram: no authorized executable release found",
 "D03-F13":"BSIM-BULK: no authorized OSDI module found",
 "D03-F14":"BSIM-CMG: no authorized OSDI module found",
 "D03-F15":"BSIM-IMG: no authorized OSDI module found",
 "D03-F18":"PSP: no authorized OSDI module found",
 "D03-F24":"IGBT: no exact authorized implementation found",
})
LIBRARY="/usr/lib/x86_64-linux-gnu/libngspice.so.0"
ENGINE="44.2"

LIBRARY_SHA256="8b24e526865425243ee57efa9dcbdde99e7220393eb77a1ab863e849a2e0d761"
