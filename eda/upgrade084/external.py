"""Actual independently installed Xyce comparison for the common Gummel-Poon
card. No external authority signature or foundry claim. Explicit tolerances.
"""
from typing import Any as _EDAAny
import csv,gzip,hashlib,json,subprocess,math,time,re
from pathlib import Path
from ..upgrade079.catalog import device
from ..upgrade079.qualification import row_grade
from ..spec import require
def compare(output: '_EDAAny',fid: 'str'="D03-F04",temperature: 'float'=27.,use_builtin: 'bool'=False) -> 'dict[str, _EDAAny]':
    root=Path(__file__).resolve().parents[2];out=Path(output).resolve();out.mkdir(parents=True,exist_ok=False)
    xyce=root/"third_party/qualification080/xyce-rpm/usr/local/XyceNF_7.10/bin/Xyce"
    plugins={"D03-F07":"bjt505_va","D03-F13":"bsimbulk","D03-F14":"bsimcmg_va","D03-F18":"PSP103_VA","D03-F24":"igbt3"}
    builtin={"D03-F05":11,"D03-F06":234,"D03-F14":111,"D03-F18":103}
    allowed={"D03-F04","D03-F09","D03-F10","D03-F11","D03-F12"}|set(plugins)|(set(builtin) if use_builtin else set())
    require(fid in allowed,"Only common explicitly reviewed Xyce-native level mappings")
    d=device(fid);require(temperature in (27.,-40.,125.),"Qualified temperatures");n=100 if temperature==27. else 25
    terminals=["g","d","s"]+(["b"] if d.fourth else [])
    bulk="Vb b 0 0" if d.fourth else ""
    currents=" ".join("I(V"+t+")" for t in terminals)
    a,b=d.gate_range;c,e=d.drain_range
    instance,card=d.instance,d.card;plugin=None
    if use_builtin and fid in builtin:
        level=builtin[fid]
        if fid in ("D03-F05","D03-F06"):
            card=re.sub(r"(?i)level=\d+",f"level={level}",card,count=1)
            if fid=="D03-F06":instance="Q1 d g s 0 0 dut" # candidate grounded substrate/thermal nodes
        else:
            instance=re.sub(r"^N1","M1",instance)
            card=re.sub(r"(?i)(\.model\s+\S+\s+)\S+",lambda m:m[1]+"nmos level="+str(level),card,count=1)
            if fid=="D03-F14":card=re.sub(r"(?im)^\+\s*XL\s*=\s*0\s*$","",card) # zero length-offset omitted in built-in mapping
    elif fid in plugins:
        model=plugins[fid];plugin=root/"third_party/qualification080/adms-v2.2/admslibs"/("Xyce_Plugin_"+model+".so")
        instance="Y"+model+" "+instance
        if fid=="D03-F18":card=re.sub(r"(?i)(\.model\s+\S+\s+)psp103va",r"\1PSP103_VA",card,count=1)
    # Independent deck: same specified card and terminal sources; documented ADMS instance syntax only.
    deck=f"""Independent compact DC sweep {fid}
Vg g 0 0
Vd d 0 0
Vs s 0 0
{bulk}
{instance}
{card}
.OPTIONS DEVICE TEMP={temperature}
.DC Vg {a:.17g} {b:.17g} {(b-a)/(n-1):.17g} Vd {c:.17g} {e:.17g} {(e-c)/(n-1):.17g}
.PRINT DC FORMAT=CSV V(g) V(d) {currents}
.END
"""
    path=out/"reference.cir";path.write_text(deck)
    proc=subprocess.run([str(xyce)]+(["-plugin",str(plugin)] if plugin else [])+["-o","reference",path.name],cwd=out,text=True,capture_output=True,timeout=90);(out/"xyce.log").write_text(proc.stdout+proc.stderr);require(proc.returncode==0 and "Unrecognized dot line" not in proc.stdout+proc.stderr and "parameter ignored" not in (proc.stdout+proc.stderr).lower(),"Xyce execution failed or ignored directive")
    candidates=list(out.glob("*.csv"))+list(out.glob("*.prn"));require(len(candidates)==1,"Xyce reference output")
    actual={}
    with gzip.open(root/("reports/upgrade079/"+("dc180k" if temperature==27. else "final_temperature_corners")+"/"+fid+"_"+str(temperature)+".jsonl.gz"),"rt") as stream:
        for line in stream:
            r=json.loads(line);actual[tuple(r["index"])]=r["primary_A"]
    seen=set();passed=0;minimum=100.;worst=None
    def index(v: '_EDAAny',lo: '_EDAAny',hi: '_EDAAny') -> '_EDAAny':
        i=round((v-lo)*(n-1)/(hi-lo));require(0<=i<n and abs(v-(lo+i*(hi-lo)/(n-1)))<1e-6,"Reference voltage coordinate");return i
    with candidates[0].open() as stream,(out/"comparison.jsonl").open("w") as audit:
        if candidates[0].suffix==".prn":
            header=stream.readline().split()
            rows=(dict(zip(header,line.split())) for line in stream if line.strip() and line.split()[0].isdigit())
        else:rows=csv.DictReader(stream)
        for row in rows:
            row={k.strip().upper():v for k,v in row.items() if k is not None}
            if not row.get("V(G)"):continue
            idx=(index(float(row["V(G)"]),a,b),index(float(row["V(D)"]),c,e));require(idx not in seen,"Duplicate reference point");seen.add(idx)
            ref={t:-float(row[f"I(V{t.upper()})"]) for t in terminals}
            grade,ok=row_grade(actual[idx],ref,.01,1e-9,terminals);passed+=ok
            rec={"index":idx,"ngspice_A":actual[idx],"xyce_A":ref,"grade":grade,"passed":ok}
            if grade<minimum:minimum=grade;worst=rec
            audit.write(json.dumps(rec,allow_nan=False)+"\n")
    require(len(seen)==len(actual)==n*n,"Independent grid coverage")
    result={"family":fid,"temperature_C":temperature,"grid":n,"tested":len(seen),"passed":passed,"minimum_grade":minimum,"worst":worst,"rtol":.01,"atol_A":1e-9,"xyce_binary_sha256":hashlib.sha256(xyce.read_bytes()).hexdigest(),"deck_sha256":hashlib.sha256(deck.encode()).hexdigest(),"builtin_mapping_candidate":bool(use_builtin and fid in builtin),"adms_plugin_sha256":hashlib.sha256(plugin.read_bytes()).hexdigest() if plugin else None,"ngspice_data":"U079 prior exact native data","scope":"Independent Xyce versus ngspice research-card comparison; not signed reference or foundry qualification"}
    (out/"summary.json").write_text(json.dumps(result,indent=2));return result
if __name__=="__main__":
    import sys
    print(json.dumps(compare(sys.argv[1],sys.argv[2] if len(sys.argv)>2 else "D03-F04",float(sys.argv[3]) if len(sys.argv)>3 else 27.),indent=2))
