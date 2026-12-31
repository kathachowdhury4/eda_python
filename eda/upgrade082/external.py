"""Actual independently installed Xyce comparison for the common Gummel-Poon
card. No external authority signature or foundry claim. Explicit tolerances.
"""
from typing import Any as _EDAAny
import csv,gzip,hashlib,json,subprocess,math,time
from pathlib import Path
from ..upgrade079.catalog import device
from ..upgrade079.qualification import row_grade
from ..spec import require
def compare(output: '_EDAAny',fid: 'str'="D03-F04") -> 'dict[str, _EDAAny]':
    root=Path(__file__).resolve().parents[2];out=Path(output).resolve();out.mkdir(parents=True,exist_ok=False)
    xyce=root/"third_party/qualification080/xyce-rpm/usr/local/XyceNF_7.10/bin/Xyce"
    allowed={"D03-F04","D03-F09","D03-F10","D03-F11","D03-F12"}
    require(fid in allowed,"Only common explicitly reviewed Xyce-native level mappings")
    d=device(fid);n=100
    terminals=["g","d","s"]+(["b"] if d.fourth else [])
    bulk="Vb b 0 0" if d.fourth else ""
    currents=" ".join("I(V"+t+")" for t in terminals)
    a,b=d.gate_range;c,e=d.drain_range
    # Independent deck: same specified card and three terminal sources.
    deck=f"""Independent compact DC sweep {fid}
Vg g 0 0
Vd d 0 0
Vs s 0 0
{bulk}
{d.instance}
{d.card}
.TEMP 27
.DC Vg {a:.17g} {b:.17g} {(b-a)/(n-1):.17g} Vd {c:.17g} {e:.17g} {(e-c)/(n-1):.17g}
.PRINT DC FORMAT=CSV V(g) V(d) {currents}
.END
"""
    path=out/"reference.cir";path.write_text(deck)
    proc=subprocess.run([str(xyce),"-o","reference",path.name],cwd=out,text=True,capture_output=True,timeout=90);(out/"xyce.log").write_text(proc.stdout+proc.stderr);require(proc.returncode==0,"Xyce execution failed")
    candidates=list(out.glob("*.csv"))+list(out.glob("*.prn"));require(len(candidates)==1,"Xyce reference output")
    actual={}
    with gzip.open(root/("reports/upgrade079/dc180k/"+fid+"_27.0.jsonl.gz"),"rt") as stream:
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
    require(len(seen)==len(actual)==10000,"Independent 100x100 coverage")
    result={"family":fid,"tested":len(seen),"passed":passed,"minimum_grade":minimum,"worst":worst,"rtol":.01,"atol_A":1e-9,"xyce_binary_sha256":hashlib.sha256(xyce.read_bytes()).hexdigest(),"deck_sha256":hashlib.sha256(deck.encode()).hexdigest(),"ngspice_data":"U079 prior nominal DC","scope":"Independent Xyce versus ngspice research-card comparison; not signed reference or foundry qualification"}
    (out/"summary.json").write_text(json.dumps(result,indent=2));return result
if __name__=="__main__":
    import sys
    print(json.dumps(compare(sys.argv[1],sys.argv[2] if len(sys.argv)>2 else "D03-F04"),indent=2))
