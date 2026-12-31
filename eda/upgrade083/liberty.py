"""Strict bounded Liberty subset: single-output combinational NLDM cells,
time/capacitance units, rise/fall arcs and template axes; unsupported
conditional/sequential/timing models fail closed.
"""
from typing import Any as _EDAAny
import re,math
from ..spec import require
TOKEN=re.compile(r'\s+|/\*.*?\*/|//[^\n]*|"(?:\\.|[^"\\])*"|[A-Za-z_][\w.\-]*|[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?|[{}():;,]',re.S)
def parse(text: 'str') -> '_EDAAny':
    require(type(text) is str and len(text)<=10_000_000,"Liberty text budget")
    text=text.replace("\\\n","");tokens=[];i=0
    while i<len(text):
        m=TOKEN.match(text,i);require(m is not None,"Unsupported Liberty token");v=m[0];i=m.end()
        if v.isspace() or v.startswith(("/*","//")):continue
        tokens.append(v)
    j=0
    def pop() -> '_EDAAny':
        nonlocal j
        require(j<len(tokens),"Unexpected Liberty EOF");v=tokens[j];j+=1;return v
    def expect(v: '_EDAAny') -> None:require(pop()==v,"Expected Liberty "+v)
    def unquote(v: '_EDAAny') -> '_EDAAny':return v[1:-1].replace('\\"','"') if v.startswith('"') else v
    def value() -> '_EDAAny':return unquote(pop())
    def group(name: '_EDAAny',args: '_EDAAny',depth: '_EDAAny') -> 'dict[str, _EDAAny]':
        require(depth<=40,"Liberty nesting");attrs={};calls={};groups=[]
        while j<len(tokens) and tokens[j]!="}":
            k=pop();sep=pop()
            if sep==":":
                require(k not in attrs,"Duplicate Liberty scalar");attrs[k]=value();expect(";")
            elif sep=="(":
                a=[]
                if tokens[j]!=")":
                    a.append(value())
                    while tokens[j]==",":pop();a.append(value())
                expect(")");end=pop()
                if end=="{":groups.append(group(k,a,depth+1))
                else:
                    require(end==";" and k not in calls,"Unexpected Liberty call");calls[k]=a
            else:raise ValueError("Unsupported Liberty statement")
        expect("}");return {"name":name,"args":args,"attrs":attrs,"calls":calls,"groups":groups}
    expect("library");expect("(");name=value();expect(")");expect("{");root=group("library",[name],0);require(j==len(tokens),"Trailing Liberty tokens");return root
def unit(s: '_EDAAny',types: '_EDAAny') -> '_EDAAny':
    m=re.fullmatch(r"\s*([0-9.]+)\s*([A-Za-z]+)\s*",s);require(m and m[2].lower() in types,"Liberty unit");return float(m[1])*types[m[2].lower()]
def nums(s: '_EDAAny',scale: '_EDAAny') -> 'list[_EDAAny]':return [float(v.strip())*scale for v in s.split(",")]
def check_function(op: '_EDAAny',pins: '_EDAAny',expr: '_EDAAny') -> None:
    # Evaluate boolean function over every input row. Parser supports !, &, |, ^ and parentheses.
    normalized=expr.replace(" ","").replace("*","&").replace("+","|")
    toks=re.findall(r"[A-Za-z_][A-Za-z_0-9]*|[!&|^()]|[01]",normalized);require("".join(toks)==normalized and len(pins)<=8,"Unsupported function expression")
    def ev(values: '_EDAAny') -> '_EDAAny':
        i=0
        def atom() -> '_EDAAny':
            nonlocal i
            t=toks[i];i+=1
            if t=="!":return not atom()
            if t=="(":
                z=disj();require(toks[i]==")","Function parentheses");i+=1;return z
            return bool(int(t)) if t in ("0","1") else values[t]
        def conj() -> '_EDAAny':
            nonlocal i
            v=atom()
            while i<len(toks) and toks[i]=="&":i+=1;u=atom();v=v and u
            return v
        def xor() -> '_EDAAny':
            nonlocal i
            v=conj()
            while i<len(toks) and toks[i]=="^":i+=1;v=v!=conj()
            return v
        def disj() -> '_EDAAny':
            nonlocal i
            v=xor()
            while i<len(toks) and toks[i]=="|":i+=1;u=xor();v=v or u
            return v
        result=disj();require(i==len(toks),"Function tail");return result
    for row in range(1<<len(pins)):
        a=[bool((row>>i)&1) for i in range(len(pins))];v=dict(zip(pins,a));expected={"AND":all(a),"NAND":not all(a),"OR":any(a),"NOR":not any(a),"XOR":sum(a)%2==1,"NOT":not a[0],"BUF":a[0]}.get(op)
        require(expected is not None and ev(v)==expected,"Mismatched declared cell function")
def import_nldm(text: '_EDAAny',cell_ops: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    root=parse(text);time=unit(root["attrs"]["time_unit"],{"s":1,"ms":1e-3,"us":1e-6,"ns":1e-9,"ps":1e-12,"fs":1e-15})
    cap=unit("".join(root["calls"]["capacitive_load_unit"]),{"f":1,"pf":1e-12,"ff":1e-15,"nf":1e-9})
    templates={g["args"][0]:g for g in root["groups"] if g["name"]=="lu_table_template"}
    cells={}
    for g in root["groups"]:
        if g["name"]!="cell" or g["args"][0] not in cell_ops:continue
        name=g["args"][0];op=cell_ops[name];pins=[p for p in g["groups"] if p["name"]=="pin"];ins=[p for p in pins if p["attrs"].get("direction")=="input"];outs=[p for p in pins if p["attrs"].get("direction")=="output"];require(len(outs)==1 and len(ins)+1==len(pins) and not any(q["name"] in ("ff","latch") for q in g["groups"]),"Combinational one-output cell required")
        names=[p["args"][0] for p in ins];check_function(op,names,outs[0]["attrs"]["function"]);arcs={}
        for a in outs[0]["groups"]:
            if a["name"]!="timing":continue
            s=a["attrs"];require("when" not in s and s.get("timing_type","combinational")=="combinational" and s["related_pin"] in names and s["related_pin"] not in arcs,"Unsupported conditional/timing arc")
            out={"sense":{"positive_unate":"positive","negative_unate":"negative","non_unate":"non_unate"}[s["timing_sense"]]}
            for tab in a["groups"]:
                if tab["name"] not in ("cell_rise","cell_fall","rise_transition","fall_transition"):continue
                tp=templates[tab["args"][0]];require(tp["attrs"]["variable_1"]=="input_net_transition" and tp["attrs"]["variable_2"]=="total_output_net_capacitance","NLDM template orientation")
                x=nums(tab["calls"].get("index_1",tp["calls"]["index_1"])[0],time);y=nums(tab["calls"].get("index_2",tp["calls"]["index_2"])[0],cap);v=[nums(z,time) for z in tab["calls"]["values"]]
                out[tab["name"]]={"slew_s":x,"load_F":y,"values_s":v}
            require(set(out)=={"sense","cell_rise","cell_fall","rise_transition","fall_transition"},"Four NLDM tables")
            arcs[s["related_pin"]]=out
        require(set(arcs)==set(names),"Missing pin timing arcs")
        # Liberty leakage_power_unit is explicit when leakage is present.
        leak=float(g["attrs"].get("cell_leakage_power",0.));scale=unit(root["attrs"]["leakage_power_unit"],{"w":1,"mw":1e-3,"uw":1e-6,"nw":1e-9,"pw":1e-12}) if leak else 1.
        cells[name]={"op":op,"area_um2":float(g["attrs"]["area"]),"leakage_W":leak*scale,"pins":[float(p["attrs"]["capacitance"])*cap for p in ins],"arcs":[arcs[p] for p in names]}
    require(set(cells)==set(cell_ops),"Requested Liberty cells unavailable")
    from .sta import library
    library(cells);return cells
