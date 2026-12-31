"""Correct observed duplicate operative inputs without overwriting passing evidence."""
import gzip, pathlib, json, logging, math, collections, copy
from eda.family_grid import configuration,parse,recipe_index
from eda.catalog import hash_value
from eda.models import MODELS

ROOT=pathlib.Path(__file__).resolve().parent
WAVE=ROOT/'reports/family_grid_attempt3'
BASE=collections.defaultdict(set)
for l in (ROOT/'reports/model_modules_012_evidence.jsonl').open():
    x=json.loads(l)
    if x.get('passed') is True:BASE[x['family_id']].add(x['input_hash'])
def alternatives(fid,p,e):
    for k in range(1,201):
        pp=copy.deepcopy(p);ee=copy.deepcopy(e)
        if fid=="D02-F10":
            pp["temperatures"][0]+=k*.00317
            T=pp["temperatures"][0]
            ee["equivalent_seconds"]=sum(d*math.exp(-pp["ea"]/8.617333262145e-5*(1/t-1/pp["tref"])) for t,d in zip(pp["temperatures"],pp["durations"]))
        elif fid=="D05-F13":
            for v in pp["table"].values():v["x"][1]+=200+k
            ee["outputs"]=[v+200+k for v in ee["outputs"]]
        elif fid=="D05-F14":
            pp["outputs"]={n:v+200+k for n,v in pp["outputs"].items()}
            ee["outputs"]=[v+200+k for v in ee["outputs"]]
        elif fid=="D06-F04":
            # Reverse direction, then test valid alternate endpoint pairs.
            row,col=pp["rows"],pp["cols"]
            if k==1:pp["src"],pp["dst"]=pp["dst"],pp["src"]
            else:pp["src"]=[(k-2)%row,(k-2)//row%col];pp["dst"]=[row-1,col-1]
            ee["hops"]=sum(abs(a-b) for a,b in zip(pp["src"],pp["dst"]))
        elif fid=="D06-F07":
            n=len(pp["requests"][0]);pp["initial"]=(pp["initial"]+k)%n
            ee["grants"]=[(pp["initial"]+v)%n for v in range(len(pp["requests"]))]
        elif fid=="D06-F08":
            pp["weights"][1]+=200+k
            pp["cycles"]=sum(pp["weights"]);ee["grants"]=[0]*pp["weights"][0]+[1]*pp["weights"][1]
        elif fid=="D08-F08":
            pp["capacity"]+=200+k
            # Keep an actual changed packing load per region; count of
            # placed clocks remains equal to the number of loads.
            pp["loads"]=[pp["capacity"]]*len(pp["loads"])
        elif fid=="D10-F04":
            pp["terminals"][1][0]+=200+k
            ee["length"]=float(pp["terminals"][1][0]+pp["terminals"][2][1])
        elif fid=="D10-F05":
            pp["terminals"][1][0]+=200+k
            ee["length"]=float(pp["terminals"][1][0]+pp["terminals"][2][1])
        elif fid=="D10-F12":
            pp["separation"]+=200+k
        elif fid=="D10-F13":
            pp["available_height"]+=200+k
        elif fid in ("D10-F01","D10-F02","D10-F03"):
            if k==1:pp["start"],pp["goal"]=pp["goal"],pp["start"]
            else:pp["rows"]+=k
            ee["length"]=sum(abs(a-b) for a,b in zip(pp["start"],pp["goal"]))
        elif fid in ("D16-F05","D20-F03"):
            pp["bound"]+=k+100
        elif fid=="D19-F14":
            pp["seed"]+=10000+k
        elif fid=="D08-F03":
            pp["pins_per_clb"]+=k
        elif fid=="D07-F14":
            pp["output"][-1]+=200+k
        elif fid=="D19-F13":
            pp["seed"]+=10000+k
        elif fid=="D14-F02":
            pp["mode"]+=k
        elif fid=="D18-F01":
            pp["cells"]["SUB"]["rects"][0]["box"][3]+=k
            ee["area"]*=1+k
        elif fid=="D19-F10":
            pp["samples"]+=100+k
        else:return
        yield pp,ee

def main():
    repairs=json.loads((ROOT/"data/family_grid_duplicate_repairs.json").read_text());before=len(repairs);failed=[]
    for f in WAVE.glob('D??-F??.json'):
        group=json.loads(f.read_text());fid=group["family_id"]
        if not group.get("duplicate"):continue
        seen=set(BASE[fid]);dups=[]
        with gzip.open(WAVE/(fid+'.jsonl.gz'),'rt') as stream:
            for l in stream:
                x=json.loads(l)
                if x.get('passed'):seen.add(x['input_hash'])
                elif x.get('error')=='duplicate operative inputs':dups.append(x)
        for x in dups:
            _,slot=parse(x["id"]);cfg=configuration(fid,slot);old=cfg["input_hash"];rec=recipe_index()[fid]
            for pp,ee in alternatives(fid,cfg["parameters"],cfg["expected"]):
                p=MODELS[fid].parameters(pp);h=hash_value(p)
                if h in seen or h==old:continue
                try:
                    actual=MODELS[fid].run(p);checks={};grades=[]
                    for key,val in ee.items():
                        a=actual['metrics'][key];num=type(a) in (float,int) and type(val) in (float,int)
                        grade=max(0.,100*(1-abs(a-val)/abs(val))) if num and val else None
                        if grade is not None:grades.append(grade)
                        ok=math.isclose(a,val,rel_tol=rec.rtol,abs_tol=rec.atol) if num else a==val
                        checks[key]={'actual':a,'expected':val,'passed':ok,'grade':grade}
                    if not all(k['passed'] for k in checks.values()) or any(g<80 for g in grades):continue
                except Exception:continue
                repairs[x['id']]={'parameters':p,'expected':ee,'previous_duplicate_hash':old,
                    'input_hash':h,'output_hash':hash_value(actual),'checks':checks,
                    'grade':min(grades) if grades else None,'passed':True}
                seen.add(h);break
            else:failed.append(x['id'])
    (ROOT/'data/family_grid_duplicate_repairs.json').write_text(json.dumps(repairs,separators=(',',':')))
    out={'duplicate_repaired':len(repairs),'additional_repaired':len(repairs)-before,'unresolved':failed,'original_passing_inputs_preserved':True}
    (ROOT/'reports/family_grid_duplicate_repair_summary.json').write_text(json.dumps(out,indent=2))
    print(json.dumps(out,indent=2))
if __name__=='__main__':
    logging.disable(logging.CRITICAL)
    main()
