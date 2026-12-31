"""Persistent versioned chip projects and linked educational logic-to-layout/electrothermal flow."""
from typing import Any as _EDAAny
from eda.architecture import handled_error as _eda_handled_error
from .observability import instrument
import copy,json,math,heapq
from itertools import product
from .catalog import canonical,hash_value
from .spec import require,positive,nonnegative,finite_tree
from .service import now,uid,audit,VERSION
from .digital import NET,order,GATES,truth
from .workflows import verilog
from .logic_advanced import share
from .geometry import STACK

DEFAULT={"name":"Logic block research design","net":NET,"tech":{"vdd_v":1.,"target_frequency_hz":1e8,"gate_delay_ns":.2,"wire_delay_ns_per_unit":.005,"gate_cap_f":1e-12,"wire_cap_f_per_unit":1e-14,"pdn_resistance_ohm":.1,"pitch_m":1e-4,"ambient_k":300.,"limit_k":350.,"limit_droop_v":.05,"setup_ns":.1,"uncertainty_ns":.1},"layers":[{"name":"Silicon","thickness":.001,"conductivity":10.},{"name":"Substrate","thickness":.001,"conductivity":20.}],"vectors":[{"a":0,"b":0,"c":0},{"a":1,"b":1,"c":0},{"a":0,"b":0,"c":1},{"a":0,"b":0,"c":0}]}
def validate_design(d: '_EDAAny') -> '_EDAAny':
    finite_tree(d);require(isinstance(d,dict) and set(d)==set(DEFAULT),"Project fields: name, net, tech, layers, vectors")
    require(isinstance(d["name"],str) and 1<=len(d["name"])<=100,"Project name required")
    n=d["net"];seq=order(n);require(1<=len(seq)<=40 and len(n["inputs"])<=8 and all(len(g["args"])<=4 for g in seq),"Prototype limit 1–40 gates, <=8 inputs, <=4 fan-in")
    require(not set(n["outputs"])&set(n["inputs"]),"Outputs must be gate outputs")
    require(set(d["tech"])==set(DEFAULT["tech"]),"Technology keys must match template")
    for k,v in d["tech"].items():
        if k in ("setup_ns","uncertainty_ns","wire_cap_f_per_unit","wire_delay_ns_per_unit"):nonnegative(**{k:v})
        else:positive(**{k:v})
    require(d["tech"]["ambient_k"]<d["tech"]["limit_k"] and d["tech"]["limit_droop_v"]<d["tech"]["vdd_v"],"Invalid temperature or voltage limits")
    require(isinstance(d["layers"],list) and 1<=len(d["layers"])<=4,"1–4 materials required")
    for l in d["layers"]:
        require(isinstance(l,dict) and set(l)=={"name","thickness","conductivity"} and isinstance(l["name"],str),"Invalid layer")
        positive(thickness=l["thickness"],conductivity=l["conductivity"])
    require(2<=len(d["vectors"])<=5000,"2–5000 vectors required")
    for v in d["vectors"]:require(set(v)==set(n["inputs"]) and all(x in (0,1) for x in v.values()),"Exact binary test vectors required")
    return copy.deepcopy(d)
def placement_and_route(net: '_EDAAny') -> 'dict[str, _EDAAny]':
    seq=order(net);level={i:0 for i in net["inputs"]};groups={0:list(net["inputs"])}
    for g in seq:
        k=1+max(level[x] for x in g["args"]);level[g["id"]]=k;groups.setdefault(k,[]).append(g["id"])
    # Every cell gets a unique 8x8 track tile. Separate output and input pin positions.
    pos={s:[3+level[s]*8,3+i*8] for lv in sorted(groups) for i,s in enumerate(groups[lv])}
    max_x=max(x for x,y in pos.values())+8;max_y=max(y for x,y in pos.values())+8
    require(max_x*max_y<=250000,"Routing grid size exceeded")
    pins={};pin_owner={};edges=[]
    for s,(x,y) in pos.items():pins[s]=(x+2,y,0);pin_owner[pins[s]]=s
    for g in seq:
        x,y=pos[g["id"]]
        for index,a in enumerate(g["args"]):
            dst=(x-2,y+index-2,0);require(dst not in pin_owner,"Pin collision");pin_owner[dst]=a;edges.append((a,g["id"],index,pins[a],dst))
    occupied={};routes=[]
    # 3 abstract routing layers, pin access on layer 0; all routing nodes have unit capacity by net.
    def path(src: '_EDAAny',dst: '_EDAAny',net: '_EDAAny') -> 'list[_EDAAny]':
        def h(v: '_EDAAny') -> '_EDAAny':return abs(v[0]-dst[0])+abs(v[1]-dst[1])+abs(v[2]-dst[2])
        q=[(h(src),0,src)];cost={src:0};prev={}
        while q:
            _,g,p=heapq.heappop(q)
            if cost[p]!=g:continue
            if p==dst:
                rev=[p]
                while p!=src:p=prev[p];rev.append(p)
                return list(reversed(rev))
            x,y,z=p
            for v in [(x+1,y,z),(x-1,y,z),(x,y+1,z),(x,y-1,z),(x,y,z+1),(x,y,z-1)]:
                i,j,k=v
                if not (0<=i<=max_x and 0<=j<=max_y and 0<=k<3):continue
                if v in pin_owner and pin_owner[v]!=net:continue
                if v in occupied and occupied[v]!=net:continue
                ng=g+1
                if ng<cost.get(v,math.inf):cost[v]=ng;prev[v]=p;heapq.heappush(q,(ng+h(v),ng,v))
        raise ValueError(f"Routing failed for {net}; no nonconflicting route in abstract grid")
    for a,b,i,src,dst in edges:
        pts=path(src,dst,a)
        for p in pts:occupied[p]=a
        routes.append({"source":a,"sink":b,"input_pin":i,"points":pts,"wire_units":sum(p[2]==q[2] for p,q in zip(pts,pts[1:])),"vias":sum(p[2]!=q[2] for p,q in zip(pts,pts[1:]))})
    return {"grid":[max_x+1,max_y+1,3],"positions":pos,"routes":routes,"unique_track_nodes":len(occupied),"routing_scope":"Three abstract generic layers, node-capacity check only; no foundry spacing, enclosure or DRC."}
def trace_activity(net: '_EDAAny',vectors: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    seq=order(net);previous=None;rises={k:0 for k in net["inputs"]+[g["id"] for g in seq]}
    for v in vectors:
        state=dict(v)
        for g in seq:state[g["id"]]=int(GATES[g["op"]]([state[x] for x in g["args"]]))
        if previous:
            for k in rises:rises[k]+=state[k]>previous[k]
        previous=state
    return {k:v/(len(vectors)-1) for k,v in rises.items()}
class Projects:
    def __init__(self: 'Projects',service: '_EDAAny') -> None:
        self.s=service
        with service.catalog.conn() as db:db.executescript("""
        CREATE TABLE IF NOT EXISTS projects(id TEXT PRIMARY KEY, name TEXT NOT NULL, created TEXT NOT NULL);
        CREATE TABLE IF NOT EXISTS project_revisions(project_id TEXT NOT NULL REFERENCES projects(id), revision INTEGER NOT NULL, created TEXT NOT NULL, design TEXT NOT NULL, design_hash TEXT NOT NULL, PRIMARY KEY(project_id,revision));
        CREATE TABLE IF NOT EXISTS project_builds(id TEXT PRIMARY KEY, project_id TEXT NOT NULL, revision INTEGER NOT NULL, design_hash TEXT NOT NULL, status TEXT NOT NULL, started TEXT NOT NULL, finished TEXT, evidence TEXT, report_hash TEXT, error TEXT, FOREIGN KEY(project_id,revision) REFERENCES project_revisions(project_id,revision));
        """)
    @instrument("project_create")
    def create(self: 'Projects',design: '_EDAAny') -> '_EDAAny':
        d=validate_design(design);pid=uid();h=hash_value(d)
        with self.s.catalog.conn() as db:
            db.execute("INSERT INTO projects VALUES(?,?,?)",(pid,d["name"],now()))
            db.execute("INSERT INTO project_revisions VALUES(?,?,?,?,?)",(pid,1,now(),canonical(d),h));audit(db,"project_created",pid,{"revision":1,"design_hash":h})
        return self.get(pid,1)
    @instrument("project_revise")
    def revise(self: 'Projects',pid: '_EDAAny',design: '_EDAAny',base_revision: 'int') -> '_EDAAny':
        d=validate_design(design);require(type(base_revision)is int and base_revision>=1,"Revision required")
        with self.s.catalog.conn() as db:
            db.execute("BEGIN IMMEDIATE");v=db.execute("SELECT max(revision) FROM project_revisions WHERE project_id=?",(pid,)).fetchone()[0]
            require(v==base_revision,"Stale project revision; reload")
            h=hash_value(d);v+=1;db.execute("UPDATE projects SET name=? WHERE id=?",(d["name"],pid));db.execute("INSERT INTO project_revisions VALUES(?,?,?,?,?)",(pid,v,now(),canonical(d),h));audit(db,"project_revised",pid,{"revision":v,"design_hash":h})
        return self.get(pid,v)
    def get(self: 'Projects',pid: '_EDAAny',revision: '_EDAAny'=None) -> 'dict[_EDAAny, _EDAAny]':
        with self.s.catalog.conn() as db:
            row=db.execute("SELECT * FROM project_revisions WHERE project_id=?"+(" AND revision=?" if revision is not None else " ORDER BY revision DESC LIMIT 1"),(pid,revision) if revision is not None else (pid,)).fetchone()
        if not row:raise KeyError("Unknown project or revision")
        o=dict(row);o["design"]=json.loads(o["design"]);require(hash_value(o["design"])==o["design_hash"],"Design hash mismatch");return o
    def list(self: 'Projects') -> 'list[_EDAAny]':
        with self.s.catalog.conn() as db:return [dict(r) for r in db.execute("SELECT p.*,max(r.revision) AS revision FROM projects p JOIN project_revisions r ON p.id=r.project_id GROUP BY p.id ORDER BY p.created DESC LIMIT 100")]
    def builds(self: 'Projects',pid: '_EDAAny') -> 'list[_EDAAny]':
        with self.s.catalog.conn() as db:return [dict(r) for r in db.execute("SELECT id,revision,status,started,finished,report_hash FROM project_builds WHERE project_id=? ORDER BY started DESC LIMIT 100",(pid,))]
    def get_build(self: 'Projects',bid: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
        with self.s.catalog.conn() as db:row=db.execute("SELECT * FROM project_builds WHERE id=?",(bid,)).fetchone()
        if not row:raise KeyError("Unknown build")
        d=dict(row);d["evidence"]=json.loads(d["evidence"]) if d["evidence"] else None
        if d["evidence"] is not None:require(hash_value(d["evidence"])==d["report_hash"],"Report hash mismatch")
        return d
    @instrument("project_build")
    def build(self: 'Projects',pid: '_EDAAny',revision: '_EDAAny'=None) -> '_EDAAny':
        p=self.get(pid,revision);d=p["design"];tech=d["tech"];bid=uid()
        with self.s.catalog.conn() as db:
            db.execute("INSERT INTO project_builds(id,project_id,revision,design_hash,status,started) VALUES(?,?,?,?,?,?)",(bid,pid,p["revision"],p["design_hash"],"running",now()))
            audit(db,"project_build_started",bid,{"project_id":pid,"revision":p["revision"]})
        logs=[];artifacts={};summary={}
        def run(fid: '_EDAAny',params: '_EDAAny',stage: '_EDAAny') -> '_EDAAny':
            r=self.s.run(self.s.catalog.fixture_id(fid),params,context={"project_id":pid,"project_revision":p["revision"],"build_id":bid,"stage":stage,"design_hash":p["design_hash"],"upstream_runs":[x["run_id"] for x in logs]})
            logs.append({"stage":stage,"family":fid,"allocation_id":r["allocation_id"],"run_id":r["id"],"status":r["status"],"input_hash":r["input_hash"],"output_hash":r["output_hash"],"source_design":r["source_design"],"metrics":r["result"]["metrics"] if r["result"] else None})
            require(r["status"]=="succeeded",f"{stage}: {r['error']}")
            return r["result"]
        try:
            syn=run("D07-F12",{"net":d["net"]},"Structural synthesis");n=syn["netlist"];artifacts["netlist"]=n
            require(run("D16-F10",{"left":d["net"],"right":n},"Exhaustive functional equivalence")["metrics"]["equivalent"],"Equivalence failed")
            artifacts["verilog"]=verilog(n,"engineering_design")
            layout=placement_and_route(n);artifacts["layout"]=layout
            if not layout["routes"]:raise ValueError("No routing connections")
            edges=[[r["source"],r["sink"],tech["gate_delay_ns"]+tech["wire_delay_ns_per_unit"]*(r["wire_units"]+r["vias"])] for r in layout["routes"]]
            sta=run("D11-F01",{"edges":edges,"endpoint":n["outputs"][0]},"Routed timing propagation");arrival=max(sta["arrivals_ns"][o] for o in n["outputs"])
            freq=min(tech["target_frequency_hz"],1e9/(arrival+tech["setup_ns"]+tech["uncertainty_ns"]))
            summary["max_path_ns"]=arrival;summary["selected_frequency_hz"]=freq
            timing=run("D11-F02",{"period":1e9/freq,"arrival":arrival,"setup":tech["setup_ns"],"uncertainty":tech["uncertainty_ns"]},"Timing-constrained frequency selection")
            activity=trace_activity(n,d["vectors"]);artifacts["switching_activity"]=activity
            cap=sum(activity[g["id"]] for g in n["gates"])*tech["gate_cap_f"]
            for r in layout["routes"]:cap+=activity[r["source"]]*r["wire_units"]*tech["wire_cap_f_per_unit"]
            power=run("D12-F01",{"alpha":1.,"c":cap,"v":tech["vdd_v"],"f":freq},"Activity-derived switching power")["metrics"]["power_w"]
            pdn=run("D12-F14",{"elements":[{"type":"V","a":"vdd","b":"0","value":tech["vdd_v"]},{"type":"R","a":"vdd","b":"load","value":tech["pdn_resistance_ohm"]},{"type":"I","a":"load","b":"0","value":power/tech["vdd_v"]}],"probe":"load","nominal":tech["vdd_v"]},"Power-derived PDN voltage drop")
            w=layout["grid"][0]*tech["pitch_m"];depth=layout["grid"][1]*tech["pitch_m"];volume=w*depth*sum(x["thickness"] for x in d["layers"])
            run("D18-F03",{"width":w,"depth":depth,"layers":d["layers"]},"Package BRep from routed die")
            thermal=run("D15-F01",{"width":w,"depth":depth,"layers":d["layers"],"nx":4,"ny":4,"nz_per_layer":2,"cold":tech["ambient_k"],"hot":tech["ambient_k"],"heat":power/volume},"Power-derived 3D heat simulation")
            mt=thermal["metrics"];require(abs(mt["generated_w"]-power)<=1e-8*max(1.,power),"Power and thermal energy do not reconcile")
            summary.update({"gates":len(n["gates"]),"connections":len(layout["routes"]),"total_wire_units":sum(x["wire_units"] for x in layout["routes"]),"dynamic_power_w":power,"droop_v":pdn["metrics"]["droop_v"],"max_temperature_k":mt["max_temperature_k"],"heat_generated_w":mt["generated_w"],"die_dimensions_m":[w,depth],"timing_slack_ns":timing["metrics"]["slack_ns"],"acceptance":{"timing":timing["metrics"]["slack_ns"]>=-1e-9,"voltage_drop":pdn["metrics"]["droop_v"]<=tech["limit_droop_v"],"temperature":mt["max_temperature_k"]<=tech["limit_k"]}})
            summary["meets_research_limits"]=all(summary["acceptance"].values());status="completed";error=None
        except Exception as e:status="failed";error=f"{type(e).__name__}: {_eda_handled_error(e)[:500]}"
        report={"project_id":pid,"revision":p["revision"],"design_hash":p["design_hash"],"solver_revision":VERSION,"stages":logs,"artifacts":artifacts,"summary":summary,"qualification":"not_qualified","scope":"Linked combinational JSON logic to abstract routing, derived STA, power/PDN and uniform-source 3D thermal. Research estimates; no standard-cell PDK, physical signoff, GDSII or real process qualification."}
        with self.s.catalog.conn() as db:
            db.execute("UPDATE project_builds SET status=?,finished=?,evidence=?,report_hash=?,error=? WHERE id=?",(status,now(),canonical(report),hash_value(report),error,bid));audit(db,"project_build_finished",bid,{"status":status,"report_hash":hash_value(report)})
        return self.get_build(bid)
