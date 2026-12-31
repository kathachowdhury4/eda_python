"""Local Python-rendered engineering dashboard and typed JSON API (no custom JavaScript)."""
from typing import Any as _EDAAny, Callable, Awaitable
import html,json,os,secrets,hmac,urllib.parse,time,logging
from .observability import context,emit,configure_logging,correlation_id,LOGGER
from .errors import public_error,EDAError
from fastapi import FastAPI,Request,HTTPException
from fastapi.responses import HTMLResponse,JSONResponse,Response,RedirectResponse
from starlette.middleware.trustedhost import TrustedHostMiddleware
from pydantic import BaseModel
from fastapi.exceptions import RequestValidationError
from starlette.exceptions import HTTPException as StarletteHTTPException
from .service import Service
from . import __version__
from .models import MODELS
from .spec import ValidationError,UnsupportedError,require
from .ai import TASKS
from .visuals import render,stl
from .catalog import read
CSS="""*{box-sizing:border-box}body{margin:0;background:#0b1421;color:#e0e9f4;font:14px system-ui,sans-serif;line-height:1.5}a{color:#69d8cf;text-decoration:none}a:hover{text-decoration:underline}header{height:64px;display:flex;align-items:center;justify-content:space-between;padding:0 30px;border-bottom:1px solid #26374a;background:#101c2c}header strong{font-size:20px;letter-spacing:-.5px}.sub{color:#8ea5bc;font-size:12px}nav{display:flex;gap:22px;flex-wrap:wrap}nav a{color:#b6c7d9}main{max-width:1420px;margin:auto;padding:28px 32px 60px}h1{font-size:28px;letter-spacing:-.75px;margin:0 0 5px}h2{font-size:18px;margin:0 0 14px}h3{font-size:14px;margin:0 0 8px}p{margin:0 0 14px}.muted{color:#9aafc4}.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(210px,1fr));gap:14px;margin:20px 0}.two{display:grid;grid-template-columns:minmax(300px,1fr) minmax(320px,1.4fr);gap:18px;margin:16px 0}.panel,.stat{background:#111e2f;border:1px solid #2a3c50;border-radius:10px;padding:18px;min-width:0}.stat b{display:block;font-size:30px;font-weight:650;line-height:1.3;letter-spacing:-1px}.stat span{color:#99b0c6;font-size:12px}.green{color:#69d8cf}.amber{color:#ffc678}table{border-collapse:collapse;width:100%;font-size:13px}th,td{vertical-align:top;text-align:left;padding:11px 10px;border-bottom:1px solid #26384b}th{color:#9aafc4;font-size:11px;letter-spacing:.07em;text-transform:uppercase}tr:hover td{background:#142539}.tablewrap{overflow-x:auto}.tag{display:inline-block;border:1px solid #385064;border-radius:20px;padding:2px 9px;font-size:11px;color:#b9c8da}.tag.ready{border-color:#326c69;color:#69d8cf}.tag.pending{color:#ffd295;border-color:#665136}label{display:block;color:#acbfd1;font-size:12px;margin-bottom:5px}input,select,textarea{border:1px solid #3b5067;background:#0b1523;color:#e0e9f4;border-radius:6px;font:inherit;padding:9px 11px;max-width:100%}textarea{width:100%;min-height:210px;font:12px ui-monospace,monospace;line-height:1.55;resize:vertical}button,.button{display:inline-block;cursor:pointer;background:#49bdb3;color:#071f25;font-weight:700;border:0;border-radius:6px;padding:10px 14px;font-size:13px}.button.secondary{background:#203247;color:#dce9f5;border:1px solid #3b5067}.formrow{display:flex;align-items:flex-end;gap:12px;flex-wrap:wrap;margin:12px 0}.formrow>div{flex:1;min-width:130px}.formrow input:not([type=checkbox]),.formrow select{width:100%}.notice{border-left:3px solid #d4a858;padding:10px 13px;background:#302a24;color:#f6d6a4;margin:16px 0}.code,pre{white-space:pre-wrap;overflow-wrap:anywhere;background:#0a1522;padding:12px;border-radius:6px;font:12px ui-monospace,monospace;color:#b9cde0}.preview{width:100%;border-radius:8px;background:#101c2c}.bar{height:5px;background:#26384b;border-radius:4px;overflow:hidden;margin-top:8px}.bar i{display:block;height:100%;background:#5ac9bf}.compact{margin:0}.row{display:flex;align-items:center;justify-content:space-between;gap:10px;flex-wrap:wrap}.faint{font-size:12px;color:#819bb5}.empty{padding:32px;text-align:center;color:#9aafc4}@media(max-width:760px){header{height:auto;align-items:flex-start;gap:10px;flex-direction:column;padding:14px 18px}main{padding:18px}.two{grid-template-columns:1fr}nav{gap:12px}}@media print{body{background:white;color:black}header,button,.no-print{display:none}main{max-width:none;padding:10px}.panel,.stat{background:white;border:1px solid #999;color:#111}.muted,.sub,.faint,th{color:#333}a{color:#111}pre,.code{color:#111;background:#eee}tr:hover td{background:transparent}.notice{background:#f5f0dd;color:#111}}"""
def esc(s: object) -> str:return html.escape(str(s),quote=True)
def dump(x: '_EDAAny') -> '_EDAAny':return esc(json.dumps(x,ensure_ascii=False,indent=2,default=str))
def page(title: '_EDAAny',content: '_EDAAny') -> '_EDAAny':
    return HTMLResponse(f'<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>{esc(title)} · EDA Studio</title><style>{CSS}</style></head><body><header><div><strong>EDA Studio</strong><div class="sub">Python engineering workbench</div></div><nav aria-label="Main navigation"><a href="/">Overview</a><a href="/projects">Projects</a><a href="/3d">3D explorer</a><a href="/runtime-3d">Live 3D</a><a href="/project-workflow">Project workflow</a><a href="/u096">Advanced solvers</a><a href="/u097">Multiphysics workbench</a><a href="/catalog?runnable=1">Models</a><a href="/runs">Runs</a><a href="/trace">BRD trace</a><a href="/assistant">AI workbench</a><a href="/compiler">Hardware compiler</a><a href="/docs">API</a></nav></header><main>{content}</main></body></html>')
def tag(isready: '_EDAAny') -> 'str':return '<span class="tag ready">Reference fixture</span>' if isready else '<span class="tag pending">Allocation only</span>'
def stat(n: '_EDAAny',label: '_EDAAny') -> 'str':return f'<div class="stat"><span>{esc(label)}</span><b>{esc(n)}</b></div>'
def table(headers: 'list[object]', rows: 'list[list[str]]') -> str:
    return '<div class="tablewrap"><table><thead><tr>'+''.join(f'<th>{esc(h)}</th>' for h in headers)+'</tr></thead><tbody>'+''.join('<tr>'+''.join(f'<td>{c}</td>' for c in r)+'</tr>' for r in rows)+'</tbody></table></div>'
def create_app(db_path: 'str | os.PathLike[str] | None'=None, *, configure_logs: bool=True, service: 'Service | None'=None) -> FastAPI:
    if configure_logs and not any(getattr(h,"eda_managed",False) for h in LOGGER.handlers):configure_logging()
    s=service if service is not None else Service(db_path);token=os.environ.get("EDA_API_TOKEN") or secrets.token_urlsafe(32)
    app=FastAPI(title="EDA Studio",version=__version__,description="Local prototype: allocation registry, executable fixtures and provenance.")
    app.add_middleware(TrustedHostMiddleware,allowed_hosts=["127.0.0.1","localhost","[::1]","testserver"])
    app.state.service=s;app.state.local_token=token
    hidden, authorize, form = _register_security(app, token)
    _register_catalog_pages(app, s, hidden, form)
    _register_analysis_pages(app, s, hidden, form)
    _register_compiler_and_compact_routes(app, s, hidden, authorize, form)
    _register_service_api(app, s, authorize)
    _register_project_routes(app, s, hidden, authorize, form)
    _register_runtime_routes(app, hidden, authorize, form, token)
    _register_u096_routes(app, hidden, authorize, form)
    _register_u097_routes(app, hidden, authorize, form)
    return app


class RunBody(BaseModel):allocation_id:str;parameters:dict|None=None
class PlanBody(BaseModel):task:str;parameters:dict|None=None
class ApprovalBody(BaseModel):plan_hash:str;confirm:bool
class AskBody(BaseModel):query:str;generate:bool=False


def _register_security(app: FastAPI, token: str) -> 'tuple[Callable[[], str], Callable[[str | None], None], Callable[[Request], Awaitable[dict[str, str]]]]':
    @app.middleware("http")
    async def trace_request(request: '_EDAAny',call_next: '_EDAAny') -> '_EDAAny':
        with context(request.headers.get("X-Correlation-ID")) as cid:
            start=time.perf_counter()
            try:response=await call_next(request)
            except Exception as exc:
                problem=public_error(exc);emit(logging.ERROR,"request_failed",error_code=problem["code"],error_type=type(exc).__name__,http_method=request.method,http_status=problem["http_status"])
                response=JSONResponse({**problem,"correlation_id":cid},status_code=problem["http_status"])
            response.headers["X-Correlation-ID"]=cid
            emit(logging.INFO,"request_finished",http_method=request.method,http_status=response.status_code,duration_ms=round((time.perf_counter()-start)*1000,3))
            return response

    def hidden() -> 'str':return f'<input type="hidden" name="token" value="{esc(token)}">'
    def authorize(given: '_EDAAny') -> None:
        if not isinstance(given,str) or not hmac.compare_digest(token,given):raise HTTPException(403,"Missing/invalid local write token")
    async def form(req: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
        raw=await req.body();require(len(raw)<=500000,"Form data exceeds limit")
        d=urllib.parse.parse_qs(raw.decode(),keep_blank_values=True,max_num_fields=15);p={k:v[-1] for k,v in d.items()};authorize(p.pop("token",None));return p
    @app.exception_handler(EDAError)
    async def invalid(req: '_EDAAny',e: '_EDAAny') -> '_EDAAny':
        problem=public_error(e)
        emit(logging.WARNING,"api_rejected",error_code=problem["code"],http_status=problem["http_status"])
        if req.url.path.startswith("/api/"):return JSONResponse({**problem,"correlation_id":correlation_id()},status_code=problem["http_status"])
        response=page("Cannot proceed",f'<h1>Cannot proceed</h1><div class="notice">{esc(problem["error"])}</div><a href="/catalog">Return to model catalog</a>');response.status_code=problem["http_status"];return response
    @app.exception_handler(KeyError)
    async def missing(req: '_EDAAny',e: '_EDAAny') -> '_EDAAny':return JSONResponse({**public_error(e),"correlation_id":correlation_id()},status_code=404)
    @app.exception_handler(RequestValidationError)
    async def request_invalid(req: '_EDAAny',e: '_EDAAny') -> '_EDAAny':
        emit(logging.WARNING,"api_schema_rejected",error_code="INVALID_REQUEST",http_status=422)
        return JSONResponse({"code":"INVALID_REQUEST","error":"Request fields do not satisfy the API schema.","correlation_id":correlation_id()},status_code=422)
    @app.exception_handler(StarletteHTTPException)
    async def http_error(req: '_EDAAny',e: '_EDAAny') -> '_EDAAny':
        codes={401:"UNAUTHENTICATED",403:"FORBIDDEN",404:"NOT_FOUND",405:"METHOD_NOT_ALLOWED",429:"RATE_LIMIT"}
        return JSONResponse({"code":codes.get(e.status_code,"HTTP_ERROR"),"error":"Request rejected.","correlation_id":correlation_id()},status_code=e.status_code)
    return hidden, authorize, form


def _register_catalog_pages(app: FastAPI, s: Service, hidden: Callable[[], str], form: Callable[[Request], Awaitable[dict[str, str]]]) -> None:
    @app.get("/",response_class=HTMLResponse, response_model=None)
    def home() -> '_EDAAny':
        c=s.catalog.counts();families=s.catalog.families();ds=s.catalog.domains()
        domain_rows=[]
        for d in ds:
            count=sum(fid.startswith(d["domain_id"]+"-") for fid in MODELS);frac=count/d["family_count"]*100
            domain_rows.append([f'<a href="/catalog?domain={d["domain_id"]}&runnable=1">{esc(d["domain"])}</a>',esc(d["allocation"]),f'{count} / {d["family_count"]}<div class="bar"><i style="width:{frac:.2f}%"></i></div>'])
        recent=s.list_runs(5)
        data=table(["Domain","Allocations","Executable families"],domain_rows)
        body='<h1>Engineering overview</h1><p class="muted">Explore model allocations, run bounded solvers, and inspect evidence.</p><div class="grid">'+stat(f'{c["allocations"]:,}',"Original allocation IDs")+stat(c["families"],"Candidate model families")+stat(c["runnable_fixtures"],"Executable reference fixtures")+stat(c["qualified"],"Independently qualified")+stat(c["runs"],"Recorded runs")+'</div>'
        body+='<div class="notice">Prototype. Allocations are not executable or foundry-qualified unless explicitly marked; all current fixtures are unqualified.</div>'
        body+='<div class="two"><section class="panel"><h2>Quick simulation</h2>'
        for fid,name in [("D15-F01","3D thermal FEM"),("D04-F01","DC circuit solver"),("D10-F02","Grid routing"),("D19-F01","ML surrogate"),("D18-F03","CAD layer stack")]:
            body+=f'<p><a class="button secondary" href="/model/{s.catalog.fixture_id(fid)}">{esc(name)}</a></p>'
        body+='</section><section class="panel"><h2>Recent runs</h2>'+ (table(["Run","Family","Status"],[[f'<a href="/run/{r["id"]}">{r["id"][:10]}</a>',esc(r["family"]),esc(r["status"])] for r in recent]) if recent else '<div class="empty">No runs yet. Choose a reference fixture to begin.</div>')+'</section></div><section class="panel"><h2>Domain coverage</h2>'+data+'</section>'
        return page("Overview",body)
    @app.get("/catalog",response_class=HTMLResponse, response_model=None)
    def catalog(q:str="",domain:str="",runnable:int=0,offset:int=0) -> '_EDAAny':
        x=s.catalog.search(q,domain,bool(runnable),50,offset)
        opts='<option value="">All domains</option>'+''.join(f'<option value="{d["domain_id"]}" {"selected" if d["domain_id"]==domain else ""}>{esc(d["domain"])}</option>' for d in s.catalog.domains())
        rows=[[f'<a href="/model/{r["id"]}">{r["id"]}</a>',esc(r["name"]),esc(r["family"]),esc(r["profile"]),('<span class="tag ready">Bound exploratory</span>' if r["runtime_status"]=="bound_exploratory" else tag(r["runnable"]))] for r in x["items"]]
        def link(off: '_EDAAny',label: '_EDAAny') -> 'str':return f'<a class="button secondary" href="/catalog?{esc(urllib.parse.urlencode(dict(q=q,domain=domain,runnable=runnable,offset=off)))}">{label}</a>'
        body=f'<h1>Model catalog</h1><p class="muted">Search original allocation IDs, families, and reference fixtures.</p><form class="formrow" method="get"><div><label>Search</label><input name="q" value="{esc(q)}" placeholder="Name, family, or EDA ID"></div><div><label>Domain</label><select name="domain">{opts}</select></div><label><input type="checkbox" name="runnable" value="1" {"checked" if runnable else ""}> Executable only</label><button>Search</button></form><section class="panel"><div class="row"><h2>{x["total"]:,} results</h2><span class="muted">{x["offset"]+1 if x["items"] else 0}–{x["offset"]+len(x["items"])}</span></div>'+table(["Allocation","Family name","Family ID","Profile","Runtime status"],rows)
        body+='<div class="formrow">'+(link(max(0,offset-50),"Previous") if offset>0 else "")+(link(offset+50,"Next") if offset+50<x["total"] else "")+'</div></section>'
        return page("Model catalog",body)
    @app.get("/model/{id}",response_class=HTMLResponse, response_model=None)
    def model_page(id:str) -> '_EDAAny':
        r=s.catalog.get(id);runtime=r["runtime"];m=MODELS.get(r["family_id"])
        body=f'<p class="muted"><a href="/catalog">Model catalog</a> / {esc(id)}</p><h1>{esc(r["family_name"])}</h1><div class="row"><p class="muted">{esc(r["family_id"])} · {esc(r["route_label"])} · {esc(r["profile_name"])}</p>{tag(runtime["status"]=="reference_fixture")}</div><div class="two"><section class="panel"><h2>Configuration</h2>'
        if runtime["status"] in ("reference_fixture","bound_exploratory"):
            body+=f'<p>{esc(m.scope)}</p><form method="post" action="/simulate/{id}">{hidden()}<label for="params">Parameters ({esc(m.unit)})</label><textarea id="params" name="params" spellcheck="false">{dump(runtime["parameters"])}</textarea><p class="faint">Edits create exploratory runs. The original allocation record is unchanged.</p><button>Run solver</button></form>'
        elif runtime["status"]=="allocated_not_runnable" and m:
            body+=f'<div class="notice">Unbound profile: {esc(r["profile_definition"])}. Review applicability and provide distinct parameters before binding.</div><form method="post" action="/model/{id}/bind">{hidden()}<label>Parameters</label><textarea name="params">{dump(m.defaults)}</textarea><label>Profile admissibility rationale</label><textarea name="reason" style="min-height:60px" required></textarea><button>Validate and bind exploratory configuration</button></form>'
        else:body+='<div class="notice">This allocation is unbound, stale or has no implemented family. It cannot be run.</div>' 
        body+=f'</section><section class="panel"><h2>Design trace</h2><p><strong>Design:</strong> {esc(r["design_id"])}</p><p><strong>Family test plan:</strong> {esc(r["family_verification_contract_id"])}</p><p><strong>Configuration test plan:</strong> {esc(r["configuration_test_plan_id"])}</p><p><strong>BRD IDs:</strong> {esc(", ".join(r["domain_requirement_ids"]))}</p><p><strong>Benchmarks:</strong> {esc(", ".join(r["benchmark_refs"]))}</p><div class="notice">Qualification: not qualified. Design mappings do not constitute passed BRD acceptance tests.</div></section></div>'
        return page("Model",body)
    @app.post("/simulate/{id}", response_model=None)
    async def simulate(id:str,req:Request) -> '_EDAAny':
        from starlette.concurrency import run_in_threadpool
        p=await form(req)
        try:params=json.loads(p.get("params","{}"))
        except json.JSONDecodeError as e:raise ValidationError("Invalid JSON parameters") from e
        r=await run_in_threadpool(s.run,id,params);return RedirectResponse("/run/"+r["id"],303)
    @app.post("/model/{id}/bind", response_model=None)
    async def bind_model(id:str,req:Request) -> '_EDAAny':
        from starlette.concurrency import run_in_threadpool
        p=await form(req)
        try:params=json.loads(p.get("params","{}"))
        except json.JSONDecodeError as e:raise ValidationError("Invalid parameter JSON") from e
        await run_in_threadpool(s.bind_configuration,id,params,p.get("reason",""));return RedirectResponse("/model/"+id,303)
    @app.get("/runs",response_class=HTMLResponse, response_model=None)
    def runs() -> '_EDAAny':
        return page("Run history",'<h1>Run history</h1><p class="muted">Audit-linked solver execution records.</p><section class="panel">'+table(["Run ID","Allocation","Family","State","Kind","Created"],[[f'<a href="/run/{r["id"]}">{r["id"][:12]}</a>',esc(r["allocation_id"]),esc(r["family"]),esc(r["status"]),esc(r["kind"]),esc(r["created"])] for r in s.list_runs(100)])+'</section>')
    @app.get("/run/{id}",response_class=HTMLResponse, response_model=None)
    def run_page(id:str) -> '_EDAAny':
        r=s.get_run(id);out=r.get("result");body=f'<p class="muted"><a href="/runs">Run history</a> / {esc(id[:12])}</p><h1>Simulation result</h1><p class="muted">{esc(r["family"])} · {esc(r["status"])} · {esc(r["kind"])}</p>'
        if out:
            body+='<div class="two"><section class="panel"><h2>Computed metrics</h2>'+table(["Metric","Value"],[[esc(k),esc(f'{v:.9g}' if type(v) in (float,int) else v)] for k,v in out["metrics"].items()])+'</section><section class="panel"><h2>Results view</h2>'
            body+=f'<img class="preview" src="/run/{id}/plot.png" alt="Computed result visualization">'
            if out.get("geometry"):
                body+=f'<div class="formrow"><a class="button secondary" href="/run/{id}/plot.png?elevation=60&azimuth=30">Alternate view</a><a class="button" href="/run/{id}/viewer">Interactive 3D</a><a class="button secondary" href="/run/{id}/mesh.stl">Export STL (mm)</a></div>'
            body+='</section></div>'
        else:body+=f'<div class="notice">{esc(r["error"] or r["status"])}</div>'
        body+=f'<section class="panel"><h2>Reproducibility</h2><p>Design {esc(r["source_design"])} · solver revision {esc(r["solver_revision"])}</p><div class="code">Input SHA-256: {esc(r["input_hash"])}\nOutput SHA-256: {esc(r["output_hash"])}</div><p class="notice">Not independently qualified.</p><a class="button secondary" href="/api/runs/{id}">Full JSON evidence</a></section>'
        return page("Run result",body)


def _register_analysis_pages(app: FastAPI, s: Service, hidden: Callable[[], str], form: Callable[[Request], Awaitable[dict[str, str]]]) -> None:
    @app.get("/3d",response_class=HTMLResponse, response_model=None)
    def viewer_gallery() -> '_EDAAny':
        from .viewer import gallery,html_viewer
        return HTMLResponse(html_viewer(gallery()))
    @app.get("/run/{id}/viewer",response_class=HTMLResponse, response_model=None)
    def run_viewer(id:str) -> '_EDAAny':
        from .viewer import scene,html_viewer
        from .models import MODELS
        run=s.get_run(id);require(run["status"]=="succeeded" and run["result"].get("geometry"),"No solved 3D result")
        return HTMLResponse(html_viewer([scene(MODELS[run["family"]].label,run["family"],run["result"],MODELS[run["family"]].scope,run["params"])]))
    @app.get("/run/{id}/plot.png", response_model=None)
    def plot(id:str,elevation:float=24,azimuth:float=-53) -> '_EDAAny':
        r=s.get_run(id);require(r["result"] is not None,"No successful output")
        return Response(render(r["result"],elevation,azimuth),media_type="image/png")
    @app.get("/run/{id}/mesh.stl", response_model=None)
    def mesh_export(id:str) -> '_EDAAny':
        r=s.get_run(id);require(r["result"] is not None,"No successful output")
        return Response(stl(r["result"]),media_type="model/stl",headers={"Content-Disposition":f'attachment; filename="{id}.stl"'})
    @app.get("/trace",response_class=HTMLResponse, response_model=None)
    def trace(q:str="") -> '_EDAAny':
        rows=s.catalog.requirements();q=q.lower();selected=[r for r in rows if not q or q in (r["brd_id"]+" "+r["brd_requirement"]).lower()]
        body=f'<h1>BRD traceability</h1><p class="muted">All {len(rows)} original requirement IDs retained. No full acceptance contract has been independently passed.</p><form class="formrow"><div><label>Search requirements</label><input name="q" value="{esc(q)}"></div><button>Search</button></form><section class="panel">'+table(["Requirement","Design owner","Planned test","Acceptance","State"],[[esc(r["brd_id"]+" — "+r["brd_requirement"]),esc(r["design_owner"]),esc(r["proposed_test_id"]),esc(r["acceptance_contract"]),'<span class="tag pending">Planned / partial only</span>'] for r in selected])+'</section>'
        return page("Traceability",body)
    @app.get("/assistant",response_class=HTMLResponse, response_model=None)
    def assistant() -> '_EDAAny':
        opts=''.join(f'<option>{esc(k)}</option>' for k in TASKS)
        return page("AI workbench",f'<h1>AI workbench</h1><p class="muted">Grounded document retrieval and bounded solver planning.</p><div class="two"><section class="panel"><h2>Ask design knowledge</h2><form method="post" action="/ask">{hidden()}<label>Question</label><textarea name="query" style="min-height:90px">How is thermal simulation validated?</textarea><label><input type="checkbox" name="generate" value="1"> Generate with configured local LLM</label><button>Retrieve evidence</button></form><p class="faint">Generation is optional and requires your own local model. No remote provider configured.</p></section><section class="panel"><h2>Solver agent</h2><form method="post" action="/plan">{hidden()}<label>Allowlisted task</label><select name="task">{opts}</select><p class="muted">Review the exact operation before executing. No arbitrary actions.</p><button>Create plan</button></form></section></div>')
    @app.post("/ask", response_model=None)
    async def ask(req:Request) -> '_EDAAny':
        from starlette.concurrency import run_in_threadpool
        p=await form(req);r=await run_in_threadpool(s.ask,p.get("query",""),p.get("generate")=="1")
        body=f'<h1>Knowledge result</h1><p class="notice">{esc(r["warning"])}</p>'
        if "answer" in r:body+=f'<section class="panel"><h2>Generated answer</h2><pre>{esc(r["answer"])}</pre></section>'
        body+='<div class="grid">'+''.join(f'<section class="panel"><h3>{esc(d["id"])}</h3><p>{esc(d["text"])}</p></section>' for d in r["sources"])+'</div><a href="/assistant">Back to AI workbench</a>'
        return page("Knowledge result",body)
    @app.post("/plan", response_model=None)
    async def plan_form(req:Request) -> '_EDAAny':
        p=await form(req);r=s.make_plan(p.get("task",""));return RedirectResponse("/plan/"+r["id"],303)
    @app.get("/plan/{id}",response_class=HTMLResponse, response_model=None)
    def plan_view(id:str) -> '_EDAAny':
        r=s.get_plan(id);body=f'<h1>Agent plan</h1><p class="muted">{esc(r["status"])}</p><section class="panel"><pre>{dump(r["plan"])}</pre><p class="code">Plan hash: {esc(r["plan_hash"])}</p>'
        if r["status"]=="pending_approval":body+=f'<form method="post" action="/plan/{id}/approve">{hidden()}<input type="hidden" name="hash" value="{esc(r["plan_hash"])}"><label><input type="checkbox" name="confirm" value="1" required> I approve this specific solver operation.</label><button>Approve and execute</button></form>'
        elif r["run_id"]:body+=f'<a href="/run/{r["run_id"]}">View audited run</a>'
        return page("Agent plan",body+"</section>")
    @app.post("/plan/{id}/approve", response_model=None)
    async def approve(id:str,req:Request) -> '_EDAAny':
        from starlette.concurrency import run_in_threadpool
        p=await form(req);r=await run_in_threadpool(s.approve_execute,id,p.get("hash",""),p.get("confirm")=="1");return RedirectResponse("/plan/"+r["id"],303)


def _register_compiler_and_compact_routes(app: FastAPI, s: Service, hidden: Callable[[], str], authorize: Callable[[str | None], None], form: Callable[[Request], Awaitable[dict[str, str]]]) -> None:
    class CompilerBody(BaseModel):
        source:str
        language:str="python"
        gate_proof:bool=True
        require_proof:bool=False
        analyze_gates:bool=False
        layout_preview:bool=False
        timing_corners:dict|None=None
        route_grid:bool=False
        routing_rules:dict|None=None
        interconnect_options:dict|None=None
        thermal_options:dict|None=None
    @app.post("/api/compiler/compile", response_model=None)
    def api_compile_hardware(body:CompilerBody,request:Request) -> '_EDAAny':
        from .upgrade066.compiler import compile_project
        authorize(request.headers.get("X-EDA-Token"))
        return compile_project(body.source,language=body.language,gate_proof=body.gate_proof,require_proof=body.require_proof,analyze_gates=body.analyze_gates,layout_preview=body.layout_preview,timing_corners=body.timing_corners,route_grid=body.route_grid,routing_rules=body.routing_rules,interconnect_options=body.interconnect_options,thermal_options=body.thermal_options)
    @app.get("/compiler",response_class=HTMLResponse, response_model=None)
    def compiler_form() -> '_EDAAny':
        from .upgrade066.compiler import DEFAULT_SOURCE
        return page("Hardware compiler",f'<h1>Hardware compiler</h1><p class="muted">Python DSL or restricted C++ to SystemVerilog; bounded exhaustive gate verification where supported.</p><section class="panel"><form method="post">{hidden()}<label for="language">Source language</label><select id="language" name="language"><option value="python">Python hardware DSL</option><option value="cpp">C++ unsigned expression</option></select><label for="source">Hardware source</label><textarea id="source" name="source" required>{esc(DEFAULT_SOURCE)}</textarea><label><input type="checkbox" name="require_proof" value="yes"> Require independent gate proof</label><label><input type="checkbox" name="analyze_gates" value="yes"> Analyze abstract gate fault coverage</label><label><input type="checkbox" name="layout_preview" value="yes"> Generate conceptual 3D topology</label><label><input type="checkbox" name="route_grid" value="yes"> Attempt legal research-grid routing (small designs)</label><button>Compile and verify</button></form></section>')
    @app.post("/compiler",response_class=HTMLResponse, response_model=None)
    async def compiler_submit(req:Request) -> '_EDAAny':
        from .upgrade066.compiler import compile_project
        from starlette.concurrency import run_in_threadpool
        p=await form(req)
        result=await run_in_threadpool(compile_project,p.get("source",""),language=p.get("language","python"),require_proof=p.get("require_proof")=="yes",analyze_gates=p.get("analyze_gates")=="yes",layout_preview=p.get("layout_preview")=="yes",route_grid=p.get("route_grid")=="yes")
        proof=result["gate_proof"]
        summary={k:proof[k] for k in ("status","checked","failed","reason","scope") if k in proof}
        extra=""
        if result["gate_analysis"]["status"]=="COMPUTED":
            a=result["gate_analysis"];extra+=f'<section class="panel"><h2>Abstract gate analysis</h2><pre>{dump(a["structure"])}</pre><p>Single stuck-at coverage: {esc(a["fault_coverage"]["coverage"]):s}</p></section>'
        if result["layout_preview"]["status"]=="GENERATED":
            from .upgrade066.gate_geometry import viewer_html
            html=viewer_html(result["layout_preview"])
            extra+=f'<section class="panel"><h2>Conceptual gate topology</h2><iframe title="Conceptual gate topology" sandbox="allow-scripts" style="width:100%;height:650px;border:0" srcdoc="{esc(html)}"></iframe></section>'
        if result["grid_routing"]["status"]=="PASS":
            from .upgrade067.geometry import viewer
            html=viewer(result["grid_routing"])
            extra+=f'<section class="panel"><h2>Verified research-grid routing</h2><pre>{dump(result["grid_routing"]["metrics"])}</pre><iframe title="Routed geometry" sandbox="allow-scripts" style="width:100%;height:650px;border:0" srcdoc="{esc(html)}"></iframe></section>'
        return page("Compiler result",f'<h1>Compiler result</h1><a href="/compiler">Compile another design</a><div class="grid">{stat(proof["status"],"Abstract gate proof")}{stat(proof.get("checked",0),"Vectors checked")}</div><div class="two"><section class="panel"><h2>SystemVerilog</h2><pre>{esc(result["rtl"])}</pre></section><section class="panel"><h2>Intermediate representation</h2><pre>{dump(result["ir"])}</pre></section></div><section class="panel"><h2>Verification evidence</h2><pre>{dump(summary)}</pre><p class="notice">External RTL simulation, physical synthesis and signoff have not been run.</p></section>'+extra)
    @app.get("/api/health", response_model=None)
    def health() -> '_EDAAny':return {"status":"ready","scope":"local prototype","version":__version__}
    @app.get("/api/catalog", response_model=None)
    def api_catalog(q:str="",domain:str="",runnable:bool=False,limit:int=50,offset:int=0) -> '_EDAAny':return s.catalog.search(q,domain,runnable,limit,offset)
    @app.get("/api/catalog/{id}", response_model=None)
    def api_model(id:str) -> '_EDAAny':return s.catalog.get(id)
    class DispatchBody(BaseModel):parameters:dict|None=None;preview:dict|None=None
    @app.get("/api/contracts/{id}", response_model=None)
    def api_contract(id:str) -> '_EDAAny':
        from .contracts import contract
        return contract(s.catalog.get(id))
    @app.post("/api/contracts/{id}/dispatch", response_model=None)
    def api_dispatch(id:str,body:DispatchBody,request:Request) -> '_EDAAny':
        from .contracts import dispatch
        authorize(request.headers.get("X-EDA-Token"))
        return dispatch(s,id,body.parameters,body.preview)
    class MeshBody(BaseModel):parameters:dict
    @app.post("/api/mesh/{operation}", response_model=None)
    def api_mesh(operation:str,body:MeshBody,request:Request) -> '_EDAAny':
        from .mesh_solver import run_mesh_operation
        authorize(request.headers.get("X-EDA-Token"))
        return run_mesh_operation(operation,body.parameters)
    @app.get("/api/compact-research/inventory", response_model=None)
    def compact_research_inventory() -> '_EDAAny':
        from .compact_research import inventory
        return inventory()
    @app.get("/api/compact-research/{family}/{slot}", response_model=None)
    def compact_research_configuration(family:str,slot:int) -> '_EDAAny':
        from .compact_research import configuration
        return configuration(family,slot)
    @app.post("/api/compact-research/{family}/{slot}/solve", response_model=None)
    def compact_research_solve(family:str,slot:int,request:Request) -> '_EDAAny':
        from .compact_research import solve
        authorize(request.headers.get("X-EDA-Token"))
        return solve(family,slot)
    @app.post("/api/compact-research/{family}/{slot}/validate", response_model=None)
    def compact_research_validate(family:str,slot:int,request:Request) -> '_EDAAny':
        from .compact_research import validate
        authorize(request.headers.get("X-EDA-Token"))
        return validate(family,slot)
    class CompactLoadLineBody(BaseModel):
        supply_v:float
        load_ohm:float
        parameters:dict|None=None
    @app.post("/api/compact-research/{family}/load-line", response_model=None)
    def compact_research_load_line(family:str,body:CompactLoadLineBody,request:Request) -> '_EDAAny':
        from .compact_research_circuit import solve
        authorize(request.headers.get("X-EDA-Token"))
        return solve(family,body.supply_v,body.load_ohm,body.parameters)


def _register_service_api(app: FastAPI, s: Service, authorize: Callable[[str | None], None]) -> None:
    @app.get("/api/family-grid/summary", response_model=None)
    def grid_summary() -> '_EDAAny':
        from .family_grid import summary
        return summary()
    @app.get("/api/family-grid/catalog/{family}", response_model=None)
    def grid_catalog(family:str,offset:int=0,limit:int=20) -> '_EDAAny':
        from .family_grid import page
        return page(family,offset,limit)
    @app.get("/api/family-grid/configuration/{id}", response_model=None)
    def grid_configuration(id:str) -> '_EDAAny':
        from .family_grid import parse,configuration
        return configuration(*parse(id))
    @app.post("/api/family-grid/solve/{id}", response_model=None)
    def grid_solve(id:str,request:Request) -> '_EDAAny':
        from .family_grid import parse,solve
        authorize(request.headers.get("X-EDA-Token"))
        return solve(*parse(id))
    @app.post("/api/family-grid/validate/{id}", response_model=None)
    def grid_validate(id:str,request:Request) -> '_EDAAny':
        from .family_grid import parse,validate
        authorize(request.headers.get("X-EDA-Token"))
        return validate(*parse(id))
    @app.get("/api/summary", response_model=None)
    def summary() -> '_EDAAny':return s.catalog.counts()
    @app.get("/api/requirements", response_model=None)
    def requirements() -> '_EDAAny':return s.catalog.requirements()
    @app.post("/api/runs",status_code=201, response_model=None)
    def api_run(body:RunBody,request:Request) -> '_EDAAny':authorize(request.headers.get("X-EDA-Token"));return s.run(body.allocation_id,body.parameters)
    @app.get("/api/runs/{id}", response_model=None)
    def api_run_get(id:str) -> '_EDAAny':return s.get_run(id)
    @app.get("/api/runs", response_model=None)
    def api_runs() -> '_EDAAny':return s.list_runs()
    @app.post("/api/plans",status_code=201, response_model=None)
    def api_plan(body:PlanBody,request:Request) -> '_EDAAny':authorize(request.headers.get("X-EDA-Token"));return s.make_plan(body.task,body.parameters)
    @app.post("/api/plans/{id}/approve", response_model=None)
    def api_approve(id:str,body:ApprovalBody,request:Request) -> '_EDAAny':authorize(request.headers.get("X-EDA-Token"));return s.approve_execute(id,body.plan_hash,body.confirm)
    @app.get("/api/plans/{id}", response_model=None)
    def api_plan_get(id:str) -> '_EDAAny':return s.get_plan(id)
    @app.post("/api/ask", response_model=None)
    def api_ask(body:AskBody,request:Request) -> '_EDAAny':authorize(request.headers.get("X-EDA-Token"));return s.ask(body.query,body.generate)
    class BindBody(BaseModel):parameters:dict;reason:str
    class BatchBody(BaseModel):ids:list[str];workers:int=2
    @app.post("/api/catalog/{id}/bind",status_code=201, response_model=None)
    def api_bind(id:str,body:BindBody,request:Request) -> '_EDAAny':authorize(request.headers.get("X-EDA-Token"));return s.bind_configuration(id,body.parameters,body.reason)
    @app.post("/api/batch", response_model=None)
    def api_batch(body:BatchBody,request:Request) -> '_EDAAny':authorize(request.headers.get("X-EDA-Token"));return s.run_batch(body.ids,body.workers)


def _register_project_routes(app: FastAPI, s: Service, hidden: Callable[[], str], authorize: Callable[[str | None], None], form: Callable[[Request], Awaitable[dict[str, str]]]) -> None:
    from .projects import Projects,DEFAULT
    pro=Projects(s)
    @app.get("/projects",response_class=HTMLResponse, response_model=None)
    def project_list() -> '_EDAAny':
        rows=pro.list()
        body='<h1>Engineering projects</h1><p class="muted">Immutable project revisions and connected analysis builds.</p><section class="panel">'+table(["Project","Revision","Created"],[[f'<a href="/projects/{x["id"]}">{esc(x["name"])}</a>',esc(x["revision"]),esc(x["created"])] for x in rows])+'</section>'
        body+=f'<section class="panel" style="margin-top:18px"><h2>Create project</h2><form method="post" action="/projects">{hidden()}<label>Design JSON</label><textarea name="design" spellcheck="false">{dump(DEFAULT)}</textarea><button>Create project</button></form></section>'
        return page("Projects",body)
    @app.post("/projects", response_model=None)
    async def project_create(req:Request) -> '_EDAAny':
        p=await form(req)
        try:d=json.loads(p.get("design",""))
        except json.JSONDecodeError as e:raise ValidationError("Invalid design JSON") from e
        r=pro.create(d);return RedirectResponse("/projects/"+r["project_id"],303)
    @app.get("/projects/{pid}",response_class=HTMLResponse, response_model=None)
    def project_details(pid:str) -> '_EDAAny':
        p=pro.get(pid);body=f'<h1>{esc(p["design"]["name"])}</h1><p class="muted">Revision {p["revision"]} · {esc(p["design_hash"][:12])}</p>'
        body+=f'<div class="two"><section class="panel"><h2>Project design</h2><form method="post" action="/projects/{pid}/revise">{hidden()}<input type="hidden" name="revision" value="{p["revision"]}"><textarea name="design">{dump(p["design"])}</textarea><button>Save new revision</button></form></section><section class="panel"><h2>Linked analysis</h2><p>Structural logic synthesis, verification, abstract routing, STA, switching power, PDN and CAD/thermal FEM. Research only.</p><form method="post" action="/projects/{pid}/build">{hidden()}<input type="hidden" name="revision" value="{p["revision"]}"><button>Build and simulate</button></form><h2 style="margin-top:20px">Build history</h2>'
        body+=table(["Build","Revision","State"],[[f'<a href="/build/{x["id"]}">{esc(x["id"][:10])}</a>',esc(x["revision"]),esc(x["status"])] for x in pro.builds(pid)])+'</section></div>'
        return page("Project",body)
    @app.post("/projects/{pid}/revise", response_model=None)
    async def project_revise(pid:str,req:Request) -> '_EDAAny':
        p=await form(req)
        try:d=json.loads(p.get("design",""));rev=int(p.get("revision",""))
        except (ValueError,TypeError) as e:raise ValidationError("Invalid revision or design JSON") from e
        pro.revise(pid,d,rev);return RedirectResponse("/projects/"+pid,303)
    @app.post("/projects/{pid}/build", response_model=None)
    async def project_build(pid:str,req:Request) -> '_EDAAny':
        from starlette.concurrency import run_in_threadpool
        p=await form(req)
        try:revision=int(p["revision"])
        except (ValueError,KeyError) as e:raise ValidationError("Invalid revision") from e
        r=await run_in_threadpool(pro.build,pid,revision);return RedirectResponse("/build/"+r["id"],303)
    @app.get("/build/{bid}",response_class=HTMLResponse, response_model=None)
    def project_report(bid:str) -> '_EDAAny':
        r=pro.get_build(bid);e=r.get("evidence") or {};body=f'<h1>Project analysis report</h1><p class="muted">{esc(r["status"])} · revision {esc(r["revision"])}</p>'
        if r["error"]:body+=f'<div class="notice">{esc(r["error"])}</div>'
        body+='<div class="grid">'+''.join(stat(f"{v:.6g}" if isinstance(v,(int,float)) and not isinstance(v,bool) else v,k.replace("_"," ")) for k,v in e.get("summary",{}).items() if not isinstance(v,(dict,list)))+'</div>'
        body+='<section class="panel"><h2>Analysis stages</h2>'+table(["Stage","Family","State","Evidence"],[[esc(x["stage"]),esc(x["family"]),esc(x["status"]),f'<a href="/run/{x["run_id"]}">Run record</a>'] for x in e.get("stages",[])])+'</section>'
        if e.get("artifacts",{}).get("verilog"):body+=f'<section class="panel" style="margin-top:18px"><h2>Generated Verilog</h2><pre>{esc(e["artifacts"]["verilog"])}</pre></section>'
        return page("Build report",body+f'<p class="notice">{esc(e.get("scope","Pending"))}</p><a href="/api/builds/{bid}">Complete report JSON</a>')
    class ProjectBody(BaseModel):design:dict
    class RevisionBody(BaseModel):design:dict;base_revision:int
    class BuildBody(BaseModel):revision:int|None=None
    @app.get("/api/projects", response_model=None)
    def api_projects() -> '_EDAAny':return pro.list()
    @app.post("/api/projects",status_code=201, response_model=None)
    def api_project_create(body:ProjectBody,request:Request) -> '_EDAAny':authorize(request.headers.get("X-EDA-Token"));return pro.create(body.design)
    @app.get("/api/projects/{pid}", response_model=None)
    def api_project_get(pid:str,revision:int|None=None) -> '_EDAAny':return pro.get(pid,revision)
    @app.post("/api/projects/{pid}/revisions",status_code=201, response_model=None)
    def api_project_revise(pid:str,body:RevisionBody,request:Request) -> '_EDAAny':authorize(request.headers.get("X-EDA-Token"));return pro.revise(pid,body.design,body.base_revision)
    @app.post("/api/projects/{pid}/builds",status_code=201, response_model=None)
    def api_project_build(pid:str,body:BuildBody,request:Request) -> '_EDAAny':authorize(request.headers.get("X-EDA-Token"));return pro.build(pid,body.revision)
    @app.get("/api/builds/{bid}", response_model=None)
    def api_build(bid:str) -> '_EDAAny':return pro.get_build(bid)
    @app.post("/api/project-workflow", response_model=None)
    def api_workflow(body:dict,request:Request) -> '_EDAAny':
        authorize(request.headers.get("X-EDA-Token"))
        from .project_clients031 import api_submit
        require(set(body)<= {"request","changes","include_view"} and "request" in body and type(body.get("include_view",False)) is bool,"Workflow request")
        return api_submit(body["request"],body.get("changes"),body.get("include_view",False))
    @app.get("/project-workflow",response_class=HTMLResponse, response_model=None)
    def local_workflow() -> '_EDAAny':
        return page("Project workflow",f'<h1>Project execution and parametric 3D editor</h1><form method="post">{hidden()}<label>Unified project JSON</label><textarea name="project" required>{{}}</textarea><label>Optional dimension changes (JSON, SI units)</label><textarea name="changes" style="min-height:80px"></textarea><button>Validate, run and view result</button></form>')
    @app.post("/project-workflow",response_class=HTMLResponse, response_model=None)
    async def local_workflow_run(req:Request) -> '_EDAAny':
        from .project_clients031 import api_submit
        from starlette.concurrency import run_in_threadpool
        p=await form(req);changes=json.loads(p["changes"]) if p.get("changes","").strip() else None
        r=await run_in_threadpool(api_submit,json.loads(p["project"]),changes,True);view=r.pop("viewer_html",None)
        body=f'<h1>Verified project result</h1><a href="/project-workflow">Edit and run again</a><pre>{dump(r)}</pre>'
        if view:body+=f'<iframe title="Computed 3D field" sandbox="allow-scripts" style="width:100%;height:700px;border:0" srcdoc="{esc(view)}"></iframe>'
        return page("Project result",body)


def _register_runtime_routes(app: FastAPI, hidden: Callable[[], str], authorize: Callable[[str | None], None], form: Callable[[Request], Awaitable[dict[str, str]]], token: str) -> None:
    # Live project runtime; independent of legacy synchronous project execution.
    from .upgrade081.runtime import Manager,CFD_DEFAULT
    from .upgrade081.electrothermal import DEFAULT as ET_DEFAULT
    from .upgrade081.maxwell_runtime import DEFAULT as EM_DEFAULT
    from .upgrade081.tetra_runtime import DEFAULT as TET_DEFAULT
    from .upgrade082.mhd import DEFAULT as MHD_DEFAULT
    from .upgrade083.rf_runtime import DEFAULT as RF_DEFAULT
    from .upgrade091.runtime import DEFAULT as FV_DEFAULT
    from .upgrade081.viewer import html as live_html
    from starlette.responses import FileResponse,RedirectResponse
    from tempfile import mkdtemp
    from pathlib import Path
    live=Manager(Path(os.environ.get("EDA_RUNTIME_ROOT") or mkdtemp(prefix="eda-runtime-")))
    app.state.runtime3d=live
    @app.get("/runtime-3d",response_class=HTMLResponse, response_model=None)
    def live_home() -> '_EDAAny':
        a=json.dumps({"engine":"electrothermal","parameters":ET_DEFAULT},indent=2)
        b=json.dumps({"engine":"cfd","parameters":CFD_DEFAULT},indent=2)
        m=json.dumps({"engine":"maxwell","parameters":EM_DEFAULT},indent=2)
        t=json.dumps({"engine":"tetra_cfd","parameters":TET_DEFAULT},indent=2)
        coupled=json.dumps({"engine":"mhd","parameters":MHD_DEFAULT},indent=2)
        rf=json.dumps({"engine":"edge_rf","parameters":RF_DEFAULT},indent=2)
        fv=json.dumps({"engine":"fv_diffusion","parameters":FV_DEFAULT},indent=2)
        return page("Live 3D",f'<h1>Live 3D simulation</h1><div class="two"><section class="panel"><h2>Nonlinear electrothermal</h2><form method="post">{hidden()}<textarea name="project" style="min-height:380px">{esc(a)}</textarea><button>Start simulation</button></form></section><section class="panel"><h2>CFD cooling flow</h2><form method="post">{hidden()}<textarea name="project" style="min-height:380px">{esc(b)}</textarea><button>Start simulation</button></form></section><section class="panel"><h2>Open electromagnetic field</h2><form method="post">{hidden()}<textarea name="project" style="min-height:380px">{esc(m)}</textarea><button>Start simulation</button></form></section><section class="panel"><h2>Unstructured tetra CFD</h2><form method="post">{hidden()}<textarea name="project" style="min-height:380px">{esc(t)}</textarea><button>Start simulation</button></form></section><section class="panel"><h2>Transient coupled conducting-fluid MHD</h2><form method="post">{hidden()}<textarea name="project" style="min-height:380px">{esc(coupled)}</textarea><button>Start simulation</button></form></section><section class="panel"><h2>Edge FEM RF thermal</h2><form method="post">{hidden()}<textarea name="project" style="min-height:380px">{esc(rf)}</textarea><button>Start simulation</button></form></section><section class="panel"><h2>Matrix-free 3D heat diffusion</h2><form method="post">{hidden()}<textarea name="project" style="min-height:380px">{esc(fv)}</textarea><button>Start simulation</button></form></section></div>')
    @app.post("/runtime-3d", response_model=None)
    async def live_start_html(req:Request) -> '_EDAAny':
        p=await form(req);ident=live.start(json.loads(p["project"]));return RedirectResponse("/runtime-3d/"+ident,status_code=303)
    @app.get("/runtime-3d/{ident}",response_class=HTMLResponse, response_model=None)
    def live_view(ident:str) -> '_EDAAny':
        live.get(ident);return HTMLResponse(live_html(token,ident))
    @app.post("/api/runtime-3d",status_code=201, response_model=None)
    def live_start(body:dict,request:Request) -> '_EDAAny':
        authorize(request.headers.get("X-EDA-Token"));return {"id":live.start(body)}
    @app.get("/api/runtime-3d/{ident}", response_model=None)
    def live_status(ident:str) -> '_EDAAny':return live.get(ident).snapshot()
    @app.post("/api/runtime-3d/{ident}/control", response_model=None)
    def live_control(ident:str,body:dict,request:Request) -> '_EDAAny':
        authorize(request.headers.get("X-EDA-Token"));require(set(body)=={"action"},"Runtime action schema");return live.get(ident).control(body["action"])
    @app.get("/api/runtime-3d/{ident}/frame/{n}", response_model=None)
    def live_frame(ident:str,n:int) -> '_EDAAny':
        j=live.get(ident)
        with j.lock:
            if not 0<=n<len(j.frames):raise HTTPException(404,"Frame")
            return FileResponse(j.root/j.frames[n]["file"],media_type="application/json")
    @app.get("/api/runtime-3d/{ident}/full/{n}", response_model=None)
    def live_full(ident:str,n:int) -> '_EDAAny':
        j=live.get(ident)
        with j.lock:
            if not 0<=n<len(j.frames):raise HTTPException(404,"Frame")
            name=j.frames[n]["full_field"];return FileResponse(j.root/name,filename=name,media_type="application/octet-stream")
    @app.get("/api/runtime-3d/{ident}/vtk/{n}", response_model=None)
    def live_vtk(ident:str,n:int) -> '_EDAAny':
        from .upgrade081.vtk import export
        from starlette.responses import Response
        j=live.get(ident)
        with j.lock:
            if not 0<=n<len(j.frames):raise HTTPException(404,"Frame")
            frame=j.root/j.frames[n]["full_field"];geo=j.root/"tetra_mesh.npz"
        ext,data=export(frame,geo if geo.exists() else None)
        return Response(data,media_type="application/xml",headers={"Content-Disposition":f'attachment; filename="frame_{n:04d}{ext}"'})
    @app.get("/volume-3d/{ident}",response_class=HTMLResponse, response_model=None)
    def live_volume(ident:str) -> '_EDAAny':
        live.get(ident)
        return HTMLResponse((Path(__file__).parent/"upgrade082"/"volume.html").read_text())
    def resolve_frame(ident: '_EDAAny',n: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        j=live.get(ident)
        with j.lock:
            if not 0<=n<len(j.frames):raise HTTPException(404,"Frame")
            g=j.root/"tetra_mesh.npz"
            return j.root/j.frames[n]["full_field"],g if g.exists() else None
    @app.get("/api/runtime-3d/{ident}/texture/{n}", response_model=None)
    def live_texture(ident:str,n:int,field:str,resolution:int=48) -> '_EDAAny':
        from .upgrade082.visual import texture
        frame,geo=resolve_frame(ident,n)
        return texture(frame,geo,field,resolution)
    @app.get("/api/runtime-3d/{ident}/surface/{n}", response_model=None)
    def live_surface(ident:str,n:int,field:str,level:float) -> '_EDAAny':
        from .upgrade082.visual import surface
        frame,geo=resolve_frame(ident,n)
        return surface(frame,geo,field,level)
    @app.post("/api/competitor-depth", response_model=None)
    def competitor_depth(body:dict,request:Request) -> '_EDAAny':
        authorize(request.headers.get("X-EDA-Token"))
        from .upgrade083.project import dispatch
        return dispatch(body)



def _register_u096_routes(app: FastAPI, hidden: Callable[[], str], authorize: Callable[[str | None], None], form: Callable[[Request], Awaitable[dict[str, str]]]) -> None:
    from .upgrade096.workflow import available, execute
    from .upgrade096.qualification import rc_spec
    from starlette.concurrency import run_in_threadpool

    @app.get("/api/u096/operations", response_model=None)
    def u096_operations() -> dict[str, str]:
        return available()

    @app.post("/api/u096/project", response_model=None)
    def u096_project(body: dict[str, _EDAAny], request: Request) -> dict[str, _EDAAny]:
        authorize(request.headers.get("X-EDA-Token"))
        require({"domain","parameters"}<=set(body)<={"domain","parameters","references"},"U096 project contract")
        return execute(**body)

    @app.get("/u096", response_class=HTMLResponse, response_model=None)
    def u096_page() -> HTMLResponse:
        example={"domain":"circuit","parameters":{"spec":rc_spec(),"duration_s":1.,"steps":40}}
        operations=table(["Domain","Operation"],[[esc(k),esc(v)] for k,v in available().items()])
        return page("Advanced solvers",f'<h1>Advanced engineering solvers</h1><div class="two"><section class="panel"><h2>Run a project</h2><form method="post">{hidden()}<label>Project JSON</label><textarea name="project" required>{dump(example)}</textarea><button>Execute and compare</button></form></section><section class="panel"><h2>Available operations</h2>{operations}<p class="muted">References are caller-supplied. Successful execution alone is not industrial qualification.</p></section></div>')

    @app.post("/u096", response_class=HTMLResponse, response_model=None)
    async def u096_run(req: Request) -> HTMLResponse:
        values=await form(req)
        try:
            body=json.loads(values["project"])
        except (KeyError,ValueError) as exc:
            raise ValidationError("Invalid project JSON") from exc
        require(type(body) is dict and {"domain","parameters"}<=set(body)<={"domain","parameters","references"},"U096 project contract")
        data=await run_in_threadpool(execute,**body)
        result=page("Advanced solver result",f'<h1>{esc(data["status"])}</h1><p>{esc(data["operation"])}</p><a href="/u096">Run another project</a><pre>{dump(data)}</pre>')
        return result

def _register_u097_routes(app: FastAPI, hidden: Callable[[], str], authorize: Callable[[str | None], None], form: Callable[[Request], Awaitable[dict[str, str]]]) -> None:
    from .upgrade097.workflow import available, execute

    @app.get("/api/u097/operations", response_model=None)
    def u097_operations() -> dict[str, str]:
        return available()

    @app.post("/api/u097/project", response_model=None)
    def u097_project(body: dict[str, _EDAAny], request: Request) -> dict[str, _EDAAny]:
        authorize(request.headers.get("X-EDA-Token"))
        require({"domain","parameters"}<=set(body)<={"domain","parameters","references"},"U097 project contract")
        return execute(**body)

    @app.get("/u097", response_class=HTMLResponse, response_model=None)
    def u097_page() -> HTMLResponse:
        from .upgrade097.qualification import multiphysics_fixture
        example={"domain":"multiphysics","parameters":multiphysics_fixture()}
        operations=table(["Domain","Operation"],[[esc(k),esc(v)] for k,v in available().items()])
        return page("Advanced multiphysics",f'<h1>Multiphysics workbench</h1><div class="two"><section class="panel"><h2>Engineering project</h2><form method="post">{hidden()}<label>Project JSON</label><textarea name="project" required>{dump(example)}</textarea><button>Run engineering project</button></form></section><section class="panel">{operations}<p class="muted">Reference comparisons are case-specific; not industrial sign-off.</p></section></div>')

    @app.post("/u097", response_class=HTMLResponse, response_model=None)
    async def u097_run(req: Request) -> HTMLResponse:
        from starlette.concurrency import run_in_threadpool
        from .upgrade097.multiphysics import scenes
        from .viewer import html_viewer
        values=await form(req)
        try:
            body=json.loads(values["project"])
        except (KeyError,ValueError) as exc:
            raise ValidationError("Invalid project JSON") from exc
        require(type(body) is dict and {"domain","parameters"}<=set(body)<={"domain","parameters","references"},"U097 project contract")
        data=await run_in_threadpool(execute,**body)
        content=f'<h1>{esc(data["status"])}</h1><p>{esc(data["operation"])}</p><a href="/u097">Run another project</a>'
        if data["operation"]=="3d.thermomechanical" and data["result"]["status"]=="PASS":
            viewer=await run_in_threadpool(lambda: html_viewer(scenes(data["result"])))
            content+=f'<iframe title="Computed multiphysics fields" sandbox="allow-scripts" style="width:100%;height:700px;border:0" srcdoc="{esc(viewer)}"></iframe>'
        content+=f'<details><summary>Numerical result and reference evidence</summary><pre>{dump(data)}</pre></details>'
        return page("Multiphysics result",content)
