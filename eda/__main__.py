"""CLI entry point: python -m eda."""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import argparse,json,os,pathlib,sys
from .service import Service
from .models import MODELS
from .catalog import canonical
from .visuals import render,stl
from .workflows import run_demo
@_eda_instrument("__main__.main")
def main() -> '_EDAAny':
    if len(sys.argv)>1 and sys.argv[1]=="competitor-depth":
        from .upgrade083.project import main as competitive_main
        raise SystemExit(competitive_main(sys.argv[2:]))
    if len(sys.argv)>1 and sys.argv[1]=="runtime-3d":
        from .upgrade081.cli import main as runtime_main
        raise SystemExit(runtime_main(sys.argv[2:]))
    if len(sys.argv)>1 and sys.argv[1]=="compact-upstream":
        from .upgrade079.cli import main as upstream_main
        raise SystemExit(upstream_main(sys.argv[2:]))
    if len(sys.argv)>1 and sys.argv[1]=="compact-native":
        from .upgrade078.cli import main as native_main
        raise SystemExit(native_main(sys.argv[2:]))
    if len(sys.argv)>1 and sys.argv[1]=="compile-hardware":
        from .upgrade066.cli import main as compiler_main
        raise SystemExit(compiler_main(sys.argv[2:]))
    if len(sys.argv)>1 and sys.argv[1]=="engineering-3d":
        from .engineering_project import main as engineering_main
        return engineering_main(sys.argv[2:])
    if len(sys.argv)>1 and sys.argv[1]=="compact-research":
        from .compact_research import main as research_main
        raise SystemExit(research_main(sys.argv[2:]))
    if len(sys.argv)>1 and sys.argv[1]=="family-grid":
        from .family_grid import main as grid_main
        raise SystemExit(grid_main(sys.argv[2:]))
    if len(sys.argv)>1 and sys.argv[1]=="expansion":
        from .expansion import main as expansion_main
        raise SystemExit(expansion_main(sys.argv[2:]))
    args = _parse_arguments()
    if _dispatch_special(args):
        return
    return _run_service_command(args)


def _parse_arguments() -> '_EDAAny':
    p=argparse.ArgumentParser(description="EDA Studio local Python prototype")
    p.add_argument("--db",help="Path to SQLite workspace")
    sp=p.add_subparsers(dest="cmd",required=True)
    sp.add_parser("summary");sp.add_parser("install-reference-campaign")
    ct=sp.add_parser("contract");ct.add_argument("id")
    ds=sp.add_parser("dispatch");ds.add_argument("id");ds.add_argument("--params");ds.add_argument("--preview",action="store_true")
    va=sp.add_parser("validate-allocation-contracts");va.add_argument("--output",type=pathlib.Path,required=True)
    c=sp.add_parser("catalog");c.add_argument("--query",default="");c.add_argument("--domain",default="");c.add_argument("--runnable",action="store_true")
    r=sp.add_parser("run");r.add_argument("id",help="EDA allocation ID or family ID (nominal fixture)");r.add_argument("--params",default="{}",help="JSON object of overrides");r.add_argument("--output",type=pathlib.Path)
    v=sp.add_parser("web");v.add_argument("--port",type=int,default=8000)
    sp.add_parser("desktop");ld=sp.add_parser("linked-electrical");ld.add_argument("--output",type=pathlib.Path);d=sp.add_parser("demo");d.add_argument("--output",type=pathlib.Path)
    a=sp.add_parser("ask");a.add_argument("query");a.add_argument("--generate",action="store_true")
    p2=sp.add_parser("plan");p2.add_argument("task")
    p3=sp.add_parser("approve");p3.add_argument("id");p3.add_argument("hash");p3.add_argument("--confirm",action="store_true")
    bd=sp.add_parser("bind");bd.add_argument("id");bd.add_argument("--params",required=True);bd.add_argument("--reason",required=True)
    bt=sp.add_parser("batch");bt.add_argument("ids",nargs="+");bt.add_argument("--workers",type=int,default=2);bt.add_argument("--output",type=pathlib.Path)
    pr=sp.add_parser("project");pr.add_argument("action",choices=["template","create","list","get","revise","build","report"]);pr.add_argument("--id");pr.add_argument("--revision",type=int);pr.add_argument("--file",type=pathlib.Path);pr.add_argument("--output",type=pathlib.Path)
    ex=sp.add_parser("export");ex.add_argument("run_id");ex.add_argument("file",type=pathlib.Path)
    depth=sp.add_parser("solver-depth");depth.add_argument("--tolerance",type=float,default=.004);depth.add_argument("--output",type=pathlib.Path)
    ad=sp.add_parser("adaptive-depth");ad.add_argument("--backend",choices=["bio","cfd","bio-slab"],default="bio");ad.add_argument("--tolerance",type=float);ad.add_argument("--min-grade",type=float,default=95.);ad.add_argument("--max-seconds",type=float,default=120.);ad.add_argument("--growth",type=float);ad.add_argument("--max-stages",type=int,default=95);ad.add_argument("--max-resolution",type=int);ad.add_argument("--output",type=pathlib.Path)
    cfd=sp.add_parser("cfd-cooling");cfd.add_argument("--cells",type=int,default=1000);cfd.add_argument("--shape",choices=["duct","pipe","venturi"],default="duct");cfd.add_argument("--output",type=pathlib.Path)
    sc=sp.add_parser("scale-qualification");sc.add_argument("--output",type=pathlib.Path);sc.add_argument("--workers",type=int,default=2)
    sp.add_parser("compact-inventory")
    so=sp.add_parser("foundry-evidence");so.add_argument("--root",type=pathlib.Path,required=True);so.add_argument("--manifest",type=pathlib.Path,required=True);so.add_argument("--signature",type=pathlib.Path,required=True);so.add_argument("--trust-config",type=pathlib.Path,required=True)
    args=p.parse_args()
    return args


def _dispatch_special(args: '_EDAAny') -> 'bool':
    if args.cmd=="scale-qualification":
        from .scale_solver import scale_campaign
        out=scale_campaign(workers=args.workers)
        if args.output:args.output.write_text(json.dumps(out,indent=2))
        print(json.dumps(out,indent=2));return True
    if args.cmd=="compact-inventory":
        from .compact_provider import CompactProviderRegistry
        print(json.dumps(CompactProviderRegistry().inventory(),indent=2));return True
    if args.cmd=="foundry-evidence":
        from .signoff import TrustPolicy,assess
        import base64
        trust=json.loads(args.trust_config.read_text())
        policy=TrustPolicy({k:base64.b64decode(v,validate=True) for k,v in trust["authorized_keys"].items()},frozenset(trust["approved_pdk_hashes"]))
        out=assess(args.root,json.loads(args.manifest.read_text()),args.signature.read_text().strip(),policy)
        print(json.dumps(out,indent=2));return True
    if args.cmd=="adaptive-depth":
        from .cfd_bio_bridge import adaptive_diffusion_depth,adaptive_pipe_depth,adaptive_slab_depth
        kw=dict(min_grade=args.min_grade,max_seconds=args.max_seconds,max_stages=args.max_stages)
        if args.growth is not None:kw["growth"]=args.growth
        if args.tolerance is not None:kw["tolerance"]=args.tolerance
        if args.max_resolution is not None:kw["max_cells" if args.backend=="cfd" else "max_resolution"]=args.max_resolution
        output={"bio":adaptive_diffusion_depth,"cfd":adaptive_pipe_depth,"bio-slab":adaptive_slab_depth}[args.backend](**kw)
        if args.output:args.output.write_text(json.dumps({k:v for k,v in output.items() if k!="result"},indent=2))
        print(json.dumps({k:v for k,v in output.items() if k!="result"},indent=2));return True
    if args.cmd in ("solver-depth","cfd-cooling"):
        from .cfd_bio_bridge import diffusion_depth,microchannel
        output=diffusion_depth(args.tolerance) if args.cmd=="solver-depth" else microchannel(cells=args.cells,shape=args.shape)
        if args.output:args.output.write_text(json.dumps(output,indent=2))
        print(json.dumps({k:v for k,v in output.items() if k not in ("result","geometry","field","frames")},indent=2));return True
    if args.cmd=="web":
        import uvicorn
        from .web import create_app
        app=create_app(args.db)
        print("Local API write token:",app.state.local_token,file=sys.stderr)
        uvicorn.run(app,host="127.0.0.1",port=args.port);return True
    if args.cmd=="desktop":
        from .desktop import launch
        launch(args.db);return True
    if args.cmd=="validate-allocation-contracts":
        from .contracts import validate_all
        print(json.dumps(validate_all(args.output),indent=2));return True
    if args.cmd=="mesh-solve":
        from .mesh_solver import run_mesh_operation
        out=run_mesh_operation(args.operation,json.loads(args.file.read_text()))
        if args.output:args.output.write_text(json.dumps(out,indent=2))
        print(json.dumps(out,indent=2));return True
    return False


def _run_service_command(args: '_EDAAny') -> None:
    s=Service(args.db)
    if args.cmd=="summary":out=s.catalog.counts()
    elif args.cmd=="install-reference-campaign":
        from .campaign import install
        out=install(s)
    elif args.cmd=="contract":
        from .contracts import contract
        out=contract(s.catalog.get(args.id))
    elif args.cmd=="dispatch":
        from .contracts import dispatch,DEFAULT_3D
        out=dispatch(s,args.id,json.loads(args.params) if args.params else None,DEFAULT_3D if args.preview else None)
    elif args.cmd=="catalog":out=s.catalog.search(args.query,args.domain,args.runnable)
    elif args.cmd=="run":
        id=s.catalog.fixture_id(args.id) if args.id in MODELS else args.id
        out=s.run(id,json.loads(args.params) if args.params!="{}" else None)
        if args.output:args.output.write_text(json.dumps(out,indent=2))
    elif args.cmd=="demo":
        out=run_demo(s)
        if args.output:args.output.write_text(json.dumps(out,indent=2))
    elif args.cmd=="linked-electrical":
        from .workflows import run_linked_electrical
        out=run_linked_electrical(s)
        if args.output:args.output.write_text(json.dumps(out,indent=2))
    elif args.cmd=="ask":out=s.ask(args.query,args.generate)
    elif args.cmd=="plan":out=s.make_plan(args.task)
    elif args.cmd=="approve":out=s.approve_execute(args.id,args.hash,args.confirm)
    elif args.cmd=="bind":out=s.bind_configuration(args.id,json.loads(args.params),args.reason)
    elif args.cmd=="batch":
        out=s.run_batch(args.ids,args.workers)
        if args.output:args.output.write_text(json.dumps(out,indent=2))
    elif args.cmd=="project":
        from .projects import Projects,DEFAULT
        pro=Projects(s);action=args.action
        if action=="template":out=DEFAULT
        elif action=="create":out=pro.create(json.loads(args.file.read_text()) if args.file else DEFAULT)
        elif action=="list":out=pro.list()
        elif action=="get":out=pro.get(args.id,args.revision)
        elif action=="revise":out=pro.revise(args.id,json.loads(args.file.read_text()),args.revision)
        elif action=="build":out=pro.build(args.id,args.revision)
        elif action=="report":out=pro.get_build(args.id)
        if args.output:args.output.write_text(json.dumps(out,indent=2))
    elif args.cmd=="export":
        run=s.get_run(args.run_id);require=run["result"]
        if not require:raise ValueError("No output")
        suffix=args.file.suffix.lower()
        if suffix==".png":args.file.write_bytes(render(run["result"]))
        elif suffix==".stl":args.file.write_bytes(stl(run["result"]))
        elif suffix==".step":
            from .geometry import cad_solid
            import cadquery as cq
            m=run["params"]
            if run["family"]=="D18-F03":solid=cad_solid(m["layers"],m["width"],m["depth"])
            elif run["family"]=="D18-F05":solid=cad_solid([{"name":"Extrusion","thickness":m["height"],"conductivity":1.}],m["width"],m["depth"])
            else:raise ValueError("STEP export requires a BRep CAD run")
            cq.exporters.export(solid,str(args.file))
        else:raise ValueError("Use .png, .stl or .step")
        out={"saved":str(args.file)}
    print(json.dumps(out,indent=2,ensure_ascii=False))
    if isinstance(out,dict) and out.get("status")=="failed":raise SystemExit(1)


if __name__=="__main__":
    from .architecture import run_cli
    raise SystemExit(run_cli(main))
