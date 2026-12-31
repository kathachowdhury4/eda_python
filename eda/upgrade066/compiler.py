"""EDA-integrated compiler project contract with deterministic evidence."""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import ast,hashlib,json,pathlib
from ..errors import ValidationError,UnsupportedError
from ..pycx import VERSION
from ..pycx.unified import compile_source
from ..pycx.cpp_to_rtl import compile_cpp,inspect_cpp
from ..pycx.mlir_export import export as mlir_export
from .gate_lowering import verify

DEFAULT_SOURCE="""@hardware
def adder(a: UInt[4], b: UInt[4]) -> UInt[5]:
    return a + b
"""
def digest(x: '_EDAAny') -> '_EDAAny':
    if isinstance(x,str):x=x.encode()
    elif not isinstance(x,bytes):x=json.dumps(x,sort_keys=True,separators=(',',':')).encode()
    return hashlib.sha256(x).hexdigest()

@_eda_instrument("upgrade066.compiler.compile_project")
def compile_project(source: '_EDAAny',*,language: 'str'='python',gate_proof: 'bool'=True,require_proof: 'bool'=False,analyze_gates: 'bool'=False,timing_corners: '_EDAAny'=None,layout_preview: 'bool'=False,route_grid: 'bool'=False,routing_rules: '_EDAAny'=None,interconnect_options: '_EDAAny'=None,thermal_options: '_EDAAny'=None) -> 'dict[str, _EDAAny]':
    if type(source) is not str or not source.strip() or len(source.encode('utf-8'))>32768:raise ValidationError('Source must be nonempty and at most 32 KiB')
    if any(type(v) is not bool for v in (gate_proof,require_proof,analyze_gates,layout_preview,route_grid)):raise ValidationError('Invalid proof options')
    if require_proof and not gate_proof:raise ValidationError('Cannot require a disabled proof')
    if (analyze_gates or layout_preview or route_grid or timing_corners is not None) and not gate_proof:raise ValidationError('Gate analysis and layout require a gate proof')
    if language not in ('python','cpp'):raise ValidationError('Language must be python or cpp')
    try:
        if language=='python':
            tree=ast.parse(source);count=0;stack=[(tree,0)]
            while stack:
                node,d=stack.pop();count+=1
                if count>4096 or d>128:raise ValidationError('Source AST complexity exceeds bound')
                stack.extend((child,d+1) for child in ast.iter_child_nodes(node))
            rtl,ir=compile_source(source)
        else:rtl=compile_cpp(source);ir=inspect_cpp(source)
    except (SyntaxError,ValueError,RecursionError) as ex:
        if isinstance(ex,ValidationError):raise
        raise ValidationError('Compiler rejected unsupported or malformed source') from ex
    proof={'status':'NOT_RUN','reason':'Gate proof disabled'}
    if gate_proof and ir is not None:
        try:proof=verify(ir,source)
        except UnsupportedError as ex:proof={'status':'NOT_RUN','reason':str(ex)}
    if proof['status']=='FAIL':raise ValidationError('Independent EDA gate proof failed; design withheld')
    if require_proof and proof['status']!='PASS':raise UnsupportedError('Requested gate proof could not be completed')
    mlir={'status':'NOT_RUN','reason':'C++ IR unavailable'}
    if ir is not None:
        try:mlir={'status':'GENERATED','text':mlir_export(ir),'scope':'arith dialect only, not parsed or CIRCT lowered'}
        except ValueError as ex:mlir={'status':'NOT_RUN','reason':str(ex)}
    if any(x is not None for x in (routing_rules,interconnect_options,thermal_options)) and not route_grid:raise ValidationError('Routing, RC and thermal options require enabled grid routing')
    if thermal_options is not None and interconnect_options is None:raise ValidationError('Thermal analysis requires explicit RC controls')
    if interconnect_options is not None and (type(interconnect_options) is not dict or not set(interconnect_options)<={'driver_resistance_ohm','load_capacitance_f','voltage_v','duration_s','steps','net_names'}):raise ValidationError('Invalid interconnect controls')
    if thermal_options is not None and (type(thermal_options) is not dict or 'switching_events_per_s' not in thermal_options or not set(thermal_options)<={'switching_events_per_s','conductivity_w_mk','ambient_k'}):raise ValidationError('Invalid thermal controls')
    analysis={'status':'NOT_RUN'};preview={'status':'NOT_RUN'};routed={'status':'NOT_RUN','reason':'Grid routing disabled or gate proof unavailable'};rc={'status':'NOT_RUN'};thermal={'status':'NOT_RUN'}
    if proof['status']=='PASS':
        if analyze_gates or timing_corners is not None:
            from .gate_analysis import analyze
            analysis={'status':'COMPUTED',**analyze(proof['netlist'],corners=timing_corners)}
        if route_grid:
            from ..upgrade067.routed_compiler import execute
            routed=execute(proof['netlist'],routing_rules)
            if interconnect_options is not None:
                from ..upgrade067.interconnect import analyze_grid
                rc=analyze_grid(routed,**interconnect_options)
            if thermal_options is not None:
                from ..upgrade067.thermal import from_interconnect
                thermal=from_interconnect(routed,rc,**thermal_options)
        if layout_preview:
            from .gate_geometry import layout
            preview={'status':'GENERATED',**layout(proof['netlist'])}
    return {'gate_analysis':analysis,'layout_preview':preview,'grid_routing':routed,'interconnect':rc,'thermal':thermal,'format':'EDACompilerProject','version':1,'compiler_version':VERSION,'language':language,'source_sha256':digest(source),'rtl_sha256':digest(rtl),'ir_sha256':digest(ir) if ir is not None else None,'rtl':rtl,'ir':ir,'gate_proof':proof,'mlir':mlir,'qualification':{'rtl_simulation':'NOT_RUN','formal_equivalence':'NOT_RUN','technology_mapping':'NOT_RUN','physical_signoff':'NOT_RUN','scope':'bounded abstract gate proof, not industry signoff'}}

def export_project(source: '_EDAAny',destination: '_EDAAny',**options: '_EDAAny') -> '_EDAAny':
    result=compile_project(source,**options);dest=pathlib.Path(destination)
    # Directory is newly created only; never overwrite a previous revision.
    dest.mkdir(parents=True,exist_ok=False)
    files={'source.py' if result['language']=='python' else 'source.cpp':source,'design.sv':result['rtl'],'report.json':json.dumps(result,indent=2)+'\n'}
    if result['ir'] is not None:files['design.ir.json']=json.dumps(result['ir'],indent=2)+'\n'
    if result['mlir']['status']=='GENERATED':files['design.mlir']=result['mlir']['text']
    if result['gate_proof']['status']=='PASS':files['gates.json']=json.dumps(result['gate_proof']['netlist'],indent=2)+'\n'
    if result['layout_preview']['status']=='GENERATED':
        from .gate_geometry import viewer_html
        files['layout.json']=json.dumps(result['layout_preview'],indent=2)+'\n'
        files['layout.html']=viewer_html(result['layout_preview'])
    if result['grid_routing']['status']=='PASS':
        from ..upgrade067.geometry import viewer
        files['grid_routing.json']=json.dumps(result['grid_routing'],indent=2)+'\n'
        files['routed_geometry.html']=viewer(result['grid_routing'])
    if result['interconnect']['status']=='PASS':files['interconnect.json']=json.dumps(result['interconnect'],indent=2)+'\n'
    if result['thermal']['status']=='PASS':
        from ..upgrade067.thermal import viewer
        files['thermal.json']=json.dumps(result['thermal'],indent=2)+'\n'
        files['thermal_field.html']=viewer(result['thermal'])
    if result['gate_analysis']['status']=='COMPUTED':files['gate_analysis.json']=json.dumps(result['gate_analysis'],indent=2)+'\n'
    for name,content in files.items():(dest/name).write_text(content,encoding='utf-8')
    manifest={'format':'EDACompilerManifest','version':1,'files':{name:digest((dest/name).read_bytes()) for name in sorted(files)}}
    (dest/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    return result

def check_manifest(destination: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    dest=pathlib.Path(destination);m=json.loads((dest/'manifest.json').read_text())
    permitted={'source.py','source.cpp','design.sv','report.json','design.ir.json','design.mlir','gates.json','layout.json','layout.html','gate_analysis.json','grid_routing.json','routed_geometry.html','interconnect.json','thermal.json','thermal_field.html'}
    names=set(m.get('files',{}))
    if m.get('format')!='EDACompilerManifest' or not {'design.sv','report.json'}<=names or not names<=permitted:raise ValidationError('Invalid compiler manifest')
    return {n:(dest/n).is_file() and not (dest/n).is_symlink() and digest((dest/n).read_bytes())==h for n,h in m['files'].items()}
