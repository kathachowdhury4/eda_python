"""Original bounded physical-design and test artifacts; no commercial FPGA or foundry signoff."""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import math,json,hashlib,struct
from pathlib import Path
from .spec import require,ValidationError
from .workflow031 import finite,seal
from .package_layout030 import route
from .physical_signoff030 import lvs
def library_layout(s: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(set(s)=={'revision','cells','instances','outline_m','minimum_spacing_m'},'Library layout schema')
    rev=s['revision'];cells=s['cells'];instances=s['instances'];box=s['outline_m'];gap=s['minimum_spacing_m']
    require(type(rev)is str and rev and isinstance(cells,list) and 1<=len(cells)<=1000 and isinstance(instances,list) and 1<=len(instances)<=1000 and isinstance(box,list) and len(box)==2 and all(finite(x) and x>0 for x in box) and finite(gap) and gap>=0,'Layout constraints')
    lib={}
    for c in cells:
      require(set(c)=={'name','width_m','height_m','pins','delay_s','leakage_w','switched_cap_f'} and type(c['name'])is str and c['name'].isidentifier() and c['name'] not in lib and all(finite(c[k]) and c[k]>=0 for k in ('delay_s','leakage_w','switched_cap_f')) and all(finite(c[k]) and c[k]>0 for k in ('width_m','height_m')) and isinstance(c['pins'],dict) and c['pins'],'Cell spec')
      for p,xy in c['pins'].items():require(type(p)is str and p.isidentifier() and isinstance(xy,list) and len(xy)==2 and all(finite(x) for x in xy) and 0<=xy[0]<=c['width_m'] and 0<=xy[1]<=c['height_m'],'Pin geometry')
      lib[c['name']]=dict(c)
    rows=[];names=set()
    for i in instances:
      require(set(i)=={'path','cell','origin_m','scale'} and type(i['path'])is str and all(p.isidentifier() for p in i['path'].split('/')) and i['path'] not in names and i['cell'] in lib and isinstance(i['origin_m'],list) and len(i['origin_m'])==2 and all(finite(x) for x in i['origin_m']) and finite(i['scale']) and i['scale']>0,'Hierarchical rectangular PCell instance')
      names.add(i['path']);c=lib[i['cell']];x,y=i['origin_m'];k=i['scale'];w,h=c['width_m']*k,c['height_m']*k;r=[x,y,x+w,y+h]
      require(0<=x<x+w<=box[0] and 0<=y<y+h<=box[1],'Instance outside outline')
      for a in rows:
       q=a['rect_m'];require(r[0]>=q[2]+gap or q[0]>=r[2]+gap or r[1]>=q[3]+gap or q[1]>=r[3]+gap,'Overlap or spacing violation')
      rows.append(dict(path=i['path'],cell=i['cell'],rect_m=r,pins_m={p:[x+a*k,y+b*k] for p,(a,b) in c['pins'].items()},area_m2=w*h,delay_s=c['delay_s'],leakage_w=c['leakage_w'],switched_cap_f=c['switched_cap_f']))
    digest=hashlib.sha256(json.dumps(cells,sort_keys=True,separators=(',',':')).encode()).hexdigest()
    return dict(scope='rectangular PCell hierarchy with unit scaling; user-supplied generic timing/power attributes, no PDK validation',revision=rev,library_sha256=digest,instances=rows,total_area_m2=sum(x['area_m2'] for x in rows),total_leakage_w=sum(x['leakage_w'] for x in rows))
def fabric(s: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(set(s)=={'shape','reserved','luts','routing'},'FPGA research fabric schema')
    sh=s['shape'];reserved=s['reserved'];luts=s['luts'];require(isinstance(sh,list) and len(sh)==2 and all(type(x)is int and 1<=x<=150 for x in sh) and isinstance(reserved,list) and isinstance(luts,list) and 1<=len(luts)<=256,'Fabric bounds')
    def site(x: '_EDAAny') -> '_EDAAny':return isinstance(x,list) and len(x)==2 and all(type(y)is int and 0<=y<n for y,n in zip(x,sh))
    require(all(site(x) for x in reserved),'Reserved site');used=set(map(tuple,reserved));loc=[];names=set()
    for a in luts:
      require(set(a)=={'name','inputs','truth','position'} and type(a['name'])is str and a['name'].isidentifier() and a['name'] not in names and type(a['inputs'])is int and 1<=a['inputs']<=6 and isinstance(a['truth'],list) and len(a['truth'])==2**a['inputs'] and all(type(x)is int and x in (0,1) for x in a['truth']) and (a['position'] is None or site(a['position'])),'LUT spec')
      names.add(a['name']);p=tuple(a['position']) if a['position'] is not None else next(((x,y) for y in range(sh[1]) for x in range(sh[0]) if (x,y) not in used),None)
      require(p is not None and p not in used,'LUT allocation conflict');used.add(p);loc.append(dict(name=a['name'],position=list(p),truth=a['truth'],inputs=a['inputs']))
    require(s['routing']['shape'][:2]==sh,'Fabric routing grid mismatch');r=route(s['routing'])
    return dict(scope='abstract LUT-grid device placement and discrete interconnect; original synthetic configuration format, not vendor bitstream',shape=sh,luts=loc,routing=r)
def encode_fabric(r: '_EDAAny') -> '_EDAAny':
    # A portable original simulation image, not a physical device programming file.
    body=json.dumps(r,sort_keys=True,separators=(',',':'),allow_nan=False).encode();return b'EDA-SIM32\0'+struct.pack('>I',len(body))+body+hashlib.sha256(body).digest()
def decode_fabric(blob: 'bytes') -> '_EDAAny':
    require(type(blob)is bytes and len(blob)>=46 and blob[:10]==b'EDA-SIM32\0','Synthetic configuration magic')
    n=struct.unpack('>I',blob[10:14])[0];require(n<=20000000 and len(blob)==14+n+32,'Configuration size');body=blob[14:14+n];require(hashlib.sha256(body).digest()==blob[-32:],'Configuration checksum')
    return json.loads(body)
def lut_sim(r: '_EDAAny',vectors: '_EDAAny') -> 'list[_EDAAny]':
    require(isinstance(vectors,list) and 1<=len(vectors)<=100000,'LUT trace bounds');out=[]
    for v in vectors:
      require(set(v)=={x['name'] for x in r['luts']},'Each LUT must receive a vector');row={}
      for l in r['luts']:
       b=v[l['name']];require(isinstance(b,list) and len(b)==l['inputs'] and all(type(x)is int and x in (0,1) for x in b),'LUT bits')
       row[l['name']]=l['truth'][sum(x<<j for j,x in enumerate(b))]
      out.append(row)
    return out
def pcb(s: '_EDAAny',dest: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(set(s)=={'routing','stackup','pairs','bom','schematic','terminal_map'},'PCB project schema')
    stack=s['stackup'];R=s['routing'];require(isinstance(stack,list) and len(stack)==R['shape'][2] and all(set(x)=={'name','thickness_m','er'} and type(x['name'])is str and all(finite(x[k]) and x[k]>0 for k in ('thickness_m','er')) for x in stack),'Layer stack')
    r=route(R);by={x['name']:x for x in r['nets']};checks=[]
    for p in s['pairs']:
      require(set(p)=={'positive','negative','max_skew_m'} and p['positive'] in by and p['negative'] in by and p['positive']!=p['negative'] and finite(p['max_skew_m']) and p['max_skew_m']>=0,'Differential length contract')
      a,b=by[p['positive']],by[p['negative']];skew=abs(a['planar_segments']-b['planar_segments'])*R['pitch_m'];checks.append(dict(pair=[p['positive'],p['negative']],skew_m=skew,passes=skew<=p['max_skew_m']))
    require(all(p['passes'] for p in checks),'Differential length skew violation')
    # Resolve physical pad coordinates to terminal identifiers; not just supplied net labels.
    mapping=s['terminal_map'];require(isinstance(mapping,dict) and len(set(mapping.values()))==len(mapping),'Unique pad terminal map')
    extracted=[]
    for comp in r['extracted_connectivity']:
      pts=comp['pins'];keys=[','.join(map(str,x)) for x in pts];require(all(k in mapping for k in keys),'Pad mapping incomplete')
      extracted.append(dict(name='extracted_'+str(len(extracted)),terminals=[mapping[k] for k in keys]))
    require(sum(len(x['terminals']) for x in extracted)==len(mapping),'Unused pad mapping')
    compare=lvs(dict(schematic=s['schematic'],extracted=extracted));require(compare['equivalent'],'PCB netlist mismatch')
    require(isinstance(s['bom'],list) and all(set(x)=={'reference','part','footprint'} and all(type(v)is str and v for v in x.values()) for x in s['bom']),'BOM schema')
    d=Path(dest);d.mkdir(parents=True,exist_ok=False);pitch=R['pitch_m'];width=R['trace_width_m'];scale=1e9
    for layer in range(len(stack)):
      # RS-274X metric fixed 3.6 coordinates (nanometre resolution).
      lines=['G04 Synthetic routed copper, not a certified fabrication package*','%FSLAX36Y36*%','%MOMM*%',f'%ADD10C,{width*1000:.9f}*%','D10*']
      for n in r['nets']:
       for a,b in n['edges']:
        if a[2]==b[2]==layer:
         lines.extend([f'X{round(a[0]*pitch*scale)}Y{round(a[1]*pitch*scale)}D02*',f'X{round(b[0]*pitch*scale)}Y{round(b[1]*pitch*scale)}D01*'])
      lines.append('M02*');(d/f'copper_{layer}.gbr').write_text('\n'.join(lines)+'\n')
    out=dict(scope='abstract grid trace Gerber copper, BOM and independent terminal connectivity; no solder mask/drill qualification or impedance-coupled field model',stackup=stack,checks=checks,lvs=compare,bom=s['bom'])
    (d/'results.json').write_text(json.dumps(out,indent=2));(d/'project.json').write_text(json.dumps(s,indent=2));seal(d);return out
def boundary_scan(s: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(set(s)=={'width','initial','vectors'},'Scan contract');w=s['width'];x=s['initial'];vs=s['vectors'];require(type(w)is int and 1<=w<=4096 and isinstance(x,list) and len(x)==w and all(type(b)is int and b in (0,1) for b in x) and isinstance(vs,list) and 1<=len(vs)<=100000,'Scan bounds')
    reg=list(x);out=[]
    for b in vs:
      require(type(b)is int and b in (0,1),'Scan bit');out.append(reg[-1]);reg=[b]+reg[:-1]
    return dict(serial_out=out,register=reg,scope='abstract boundary scan shift, no JTAG TAP protocol')
def memory_bist(s: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(set(s)=={'words','faults'},'Memory BIST schema');n=s['words'];faults=s['faults'];require(type(n)is int and 1<=n<=100000 and isinstance(faults,dict) and all(type(k)is str and k.isdigit() and 0<=int(k)<n and type(v)is int and v in (0,1) for k,v in faults.items()),'Memory bounds')
    a=[0]*n;f={int(k):v for k,v in faults.items()};err=[]
    def wr(i: '_EDAAny',v: '_EDAAny') -> None:a[i]=f.get(i,v)
    def rd(i: '_EDAAny',v: '_EDAAny') -> None:
      if a[i]!=v:err.append(dict(address=i,expected=v,observed=a[i]))
    for i in range(n):wr(i,0)
    for i in range(n):rd(i,0);wr(i,1)
    for i in reversed(range(n)):rd(i,1);wr(i,0)
    for i in range(n):rd(i,0)
    return dict(scope='binary memory March-style test and stuck-at simulation',detected=sorted(set(x['address'] for x in err)),errors=err,operations=6*n)
def scan_compact(s: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(set(s)=={'width','polynomial','bits','test_mode'},'Scan compaction schema')
    w=s['width'];p=s['polynomial'];bits=s['bits'];mode=s['test_mode'];require(type(w)is int and 2<=w<=32 and type(p)is int and 0<p<2**w and p&1 and type(mode)is bool and isinstance(bits,list) and 1<=len(bits)<=100000 and all(type(x)is int and x in (0,1) for x in bits),'Signature bounds')
    require(mode,'Scan compression requires explicit test mode');r=0;mask=(1<<w)-1
    for b in bits:
      feedback=(r>>(w-1))^b;r=(r<<1)&mask
      if feedback:r^=p
    return dict(signature=r,width=w,scope='binary serial LFSR signature, no compression ATPG or alias guarantee')
def multi_clock(s: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(set(s)=={'clocks','paths','exceptions'},'Timing constraint schema')
    clocks=s['clocks'];paths=s['paths'];ex=s['exceptions'];require(isinstance(clocks,dict) and clocks and all(type(k)is str and finite(v) and v>0 for k,v in clocks.items()) and isinstance(paths,list) and 1<=len(paths)<=100000 and isinstance(ex,dict),'Timing bounds')
    names=set();out=[]
    for p in paths:
      require(set(p)=={'name','launch','capture','delay_s','setup_s'} and type(p['name'])is str and p['name'] not in names and p['launch'] in clocks and p['capture'] in clocks and all(finite(p[k]) and p[k]>=0 for k in ('delay_s','setup_s')),'Path contract');names.add(p['name']);e=ex.get(p['name'],1)
      require(e=='false' or type(e)is int and 1<=e<=100,'Explicit exception')
      if e=='false':out.append(dict(name=p['name'],excluded=True));continue
      require(p['launch']==p['capture'] or p['name'] in ex,'Cross-clock path requires explicit synchronous constraint or false path')
      required=e*clocks[p['capture']]-p['setup_s'];out.append(dict(name=p['name'],excluded=False,required_s=required,slack_s=required-p['delay_s']))
    require(set(ex)<=names,'Unknown exception')
    return dict(scope='explicit path delays and capture-period multicycle/false path exception; no phase or CDC signoff',paths=out)
@_eda_instrument("brd_design032.execute")
def execute(s: '_EDAAny',dest: '_EDAAny') -> '_EDAAny':
    require(set(s)=={'analysis','controls'},'Physical research project')
    a=s['analysis'];c=s['controls'];d=Path(dest)
    if a=='pcb':return pcb(c,d)
    methods={'library':library_layout,'fabric':fabric,'boundary_scan':boundary_scan,'memory_bist':memory_bist,'scan_compact':scan_compact,'multi_clock':multi_clock}
    require(a in methods,'Design analysis');r=methods[a](c)
    d.mkdir(parents=True,exist_ok=False)
    if a=='fabric':
      blob=encode_fabric(r);(d/'synthetic_config.bin').write_bytes(blob);require(decode_fabric(blob)['shape']==r['shape'],'Synthetic configuration roundtrip')
    (d/'project.json').write_text(json.dumps(s,indent=2));(d/'results.json').write_text(json.dumps(r,indent=2,allow_nan=False));seal(d);return r
