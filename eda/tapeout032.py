"""Generic versioned rectangular mask export and ECO. No authorized foundry PDK."""
from typing import Any as _EDAAny
import json,hashlib,struct,math,copy
from pathlib import Path
from .spec import require
from .workflow031 import seal
from .physical_signoff030 import lvs
from .signoff import canonical

def _record(kind: '_EDAAny',typ: '_EDAAny',body: 'bytes'=b'') -> '_EDAAny':
    require(len(body)%2==0 and len(body)<=65530,'GDS record size');return struct.pack('>HBB',len(body)+4,kind,typ)+body
def _real(v: '_EDAAny') -> '_EDAAny':
    if v==0:return b'\0'*8
    require(math.isfinite(v) and v>0,'Positive real');e=64
    while v>=1:v/=16;e+=1
    while v<1/16:v*=16;e-=1
    m=round(v*2**56)
    if m==2**56:m//=16;e+=1
    require(0<=e<=127,'GDS exponent');return bytes([e])+m.to_bytes(7,'big')
def _name(x: '_EDAAny') -> '_EDAAny':
    b=x.encode('ascii');return b+b'\0'*(len(b)%2)
def gds(rects: '_EDAAny') -> '_EDAAny':
    date=struct.pack('>12h',*(2026,12,30,0,0,0)*2)
    b=[_record(0,2,struct.pack('>h',600)),_record(1,2,date),_record(2,6,_name('EDA_RESEARCH')),_record(3,5,_real(.001)+_real(1e-9)),_record(5,2,date),_record(6,6,_name('TOP'))]
    for r in rects:
      x,y,u,v=r['rect_nm'];xy=[x,y,u,y,u,v,x,v,x,y]
      b.extend([_record(8,0),_record(13,2,struct.pack('>h',r['layer'])),_record(14,2,struct.pack('>h',0)),_record(16,3,struct.pack('>10i',*xy)),_record(17,0)])
    b.extend([_record(7,0),_record(4,0)]);return b''.join(b)
def read_rectangles(blob: 'bytes') -> 'list[_EDAAny]':
    require(type(blob)is bytes and len(blob)<=10000000,'GDS input budget');i=0;out=[];layer=None;xy=None;opened=False;ended=False
    while i<len(blob):
      require(i+4<=len(blob),'Truncated GDS');n,k,t=struct.unpack_from('>HBB',blob,i);require(n>=4 and n%2==0 and i+n<=len(blob),'GDS length');p=blob[i+4:i+n];i+=n
      if k==8:require(not opened,'Nested boundary');opened=True;layer=None;xy=None
      elif k==13:require(opened and t==2 and len(p)==2,'GDS layer');layer=struct.unpack('>h',p)[0]
      elif k==16:
       require(opened and t==3 and len(p)==40,'Rectangular XY');a=struct.unpack('>10i',p);x,y,u,v=a[0],a[1],a[4],a[5];require(a==(x,y,u,y,u,v,x,v,x,y) and x<u and y<v,'Closed rectangle');xy=[x,y,u,v]
      elif k==17:require(opened and layer is not None and xy is not None,'Incomplete boundary');out.append(dict(layer=layer,rect_nm=xy));opened=False
      elif k==4:require(i==len(blob) and not opened,'End library');ended=True
      else:require(k in (0,1,2,3,5,6,7,14),'Unsupported record')
    require(ended and out,'Incomplete GDS file');return out
def release(s: '_EDAAny',dest: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(set(s)=={'pdk','geometry','terminals','schematic','revision'},'Layout release schema')
    p=s['pdk'];rs=s['geometry'];ts=s['terminals'];rev=s['revision']
    require(set(p)=={'name','version','layers'} and type(p['name'])is str and p['name'] and type(p['version'])is str and p['version'] and isinstance(p['layers'],dict) and p['layers'] and type(rev)is int and rev>=1,'Versioned generic technology')
    for k,v in p['layers'].items():require(type(k)is str and k.isdigit() and 0<=int(k)<=32767 and set(v)=={'min_width_nm','min_spacing_nm'} and all(type(x)is int and x>0 for x in v.values()),'Layer rules')
    require(isinstance(rs,list) and 1<=len(rs)<=2000 and isinstance(ts,list) and 1<=len(ts)<=4000,'Layout workload')
    names=set()
    for r in rs:
      require(set(r)=={'id','layer','rect_nm'} and type(r['id'])is str and r['id'] not in names and type(r['layer'])is int and str(r['layer']) in p['layers'] and isinstance(r['rect_nm'],list) and len(r['rect_nm'])==4 and all(type(x)is int and abs(x)<=2**31-1 for x in r['rect_nm']),'Shape contract')
      names.add(r['id']);x,y,u,v=r['rect_nm'];w=p['layers'][str(r['layer'])]['min_width_nm'];require(u-x>=w and v-y>=w,'Minimum width')
    parent=list(range(len(rs)))
    def find(i: '_EDAAny') -> '_EDAAny':
      while parent[i]!=i:parent[i]=parent[parent[i]];i=parent[i]
      return i
    for i,a in enumerate(rs):
      x,y,u,v=a['rect_nm']
      for j in range(i):
       b=rs[j]
       if b['layer']!=a['layer']:continue
       X,Y,U,V=b['rect_nm'];dx=max(x-U,X-u,0);dy=max(y-V,Y-v,0)
       if dx==dy==0:parent[find(i)]=find(j)
       else:require(math.hypot(dx,dy)>=p['layers'][str(a['layer'])]['min_spacing_nm'],'Minimum Euclidean spacing')
    groups={}
    for t in ts:
      require(set(t)=={'name','layer','xy_nm'} and type(t['name'])is str and isinstance(t['xy_nm'],list) and len(t['xy_nm'])==2 and all(type(x)is int for x in t['xy_nm']),'Terminal contract')
      x,y=t['xy_nm'];hits=[i for i,r in enumerate(rs) if r['layer']==t['layer'] and r['rect_nm'][0]<=x<=r['rect_nm'][2] and r['rect_nm'][1]<=y<=r['rect_nm'][3]]
      require(hits and len({find(i) for i in hits})==1,'Terminal not on unique conductor');groups.setdefault(find(hits[0]),[]).append(t['name'])
    require(set(groups)=={find(i) for i in range(len(rs))},'Orphan shape');extract=[dict(name=str(k),terminals=v) for k,v in groups.items()]
    comp=lvs(dict(schematic=s['schematic'],extracted=extract));require(comp['equivalent'],'Layout connectivity mismatch')
    g=gds(rs);expect=[dict(layer=r['layer'],rect_nm=r['rect_nm']) for r in rs];require(read_rectangles(g)==expect,'GDS rectangle roundtrip')
    d=Path(dest);d.mkdir(parents=True,exist_ok=False);(d/'layout.gds').write_bytes(g);(d/'project.json').write_text(json.dumps(s,indent=2));r=dict(scope='generic Manhattan rectangles, versioned user rules, extracted connectivity and minimal GDSII; no foundry qualification',revision=rev,pdk_sha256=hashlib.sha256(canonical(p)).hexdigest(),design_sha256=hashlib.sha256(canonical(s)).hexdigest(),lvs=comp,rectangles=len(rs),qualification_issued=False)
    (d/'results.json').write_text(json.dumps(r,indent=2));seal(d);return r
def eco(s: '_EDAAny',changes: '_EDAAny',dest: '_EDAAny') -> '_EDAAny':
    require(set(changes)=={'base_revision','rectangles'} and changes['base_revision']==s['revision'] and isinstance(changes['rectangles'],dict) and changes['rectangles'],'ECO revision contract')
    q=copy.deepcopy(s);q['revision']+=1
    names={r['id'] for r in q['geometry']};require(set(changes['rectangles'])<=names,'Unknown ECO shape')
    for r in q['geometry']:
      if r['id'] in changes['rectangles']:r['rect_nm']=changes['rectangles'][r['id']]
    return release(q,dest)
