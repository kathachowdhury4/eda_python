"""Authenticated process-deck execution, with independently provisioned trust.
Only supported declarative rule dialects; proprietary executables are not run.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import hashlib,json,datetime
from pathlib import Path
from ..spec import require
from ..signoff import safe_file,file_digest,canonical
from ..upgrade084.pdk import verify,load
from ..upgrade090.evidence import assess_bundle

def _role(root: '_EDAAny',m: '_EDAAny',name: '_EDAAny') -> '_EDAAny':
    rows=[a for a in m['artifacts'] if a['role']==name]
    require(len(rows)==1,"Exactly one executable typed deck: "+name)
    p=safe_file(root,rows[0]['path']);raw=p.read_bytes()
    require(len(raw)<=20_000_000 and hashlib.sha256(raw).hexdigest()==rows[0]['sha256'],"Deck identity changed")
    def unique(items: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
        r={}
        for k,v in items:require(k not in r,"Duplicate deck key");r[k]=v
        return r
    return json.loads(raw,object_pairs_hook=unique,parse_constant=lambda x:(_ for _ in ()).throw(ValueError('Nonfinite deck')))

@_eda_instrument("upgrade091.foundry.licensed_layout")
def licensed_layout(root: '_EDAAny',trust_path: '_EDAAny',design_path: '_EDAAny',authorization_root: '_EDAAny',authorization_trust: '_EDAAny',expected_revision: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    """Local CLI/operator paths only. Signed authorization must bind this design.
    Research fixtures exercise parsing but cannot obtain industrial eligibility.
    """
    root=Path(root);design_path=Path(design_path)
    identity=verify(root,trust_path);m=load(safe_file(root,'pdk_manifest.json'))
    require(hashlib.sha256(canonical(m)).hexdigest()==identity['manifest_sha256'] and identity['revision']==expected_revision,"PDK revision changed")
    raw=design_path.read_bytes();require(len(raw)<=30_000_000,"Design size")
    dh=hashlib.sha256(raw).hexdigest();auth=assess_bundle(authorization_root,authorization_trust,'084-01',dh)
    am=load(safe_file(Path(authorization_root),'evidence.json'))
    require(hashlib.sha256(canonical(am)).hexdigest()==auth['manifest_sha256'],"Authorization manifest changed")
    deck_art=next(a for a in am['artifacts'] if a['role']=='rule_deck')
    local_drc=[a for a in m['artifacts'] if a['role']=='drc']
    require(len(local_drc)==1 and deck_art['sha256']==local_drc[0]['sha256'],"Authorization does not bind executable deck")
    require(am['organization']==m['organization'],"Authorization organization differs from process issuer")
    license_art=next(a for a in am['artifacts'] if a['role']=='license_authorization')
    lp=safe_file(Path(authorization_root),license_art['path']);require(file_digest(lp)==license_art['sha256'],"License artifact drift")
    permission=load(lp);require(set(permission)=={'schema','organization','process','revision','rule_deck_sha256','design_sha256','permitted_operation','expires_utc'} and permission['schema']=='eda.deck.authorization.v1',"Typed authorization required")
    require(permission['organization']==m['organization'] and permission['process']==m['process'] and permission['revision']==m['revision'] and permission['rule_deck_sha256']==deck_art['sha256'] and permission['design_sha256']==dh and permission['permitted_operation']=='local_declarative_layout_verification',"Authorization scope mismatch")
    expires=datetime.datetime.fromisoformat(permission['expires_utc'].replace('Z','+00:00'))
    require(expires.tzinfo is not None and expires>datetime.datetime.now(datetime.timezone.utc),"Authorization expired")

    tech=_role(root,m,'technology');drc=_role(root,m,'drc');lvs=_role(root,m,'lvs')
    require(set(tech)=={'schema','dbu_m','layers'} and tech['schema']=='eda.manhattan.technology.v1' and type(tech['dbu_m']) in (float,int) and 0<tech['dbu_m']<1,"Technology dialect")
    require(set(drc)=={'schema','rules'} and drc['schema']=='eda.manhattan.drc.v1' and lvs=={'schema':'eda.manhattan.terminal-lvs.v1'},"Unsupported rule dialect")
    def unique(items: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
        r={}
        for k,v in items:require(k not in r,"Duplicate design key");r[k]=v
        return r
    design=json.loads(raw,object_pairs_hook=unique,parse_constant=lambda x:(_ for _ in ()).throw(ValueError('Nonfinite design')));require(set(design)=={'dbu_m','shapes','terminals','schematic'} and design['dbu_m']==tech['dbu_m'],"Design DBU mismatch")
    rules=drc['rules']
    ids=set(tech['layers'].values());require(len(ids)==len(tech['layers']) and all(type(x) is int for x in ids) and ids=={int(x) for x in rules['metals']}|{int(x) for x in rules['vias']},"Technology rule layer mismatch")
    from ..upgrade083.layout import check
    result=check(design['shapes'],rules,design['terminals'],design['schematic'])
    require(file_digest(design_path)==dh,"Design changed during execution")
    return dict(pdk=identity,design_sha256=dh,authorization=auth,rule_deck_sha256=deck_art['sha256'],verification=result,eligible_for_review=bool(result['passed'] and auth['eligible_for_human_review']),foundry_acceptance_issued=False,scope="Authenticated supported Manhattan deck only; no foundry acceptance inferred")
