"""Independent evidence ingestion for external-only acceptance gates.
Test signatures exercise integrity, not the truth of physical or foundry evidence.
"""
from typing import Any as _EDAAny
import base64,hashlib,json,re
from pathlib import Path
from .spec import require,ValidationError
from .signoff import safe_file,file_digest,canonical
from .workflow031 import seal
KINDS={'compact_release','design_rules','foundry_deck','package_drc','hardware_correlation'}
def assess(root: '_EDAAny',manifest: '_EDAAny',signature: '_EDAAny',trust: '_EDAAny',output: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PublicKey
    from cryptography.exceptions import InvalidSignature
    require(isinstance(trust,dict) and trust and all(type(k)is str and type(v)is bytes and len(v)==32 for k,v in trust.items()),'Independent trust configuration required')
    require(isinstance(manifest,dict) and set(manifest)=={'schema','kind','authority','release','design_sha256','artifacts','metrics'} and manifest['schema']=='eda.external.intake.v1' and manifest['kind'] in KINDS and manifest['authority'] in trust and type(manifest['release'])is str and manifest['release'].strip() and type(manifest['design_sha256'])is str and re.fullmatch('[0-9a-f]{64}',manifest['design_sha256']),'Manifest identity contract')
    try:Ed25519PublicKey.from_public_bytes(trust[manifest['authority']]).verify(base64.b64decode(signature,validate=True),canonical(manifest))
    except (InvalidSignature,ValueError,TypeError) as e:raise ValidationError('Independent signature required') from e
    files=manifest['artifacts'];require(isinstance(files,list) and 1<=len(files)<=1000,'Artifact count');roles=set();paths=set()
    for r in files:
      require(set(r)=={'role','path','sha256'} and type(r['role'])is str and r['role'] not in roles and type(r['path'])is str and r['path'] not in paths and type(r['sha256'])is str and re.fullmatch('[0-9a-f]{64}',r['sha256']),'Unique artifact identity')
      p=safe_file(Path(root),r['path']);require(p.stat().st_size>0 and file_digest(p)==r['sha256'],'Artifact tampered or empty');roles.add(r['role']);paths.add(r['path'])
    role_req={'compact_release':{'model_card','equation_source','reference'},'design_rules':{'rule_deck','report'},'foundry_deck':{'pdk','report'},'package_drc':{'assembly_rules','report'},'hardware_correlation':{'measurement','prediction'}}[manifest['kind']]
    require(role_req<=roles,'Required external input absent')
    rows=manifest['metrics'];require(isinstance(rows,list) and 1<=len(rows)<=100000,'Metric budget');names=set();grades=[]
    for r in rows:
      from .workflow031 import finite
      require(set(r)=={'name','actual','reference'} and type(r['name'])is str and r['name'] not in names and all(finite(r[k]) for k in ('actual','reference')),'Metric contract');names.add(r['name'])
      if r['reference']==0:require(r['actual']==0,'Exact zero gate')
      else:
       g=100*(1-abs(r['actual']/r['reference']-1));require(g>=95,'Numeric grade gate');grades.append(g)
    # This receipt does not establish the release scope or create a qualified model.
    out=dict(kind=manifest['kind'],authority=manifest['authority'],release=manifest['release'],design_sha256=manifest['design_sha256'],manifest_sha256=hashlib.sha256(canonical(manifest)).hexdigest(),verified_artifacts=len(files),metric_count=len(rows),minimum_grade=min(grades) if grades else None,receipt_status='integrity_checked_only',qualification_issued=False,scope='independent evidence intake, additional domain-specific acceptance remains mandatory')
    d=Path(output);require(not d.exists(),'New output path');d.mkdir(parents=True);(d/'receipt.json').write_text(json.dumps(out,indent=2));(d/'manifest_input.json').write_text(json.dumps(manifest,indent=2));(d/'signature.txt').write_text(signature);seal(d);return out
