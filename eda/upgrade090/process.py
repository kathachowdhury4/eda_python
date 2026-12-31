"""Typed process cross-checks and safe model card/temperature intake."""
from typing import Any as _EDAAny
import hashlib,math,re
from ..spec import require

def layer_datatype(mapping: '_EDAAny',observed: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    expected={};names=set()
    for x in mapping:
        require(set(x)=={'name','layer','datatype'} and isinstance(x['name'],str) and x['name'] not in names and type(x['layer']) is int and type(x['datatype']) is int and 0<=x['layer']<=65535 and 0<=x['datatype']<=65535,"Layer mapping")
        k=(x['layer'],x['datatype']);require(k not in expected,"Ambiguous layer/datatype");expected[k]=x['name'];names.add(x['name'])
    seen=set()
    for x in observed:
        require(len(x)==2 and all(type(v) is int for v in x),"Layer/datatype observation");seen.add(tuple(x))
    return dict(unknown=sorted(seen-set(expected)),unused=sorted(set(expected)-seen),passed=seen<=set(expected),scope='typed mapping comparison; no foundry mapping authority inferred')
def corner_mapping(corners: '_EDAAny',requested: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    index={}
    for c in corners:
        require(set(c)=={'id','process','temperature_C','voltage_V'} and c['id'] not in index and isinstance(c['process'],str) and -273.15<c['temperature_C']<=1000 and c['voltage_V']>0 and math.isfinite(c['voltage_V']),"Corner schema")
        index[c['id']]=c
    bad=[]
    for q in requested:
        require(set(q)=={'id','process','temperature_C','voltage_V'},"Requested corner")
        if q['id'] not in index or q!=index[q['id']]:bad.append(q['id'])
    return dict(mismatches=bad,passed=not bad)
def model_card_intake(text: '_EDAAny',expected_sha256: '_EDAAny',declared_license: '_EDAAny',allowed_licenses: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    """Accept typed .MODEL statements and + continuation only, not executable decks.
    This checks caller-supplied license policy, not legal entitlement.
    """
    require(isinstance(text,str) and len(text)<=2_000_000 and re.fullmatch('[0-9a-f]{64}',expected_sha256),"Model card budget/hash")
    digest=hashlib.sha256(text.encode()).hexdigest();require(digest==expected_sha256 and declared_license in allowed_licenses,"Model card hash/license policy")
    rows=[]
    for line in text.splitlines():
        line=line.strip()
        if not line or line.startswith('*'):continue
        require('\x00' not in line and ';' not in line and not any(x in line.lower() for x in ('.include','.lib','.control','.shell')),"Executable or external model card directive")
        if re.match(r'^\.model\s+\w+\s+\w+',line,re.I):rows.append(line)
        elif line.startswith('+') and rows:rows[-1]+=' '+line[1:].strip()
        else:raise ValueError('Only model statements and continuation supported')
    require(rows and len(rows)<=1000,"Model card count")
    names=[x.split()[1].lower() for x in rows];require(len(set(names))==len(names),"Duplicate model names")
    return dict(models=names,sha256=digest,declared_license=declared_license,accepted=True,scope='syntax intake and caller license policy; not SPICE execution or foundry authorization')
def parameter_audit(shapes: '_EDAAny',ports: '_EDAAny',process: '_EDAAny',schematic: '_EDAAny',tolerance_m: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    """Independent axis-aligned rectangle intersection cross-check of extracted W/L.
    The EDA extractor is separately executed and all recognized devices compared.
    """
    from ..upgrade084.device_extract import extract
    require(tolerance_m>=0,"Dimension tolerance")
    result=extract(shapes,ports,process,schematic)
    layers=process['layers'];active=[];poly=[]
    for x in shapes:
        p=x['polygon'];xs={v[0] for v in p};ys={v[1] for v in p}
        require(len(xs)==2 and len(ys)==2 and len(p)==5,"Axis-aligned rectangle audit")
        box=(min(xs),max(xs),min(ys),max(ys))
        if x['layer']==layers['active']:active.append(box)
        if x['layer']==layers['poly']:poly.append(box)
    reference=[]
    for a in active:
        for b in poly:
            if max(a[0],b[0])<min(a[1],b[1]) and max(a[2],b[2])<min(a[3],b[3]):
                reference.append(((a[3]-a[2])*process['dbu_m'],(min(a[1],b[1])-max(a[0],b[0]))*process['dbu_m']))
    actual=sorted((x['w'],x['l']) for x in result['dimensions_m']);reference.sort()
    require(len(actual)==len(reference),"Extraction device count mismatch")
    errors=[max(abs(a-b),abs(c-d)) for (a,c),(b,d) in zip(actual,reference)]
    return dict(local_lvs_passed=result['passed'],reference_dimensions_m=reference,actual_dimensions_m=actual,max_error_m=max(errors,default=0),passed=result['passed'] and all(e<=tolerance_m for e in errors),scope='independent geometric cross-check of bounded typed rectangular MOS process; no proprietary deck or measured device correlation')
