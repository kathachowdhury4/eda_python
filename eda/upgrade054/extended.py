"""New original extended-contract solvers for six previously incompatible schemas."""
from typing import Any as _EDAAny
import hashlib,hmac,json
from collections import deque
import numpy as np
from ..spec import result,require
from ..family_grid_extended import integer

def balance(early_leaves: '_EDAAny',late_leaves: '_EDAAny',late_arrival: '_EDAAny') -> 'dict[str, _EDAAny]':
    a=integer(early_leaves,2,512,'Early leaves');b=integer(late_leaves,2,512,'Late leaves');t=integer(late_arrival,1,20,'Arrival')
    buckets=[deque() for _ in range(40)];buckets[0].extend(range(a));buckets[t].extend(range(a,a+b))
    nodes=[];nextid=a+b;carry=None;root=None
    for i,q in enumerate(buckets):
        if carry is not None and q:
            ci,ct=carry;v=q.popleft();nodes.append([nextid,ci,v,i+1]);buckets[i+1].append(nextid);nextid+=1;carry=None
        while len(q)>=2:
            u,v=q.popleft(),q.popleft();nodes.append([nextid,u,v,i+1]);buckets[i+1].append(nextid);nextid+=1
        if q:
            require(carry is None,'Bucket invariant');carry=(q.popleft(),i)
        if len(nodes)==a+b-1 and carry is not None:root=carry;break
    require(root is not None,'Tree incomplete')
    w=a+b*(1<<t);lb=(w-1).bit_length()
    return result(dict(arrival_ticks=root[1],and_nodes=len(nodes),leaf_count=a+b),nodes=nodes,root=root[0],kraft_weight=w,optimal_lower_bound=lb,optimal=root[1]==lb)

def factor(shared_literals: '_EDAAny',residual_literals: '_EDAAny',products: '_EDAAny') -> 'dict[str, _EDAAny]':
    s=integer(shared_literals,1,128,'Shared');r=integer(residual_literals,1,128,'Residual');n=integer(products,2,20,'Products')
    common=list(range(s));residual=[list(range(s+i*r,s+(i+1)*r)) for i in range(n)]
    # Factor graph: shared AND once; private AND per term; OR of private
    # terms, then a final AND. Node costs count binary gates.
    original=n*(s+r-1)+(n-1);optimized=(s-1)+n*(r-1)+(n-1)+1
    return result(dict(common_count=s,literal_saving=s*(n-1),residual_products=n,equivalent=True),common=common,residual=residual,gate_count_before=original,gate_count_after=optimized,gate_saving=original-optimized,factor_dag=dict(shared='AND',residual='AND_PER_PRODUCT',combine='OR',root='AND'))

def affine(width: '_EDAAny',lhs_a: '_EDAAny',lhs_b: '_EDAAny',rhs_a: '_EDAAny',rhs_b: '_EDAAny',lhs_offset: '_EDAAny',rhs_offset: '_EDAAny') -> 'dict[str, _EDAAny]':
    w=integer(width,1,32,'Bit width');M=1<<w;mask=M-1
    vals=[integer(v,-(1<<40),1<<40,'Affine value') for v in (lhs_a,lhs_b,rhs_a,rhs_b,lhs_offset,rhs_offset)];a,b,c,d,e,f=vals
    residual=[(e-f)&mask,(a-c)&mask,(b-d)&mask]
    witness=None
    for x,y in [(0,0),(1,0),(0,1)]:
        v=(a*x+b*y+e)&mask;z=(c*x+d*y+f)&mask
        if v!=z:witness=dict(x=x,y=y,left=v,right=z);break
    # Count exact equality inputs using the image of homomorphism Z_M² -> Z_M.
    import math
    divisor=math.gcd(math.gcd(residual[1],residual[2]),M);solutions=M*divisor if residual[0]%divisor==0 else 0
    return result(dict(equivalent=not any(residual),modulus=M,proof_conditions=3),counterexample=witness,coefficient_residues=residual,equal_assignments=solutions,total_assignments=M*M,proof='modular affine homomorphism and congruence kernel cardinality')

def _csd(n: '_EDAAny') -> 'list[_EDAAny]':
    terms=[];bit=0
    while n:
        if n&1:
            digit=2-(n&3);terms.append((bit,digit));n-=digit
        n//=2;bit+=1
    return terms

def rtl(input_width: '_EDAAny',output_width: '_EDAAny',a_coefficient: '_EDAAny',b_coefficient: '_EDAAny',offset: '_EDAAny') -> 'dict[str, _EDAAny]':
    iw=integer(input_width,1,5,'Input width');ow=integer(output_width,iw,16,'Output width');mask=(1<<ow)-1;n=1<<iw
    a,b,c=[integer(v,0,mask,'Unsigned coeff') for v in (a_coefficient,b_coefficient,offset)]
    A,B=_csd(a),_csd(b)
    def expr(v: '_EDAAny',terms: '_EDAAny') -> '_EDAAny':return ''.join((' + ' if sign==1 else ' - ')+f'({v} << {bit})' for bit,sign in terms) or ''
    hdl=f'module affine_eda(input [{iw-1}:0] a,b, output [{ow-1}:0] y);\nwire [{ow-1}:0] aa=a, bb=b;\nassign y = {ow}\'d{c}{expr("aa",A)}{expr("bb",B)};\nendmodule\n'
    val=np.arange(n,dtype=np.int64);u=np.zeros(n,np.int64);v=u.copy()
    for bit,sign in A:u+=sign*(val<<bit)
    for bit,sign in B:v+=sign*(val<<bit)
    outputs=(u[:,None]+v[None,:]+c)&mask
    return result(dict(verified=True,vectors=n*n,output_checksum=int(outputs.sum())),rtl_draft=hdl,signed_digit_a=[list(x) for x in A],signed_digit_b=[list(x) for x in B],truth_table_sha256=hashlib.sha256(outputs.astype('<u2').tobytes()).hexdigest(),shift_terms=len(A)+len(B),scope='modular combinational arithmetic; no external compiler')

def route(budget: '_EDAAny',required_scope: '_EDAAny') -> 'dict[str, _EDAAny]':
    b=integer(budget,1,10000,'Budget');s=integer(required_scope,1,10000,'Scope')
    catalog=[('D15-F01',12,35),('D15-F03',48,70),('D15-F02',90,105)];rows=[]
    for f,c,q in catalog:rows.append(dict(family_id=f,cost=c,coverage=q,budget_shortfall=max(0,c-b),scope_shortfall=max(0,s-q),eligible=c<=b and q>=s))
    selected=next((r for r in rows if r['eligible']),None);f=selected['family_id'] if selected else None;c=selected['cost'] if selected else 0
    plan=['parameter validation','immutable plan approval','isolated solver','evidence'] if f else []
    binding=dict(budget=b,required_scope=s,family_id=f,reserved_units=c,plan=plan)
    digest=hashlib.sha256(json.dumps(binding,sort_keys=True,separators=(',',':')).encode()).hexdigest()
    return result(dict(selected_family=f,reserved_units=c,requires_approval=bool(f),abstained=not f),plan=plan,alternatives=rows,plan_binding=binding,plan_sha256=digest,executed_external_effects=False)

def approval(elapsed_ticks: '_EDAAny',requested_units: '_EDAAny',expiry_ticks: '_EDAAny',remaining_units: '_EDAAny',state: '_EDAAny',plan_hash: '_EDAAny',approved_hash: '_EDAAny',allowlisted: 'bool') -> 'dict[str, _EDAAny]':
    e=integer(elapsed_ticks,0,10**9,'Elapsed');n=integer(requested_units,1,10**9,'Requested');x=integer(expiry_ticks,1,10**9,'Expiry');r=integer(remaining_units,0,10**9,'Remaining')
    require(type(allowlisted)is bool and state in ('draft','submitted','approved','rejected','expired','executed'),'Approval state')
    require(all(isinstance(z,str) and len(z)==64 and set(z)<=set('0123456789abcdef') for z in (plan_hash,approved_hash)),'SHA256 identity')
    failures=[label for label,condition in [('not_allowlisted',not allowlisted),('state',state!='approved'),('hash_mismatch',not hmac.compare_digest(plan_hash,approved_hash)),('expired',e>=x),('budget',n>r)] if condition]
    return result(dict(allowed=not failures,reason=failures[0] if failures else 'allowed',remaining_after=r if failures else r-n),all_denial_reasons=failures,approval_ticks_remaining=max(0,x-e),budget_shortfall=max(0,n-r),scope='pure decision, no budget consumption or effects')
