"""Independent exact certificates, including extended schema original recipes."""
from typing import Any as _EDAAny
import hashlib,json,math,re,struct
from . import extended as k
from ..family_grid_extended import STRATEGIES

KERNELS={'D07-F02':k.balance,'D07-F05':k.factor,'D16-F07':k.affine,'D20-F02':k.rtl,'D20-F07':k.route,'D20-F09':k.approval}

def verify(fid: '_EDAAny',p: '_EDAAny',o: '_EDAAny',expected: '_EDAAny'=None) -> '_EDAAny':
    m=o['metrics']
    if expected is not None and any(m.get(a)!=b for a,b in expected.items()):return False
    if fid=='D07-F02':
        a,b,t=p['early_leaves'],p['late_leaves'],p['late_arrival'];ready={i:0 if i<a else t for i in range(a+b)};used=set()
        for j,u,v,r in o['nodes']:
            if j in ready or u==v or u in used or v in used or u not in ready or v not in ready or r!=max(ready[u],ready[v])+1:return False
            used.update((u,v));ready[j]=r
        roots=set(ready)-used;weight=a+b*(1<<t);lower=(weight-1).bit_length()
        return len(roots)==1 and o['root'] in roots and ready[o['root']]==lower==m['arrival_ticks']==o['optimal_lower_bound'] and o['kraft_weight']==weight and o['optimal'] and len(o['nodes'])==m['and_nodes']==a+b-1 and m['leaf_count']==a+b
    if fid=='D07-F05':
        s,r,n=p['shared_literals'],p['residual_literals'],p['products'];original=[set(range(s))|set(range(s+i*r,s+(i+1)*r)) for i in range(n)]
        valid=set(o['common'])==set.intersection(*original) and all(set(o['common'])|set(x)==z for x,z in zip(o['residual'],original)) and len(o['residual'])==n
        before=sum(len(x)-1 for x in original)+n-1;after=len(o['common'])-1+sum(len(x)-1 for x in o['residual'])+n
        return valid and m['equivalent'] and m['literal_saving']==s*(n-1) and o['gate_count_before']==before and o['gate_count_after']==after and o['gate_saving']==before-after
    if fid=='D16-F07':
        M=2**p['width'];d=[(p['lhs_'+x]-p['rhs_'+x])%M for x in ('offset','a','b')];g=math.gcd(M,*d[1:]);N=M*g if d[0]%g==0 else 0;w=o['counterexample']
        if w is not None:
            x,y=w['x'],w['y'];l=(p['lhs_a']*x+p['lhs_b']*y+p['lhs_offset'])%M;r=(p['rhs_a']*x+p['rhs_b']*y+p['rhs_offset'])%M
            if l==r or w['left']!=l or w['right']!=r:return False
        return m['equivalent']==(d==[0,0,0])==(w is None) and o['coefficient_residues']==d and o['equal_assignments']==N and o['total_assignments']==M*M
    if fid=='D20-F02':
        iw,ow,a,b,c=[p[x] for x in ('input_width','output_width','a_coefficient','b_coefficient','offset')];A=o['signed_digit_a'];B=o['signed_digit_b']
        if sum(sign*2**i for i,sign in A)!=a or sum(sign*2**i for i,sign in B)!=b:return False
        if any(s not in (-1,1) for ts in (A,B) for i,s in ts) or any(any(y[0]-x[0]<=1 for x,y in zip(ts,ts[1:])) for ts in (A,B)):return False
        lines=o['rtl_draft'].splitlines();head=f'module affine_eda(input [{iw-1}:0] a,b, output [{ow-1}:0] y);'
        if lines[:2]!=[head,f'wire [{ow-1}:0] aa=a, bb=b;'] or lines[-1]!='endmodule':return False
        expression=f"assign y = {ow}'d{c}"+''.join((' + ' if s==1 else ' - ')+f'({name} << {i})' for name,ts in [('aa',A),('bb',B)] for i,s in ts)+';'
        if lines[2]!=expression:return False
        vals=[(a*x+b*y+c)%2**ow for x in range(2**iw) for y in range(2**iw)];digest=hashlib.sha256(struct.pack('<'+'H'*len(vals),*vals)).hexdigest()
        return m['verified'] and m['vectors']==len(vals) and m['output_checksum']==sum(vals) and digest==o['truth_table_sha256'] and o['shift_terms']==len(A)+len(B)
    if fid=='D20-F07':
        rows=[];b=p['budget'];s=p['required_scope']
        for f,c,q in [('D15-F01',12,35),('D15-F03',48,70),('D15-F02',90,105)]:rows.append(dict(family_id=f,cost=c,coverage=q,budget_shortfall=max(0,c-b),scope_shortfall=max(0,s-q),eligible=c<=b and q>=s))
        eligible=[r for r in rows if r['eligible']];best=min(eligible,key=lambda x:x['cost']) if eligible else None;f=best['family_id'] if best else None;c=best['cost'] if best else 0
        plan=['parameter validation','immutable plan approval','isolated solver','evidence'] if best else []
        binding=dict(budget=b,required_scope=s,family_id=f,reserved_units=c,plan=plan)
        return m['selected_family']==f and m['reserved_units']==c and m['requires_approval']==bool(best) and m['abstained']==(not best) and o['alternatives']==rows and o['plan_binding']==binding and o['plan_sha256']==hashlib.sha256(json.dumps(binding,sort_keys=True,separators=(',',':')).encode()).hexdigest() and not o['executed_external_effects']
    if fid=='D20-F09':
        reasons=[name for name,x in [('not_allowlisted',not p['allowlisted']),('state',p['state']!='approved'),('hash_mismatch',p['plan_hash']!=p['approved_hash']),('expired',p['elapsed_ticks']>=p['expiry_ticks']),('budget',p['requested_units']>p['remaining_units'])] if x]
        return m['allowed']==(not reasons) and m['reason']==(reasons[0] if reasons else 'allowed') and m['remaining_after']==p['remaining_units']-(0 if reasons else p['requested_units']) and o['all_denial_reasons']==reasons and o['approval_ticks_remaining']==max(0,p['expiry_ticks']-p['elapsed_ticks']) and o['budget_shortfall']==max(0,p['requested_units']-p['remaining_units'])
    raise KeyError(fid)
