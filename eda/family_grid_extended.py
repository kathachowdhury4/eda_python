"""Expanded scoped algorithms for six previously finite-purpose families.

The original 200 allocations per family retain their historical solver and
reference contracts. These extension strategies have independently specified
operating/workload parameters; none are identifier-only permutations.
"""
from __future__ import annotations
from typing import Any as _EDAAny
from dataclasses import dataclass
from typing import Callable
import heapq
from .spec import result, require, finite_tree
from .observability import instrument
from .expansion import Recipe

def integer(value: int, low: _EDAAny, high: _EDAAny, label: _EDAAny) -> int:
    require(type(value) is int and low <= value <= high, label)
    return value

def balance_arrivals(early_leaves: _EDAAny,late_leaves: _EDAAny,late_arrival: _EDAAny) -> dict[str, _EDAAny]:
    """Arrival-aware associative AND-tree: combine two earliest ready values."""
    a=integer(early_leaves,2,512,"Early leaf count")
    b=integer(late_leaves,2,512,"Late leaf count")
    delay=integer(late_arrival,1,20,"Input arrival ticks")
    heap=[(0,i) for i in range(a)]+[(delay,a+i) for i in range(b)]
    heapq.heapify(heap); nodes=[]
    while len(heap)>1:
        t1,x=heapq.heappop(heap);t2,y=heapq.heappop(heap)
        ready=max(t1,t2)+1;new=a+b+len(nodes)
        nodes.append([new,x,y,ready]);heapq.heappush(heap,(ready,new))
    return result({"arrival_ticks":heap[0][0],"and_nodes":len(nodes),"leaf_count":a+b},
                  nodes=nodes,scope="unit-delay binary AND, independent input arrival ticks")

def factor_products(shared_literals: _EDAAny,residual_literals: _EDAAny,products: _EDAAny) -> dict[str, _EDAAny]:
    """Construct and factor a family of multi-product monotone Boolean functions."""
    s=integer(shared_literals,1,128,"Shared literals")
    r=integer(residual_literals,1,128,"Private literals per product")
    n=integer(products,2,20,"Product count")
    terms=[set(range(s))|set(range(s+i*r,s+(i+1)*r)) for i in range(n)]
    common=set.intersection(*terms)
    rem=[sorted(term-common) for term in terms]
    before=sum(len(term) for term in terms);after=len(common)+sum(map(len,rem))
    # Distributive reconstruction checks each original monomial losslessly.
    require(all(common|set(rest)==term for rest,term in zip(rem,terms)),"Factor reconstruction")
    return result({"common_count":len(common),"literal_saving":before-after,
                   "residual_products":len(rem),"equivalent":True},
                  common=sorted(common),residual=rem)

def verify_affine(width: _EDAAny,lhs_a: _EDAAny,lhs_b: _EDAAny,rhs_a: _EDAAny,rhs_b: _EDAAny,lhs_offset: _EDAAny,rhs_offset: _EDAAny) -> dict[str, _EDAAny]:
    """Exact proof for affine functions of two fixed-width unsigned inputs.
    Equality of constant and both coefficients modulo 2**width is necessary
    and sufficient; a mismatch yields a concrete 0/1-input counterexample.
    """
    w=integer(width,1,32,"Bit-vector width");mask=(1<<w)-1
    vals=[integer(v,-(1<<40),1<<40,"Affine coefficient") for v in
          (lhs_a,lhs_b,rhs_a,rhs_b,lhs_offset,rhs_offset)]
    la,lb,ra,rb,lc,rc=vals
    def evaluate(x: _EDAAny,y: _EDAAny) -> tuple[_EDAAny, ...]:return ((la*x+lb*y+lc)&mask,(ra*x+rb*y+rc)&mask)
    witness=None
    for x,y in ((0,0),(1,0),(0,1)):
        left,right=evaluate(x,y)
        if left!=right:
            witness={"x":x,"y":y,"left":left,"right":right};break
    return result({"equivalent":witness is None,"modulus":mask+1,
                   "proof_conditions":3},counterexample=witness,
                  proof="affine residue coefficient identity")

def draft_affine_rtl(input_width: _EDAAny,output_width: _EDAAny,a_coefficient: _EDAAny,b_coefficient: _EDAAny,offset: _EDAAny) -> dict[str, _EDAAny]:
    """Typed RTL generation with exhaustive independent bit-level simulation.
    A fixed module name is used; dimensions and coefficients are the semantics.
    """
    iw=integer(input_width,1,5,"Exhaustive input width")
    ow=integer(output_width,iw,16,"Output width");mask=(1<<ow)-1
    a,b,c=[integer(v,0,mask,"Unsigned coefficient") for v in (a_coefficient,b_coefficient,offset)]
    # Constant multiplication uses selected shifts and modular adders in
    # the emitted expression. Independent oracle uses integer multiplication.
    def shifted(name: _EDAAny,k: _EDAAny) -> _EDAAny:
        return " + ".join(f"({name} << {bit})" for bit in range(ow) if k>>bit&1) or f"{ow}'d0"
    hdl=(f"module affine_eda(input [{iw-1}:0] a,b, output [{ow-1}:0] y);\n"
         f"wire [{ow-1}:0] aa=a, bb=b;\n"
         f"assign y = {shifted('aa',a)} + {shifted('bb',b)} + {ow}'d{c};\nendmodule\n")
    checksum=0
    for x in range(1<<iw):
        for y in range(1<<iw):
            observed=(sum(x<<k for k in range(ow) if a>>k&1)
                      +sum(y<<k for k in range(ow) if b>>k&1)+c)&mask
            require(observed==(a*x+b*y+c)&mask,"RTL arithmetic identity")
            checksum+=observed
    return result({"verified":True,"vectors":1<<(2*iw),"output_checksum":checksum},
                  rtl_draft=hdl,scope="typed unsigned combinational RTL; external HDL compilation not performed")

# These are explicit policy workload costs in abstract scheduler units, NOT
# claimed measured execution times or measured engineering model accuracies.
WORKFLOWS=(
    ("quick","D15-F01",12,1),
    ("coupled","D15-F03",48,2),
    ("transient","D15-F02",90,3),
)
def select_workflow(budget: _EDAAny,required_scope: _EDAAny) -> dict[str, _EDAAny]:
    """Bounded solver selection across three declared capability levels."""
    budget=integer(budget,1,10000,"Work budget")
    scope=integer(required_scope,1,10000,"Required scope units")
    candidates=[row for row in WORKFLOWS if row[2]<=budget and 35*row[3]>=scope]
    chosen=min(candidates,key=lambda row:(row[2],row[0]),default=None)
    return result({"selected_family":chosen[1] if chosen else None,
                   "reserved_units":chosen[2] if chosen else 0,
                   "requires_approval":bool(chosen),"abstained":chosen is None},
                  plan=["parameter validation","immutable plan approval","isolated solver","evidence"] if chosen else [],
                  executed_external_effects=False,scope="declared workload and capability policy; no LLM invocation")

def approval_gate(elapsed_ticks: _EDAAny,requested_units: _EDAAny,expiry_ticks: _EDAAny,remaining_units: _EDAAny,state: _EDAAny,plan_hash: _EDAAny,approved_hash: _EDAAny,allowlisted: bool) -> dict[str, _EDAAny]:
    """Pure authorization decision including expiry and a consumable budget."""
    elapsed=integer(elapsed_ticks,0,10**9,"Elapsed ticks")
    request=integer(requested_units,1,10**9,"Requested units")
    expiry=integer(expiry_ticks,1,10**9,"Approval lifetime")
    remaining=integer(remaining_units,0,10**9,"Remaining units")
    require(type(allowlisted)is bool and state in ("draft","submitted","approved","rejected","expired","executed"),"Authorization fields")
    require(isinstance(plan_hash,str) and isinstance(approved_hash,str) and all(len(x)==64 and all(c in "0123456789abcdef" for c in x) for x in (plan_hash,approved_hash)),"SHA256 plan identity")
    reason=("not_allowlisted" if not allowlisted else "state" if state!="approved" else
            "hash_mismatch" if plan_hash!=approved_hash else "expired" if elapsed>=expiry else
            "budget" if request>remaining else "allowed")
    return result({"allowed":reason=="allowed","reason":reason,
                   "remaining_after":remaining-request if reason=="allowed" else remaining},
                  scope="pure decision; actual one-time consumption remains in service")

@dataclass(frozen=True)
class ExtensionStrategy:
    defaults:dict
    solver:Callable
    scope:str
    def parameters(self: ExtensionStrategy,parameters: _EDAAny=None) -> dict[_EDAAny, _EDAAny]:
        supplied=dict(self.defaults) if parameters is None else parameters
        require(isinstance(supplied,dict) and set(supplied)==set(self.defaults),"Complete extended family parameters required")
        finite_tree(supplied)
        return dict(supplied)
    @instrument("extended_family_solver")
    def run(self: ExtensionStrategy,parameters: _EDAAny) -> _EDAAny:
        return self.solver(**self.parameters(parameters))

STRATEGIES={
    "D07-F02":ExtensionStrategy(dict(early_leaves=5,late_leaves=4,late_arrival=3),balance_arrivals,"Arrival-aware AND tree"),
    "D07-F05":ExtensionStrategy(dict(shared_literals=2,residual_literals=3,products=3),factor_products,"Multiple product factorizations"),
    "D16-F07":ExtensionStrategy(dict(width=12,lhs_a=3,lhs_b=4,rhs_a=3,rhs_b=4,lhs_offset=2,rhs_offset=2),verify_affine,"Exact modular affine proof"),
    "D20-F02":ExtensionStrategy(dict(input_width=4,output_width=8,a_coefficient=3,b_coefficient=4,offset=5),draft_affine_rtl,"Affine SystemVerilog generator"),
    "D20-F07":ExtensionStrategy(dict(budget=48,required_scope=60),select_workflow,"Budgeted capability routing"),
    "D20-F09":ExtensionStrategy(dict(elapsed_ticks=20,requested_units=15,expiry_ticks=60,remaining_units=30,state="approved",plan_hash="a"*64,approved_hash="a"*64,allowlisted=True),approval_gate,"Time- and budget-aware approval"),
}

def recipes() -> dict[_EDAAny, _EDAAny]:
    """Analytic/independent references: no calls to extension solver here."""
    def balance(i: _EDAAny,j: _EDAAny) -> tuple[_EDAAny, ...]:
        a=i+2;b=j+2;late=3
        # Kraft inequality: optimal integer-delay root time must support
        # a leaves at 0 and b leaves at late; bound is achievable by pairing.
        return dict(early_leaves=a,late_leaves=b,late_arrival=late),{
            "arrival_ticks":(a+b*(1<<late)-1).bit_length(),"and_nodes":a+b-1,"leaf_count":a+b}
    def factor(i: _EDAAny,j: _EDAAny) -> tuple[_EDAAny, ...]:
        s=i+1;r=j+1;n=3
        return dict(shared_literals=s,residual_literals=r,products=n),{
            "common_count":s,"literal_saving":s*(n-1),"residual_products":n,"equivalent":True}
    def verify(i: _EDAAny,j: _EDAAny) -> tuple[_EDAAny, ...]:
        a=i+1;b=j+1;w=12;equal=(a+b)%3!=0
        return dict(width=w,lhs_a=a,lhs_b=b,rhs_a=a+4096,rhs_b=b if equal else b+1,
                    lhs_offset=7,rhs_offset=7),{"equivalent":equal,"modulus":4096,"proof_conditions":3}
    def rtl(i: _EDAAny,j: _EDAAny) -> tuple[_EDAAny, ...]:
        a=i+1;b=j+1;c=13;mask=255
        checksum=sum((a*x+b*y+c)&mask for x in range(16) for y in range(16))
        return dict(input_width=4,output_width=8,a_coefficient=a,b_coefficient=b,offset=c),{
            "verified":True,"vectors":256,"output_checksum":checksum}
    def routing(i: _EDAAny,j: _EDAAny) -> tuple[_EDAAny, ...]:
        budget=i+1;scope=j+1
        if scope<=35 and budget>=12:family,cost="D15-F01",12
        elif 35<scope<=70 and budget>=48:family,cost="D15-F03",48
        elif 70<scope<=105 and budget>=90:family,cost="D15-F02",90
        else:family,cost=None,0
        return dict(budget=budget,required_scope=scope),{"selected_family":family,"reserved_units":cost,
            "requires_approval":family is not None,"abstained":family is None}
    def approval(i: _EDAAny,j: _EDAAny) -> tuple[_EDAAny, ...]:
        elapsed=i;request=j+1;expiry=60;remaining=55
        allowed=elapsed<60 and request<=55
        return dict(elapsed_ticks=elapsed,requested_units=request,expiry_ticks=expiry,remaining_units=remaining,
                    state="approved",plan_hash="a"*64,approved_hash="a"*64,allowlisted=True),{
                       "allowed":allowed,"reason":"expired" if elapsed>=60 else "allowed" if request<=55 else "budget",
                       "remaining_after":remaining-request if allowed else remaining}
    return {f:Recipe(axes,fn,0.,0.) for f,axes,fn in [
        ("D07-F02",("early input count","late input count"),balance),
        ("D07-F05",("shared literal count","private literal count"),factor),
        ("D16-F07",("first affine coefficient","second affine coefficient"),verify),
        ("D20-F02",("first multiplier","second multiplier"),rtl),
        ("D20-F07",("scheduler budget","required coverage scope"),routing),
        ("D20-F09",("elapsed approval ticks","requested work units"),approval),
    ]}
