"""Versioned, declarative Python equation-deck backend for compact device models.

This is an execution engine for independently supplied and approved equations,
NOT an implementation or substitute for a proprietary or standard BSIM, VBIC,
HICUM, or other named compact-model release. The caller must provide the exact
deck, parameter schema, and known reference fixtures. No eval/exec or plugin
imports are performed.
"""
from __future__ import annotations
from typing import Any as _EDAAny
import ast
import hashlib
import json
import math
from dataclasses import dataclass
from typing import Mapping
from scipy.optimize import brentq, least_squares
import numpy as np
from .compact_provider import BLOCKED_FAMILIES
from .spec import require,finite_tree

_ALLOWED_FUNCS={
    "abs":abs,"sqrt":math.sqrt,"exp":math.exp,"expm1":math.expm1,"log":math.log,
    "log1p":math.log1p,"tanh":math.tanh,"sinh":math.sinh,"cosh":math.cosh,
    "sin":math.sin,"cos":math.cos,"pow":math.pow,"min":min,"max":max,
}
_CONST={"pi":math.pi,"e":math.e,"q":1.602176634e-19,"k_b":1.380649e-23}

@dataclass(frozen=True)
class Parameter:
    lower:float
    upper:float
    unit:str
    def validate(self: Parameter,value: float | int) -> float:
        require(type(value) in (int,float) and math.isfinite(value) and
                self.lower<=value<=self.upper,"Parameter outside approved equation-deck range")
        return float(value)

class Expression:
    """Bounded AST (numeric literals, known names, arithmetic, math functions)."""
    def __init__(self: Expression,formula:str,names:set[str]) -> None:
        require(isinstance(formula,str) and 0<len(formula)<=4096,"Expression length")
        try:node=ast.parse(formula,mode="eval").body
        except SyntaxError as e:raise ValueError("Invalid equation expression") from e
        require(sum(1 for _ in ast.walk(node))<=256,"Equation expression too complex")
        self.node=node
        self._check(node,names,0)
    def _check(self: Expression,node: _EDAAny,names: _EDAAny,depth: _EDAAny) -> None:
        require(depth<25,"Expression tree depth")
        if isinstance(node,ast.Constant):
            require(type(node.value) in (int,float) and math.isfinite(node.value),"Only finite numerical literals")
        elif isinstance(node,ast.Name):
            require(node.id in names,"Unknown equation symbol: "+node.id)
        elif isinstance(node,ast.UnaryOp):
            require(isinstance(node.op,(ast.UAdd,ast.USub)),"Unsupported unary operator")
            self._check(node.operand,names,depth+1)
        elif isinstance(node,ast.BinOp):
            require(isinstance(node.op,(ast.Add,ast.Sub,ast.Mult,ast.Div,ast.Pow)),"Unsupported binary operator")
            self._check(node.left,names,depth+1);self._check(node.right,names,depth+1)
        elif isinstance(node,ast.IfExp):
            require(isinstance(node.test,ast.Compare) and len(node.test.ops)==1 and len(node.test.comparators)==1 and isinstance(node.test.ops[0],(ast.Lt,ast.LtE,ast.Gt,ast.GtE,ast.Eq,ast.NotEq)),"Piecewise equation requires a simple comparison")
            self._check(node.test.left,names,depth+1);self._check(node.test.comparators[0],names,depth+1)
            self._check(node.body,names,depth+1);self._check(node.orelse,names,depth+1)
        elif isinstance(node,ast.Call):
            require(isinstance(node.func,ast.Name) and node.func.id in _ALLOWED_FUNCS and
                    not node.keywords and 1<=len(node.args)<=4,"Unsupported mathematical function")
            for arg in node.args:self._check(arg,names,depth+1)
        else:require(False,"Unsupported equation syntax: "+type(node).__name__)
    def evaluate(self: Expression,values:Mapping[str,float])->float:
        try:return self._visit(self.node,values)
        except (ArithmeticError,ValueError,TypeError) as e:raise ValueError("Equation domain error") from e
    def _visit(self: Expression,n: _EDAAny,v: _EDAAny) -> float:
        if isinstance(n,ast.Constant):x=float(n.value)
        elif isinstance(n,ast.Name):x=v[n.id]
        elif isinstance(n,ast.UnaryOp):
            a=self._visit(n.operand,v);x=a if isinstance(n.op,ast.UAdd) else -a
        elif isinstance(n,ast.BinOp):
            a,b=self._visit(n.left,v),self._visit(n.right,v)
            if isinstance(n.op,ast.Add):x=a+b
            elif isinstance(n.op,ast.Sub):x=a-b
            elif isinstance(n.op,ast.Mult):x=a*b
            elif isinstance(n.op,ast.Div):x=a/b
            else:
                require(abs(b)<=10000,"Exponent outside bounded numeric budget")
                x=math.pow(a,b)
        elif isinstance(n,ast.IfExp):
            import operator
            ops={ast.Lt:operator.lt,ast.LtE:operator.le,ast.Gt:operator.gt,ast.GtE:operator.ge,ast.Eq:operator.eq,ast.NotEq:operator.ne}
            a,b=self._visit(n.test.left,v),self._visit(n.test.comparators[0],v)
            x=self._visit(n.body if ops[type(n.test.ops[0])](a,b) else n.orelse,v)
        else:
            args=[self._visit(q,v) for q in n.args]
            if n.func.id=="pow":require(len(args)==2 and abs(args[1])<=10000,"Exponent budget")
            x=float(_ALLOWED_FUNCS[n.func.id](*args))
        require(type(x) in (int,float) and math.isfinite(x) and abs(x)<=1e150,"Equation overflow or nonfinite intermediate")
        return float(x)

class EquationDeckBackend:
    """Evaluate an immutable approved numerical equation deck, including
    optional bracketed implicit state variables and conservation residuals."""
    def __init__(self: EquationDeckBackend,deck:dict) -> None:
        finite_tree(deck)
        require(set(deck)=={"family_id","implementation_version","parameters","equations","outputs","conservation"},
                "Exact equation deck contract")
        self.family_id=deck["family_id"];self.implementation_version=deck["implementation_version"]
        require(self.family_id in BLOCKED_FAMILIES and isinstance(self.implementation_version,str)
                and 0<len(self.implementation_version)<=100,"Versioned compact family required")
        self.source_digest=hashlib.sha256(json.dumps(deck,sort_keys=True,separators=(",",":"),allow_nan=False).encode()).hexdigest()
        self.parameters={}
        require(isinstance(deck["parameters"],dict) and 1<=len(deck["parameters"])<=300,"Parameter schema bounds")
        names=set(_CONST)|set(_ALLOWED_FUNCS)
        for k,v in deck["parameters"].items():
            require(k.isidentifier() and k not in names and isinstance(v,dict) and
                    set(v)=={"lower","upper","unit"} and isinstance(v["unit"],str),"Parameter schema")
            lo,hi=v["lower"],v["upper"]
            require(type(lo) in (float,int) and type(hi) in (float,int) and lo<=hi,"Parameter bounds")
            self.parameters[k]=Parameter(float(lo),float(hi),v["unit"]);names.add(k)
        self.equations=[]
        require(isinstance(deck["equations"],list) and len(deck["equations"])<=1500,"Equation deck size")
        for item in deck["equations"]:
            require(isinstance(item,dict),"Equation item")
            if "states" in item:
                require(set(item)=={"states","residuals","tolerance","max_evaluations"},"Coupled equation contract")
                states=item["states"];residuals=item["residuals"]
                tol,budget=item["tolerance"],item["max_evaluations"]
                require(isinstance(states,list) and 2<=len(states)<=32 and isinstance(residuals,list) and len(residuals)==len(states),"Square bounded coupled system")
                require(type(tol) in (int,float) and 1e-12<=tol<=1e-4 and type(budget)is int and 1<=budget<=500,"Coupled solver numerical controls")
                unknowns=[]
                for state in states:
                    require(isinstance(state,dict) and set(state)=={"name","lower","upper","initial"},"Coupled state contract")
                    k=state["name"];require(isinstance(k,str) and k.isidentifier() and k not in names and k not in unknowns,"Unique coupled state name")
                    unknowns.append(k)
                state_exprs=[tuple(Expression(state[k],names) for k in ("lower","upper","initial")) for state in states]
                res=[]
                for row in residuals:
                    require(isinstance(row,dict) and set(row)=={"expression","scale"},"Coupled residual contract")
                    res.append((Expression(row["expression"],names|set(unknowns)),Expression(row["scale"],names)))
                self.equations.append((tuple(unknowns),"coupled",(state_exprs,res),(float(tol),budget)))
                names.update(unknowns);continue
            require("name" in item,"Named equation")
            key=item["name"]
            require(isinstance(key,str) and key.isidentifier() and key not in names,"Duplicate equation symbol")
            if set(item)=={"name","expression"}:
                self.equations.append((key,"explicit",Expression(item["expression"],names),None))
            else:
                require(set(item)=={"name","residual","lower","upper","xtol","max_iter"},"Implicit equation contract")
                tol,steps=item["xtol"],item["max_iter"]
                require(type(tol) in (float,int) and 0<tol<=1e-3 and type(steps)is int and 1<=steps<=200,"Implicit numerical controls")
                funcs=(Expression(item["residual"],names|{key}),Expression(item["lower"],names),Expression(item["upper"],names))
                self.equations.append((key,"implicit",funcs,(tol,steps)))
            names.add(key)
        self.outputs=tuple(deck["outputs"])
        require(isinstance(deck["outputs"],list) and 1<=len(self.outputs)<=100 and
                len(set(self.outputs))==len(self.outputs) and all(k in names-set(_ALLOWED_FUNCS) for k in self.outputs),"Outputs require known numeric symbols")
        self.conservation=[]
        require(isinstance(deck["conservation"],list) and len(deck["conservation"])<=30,"Conservation checks")
        for item in deck["conservation"]:
            require(set(item)=={"expression","atol"} and type(item["atol"]) in (int,float) and 0<=item["atol"]<=1e-3,"Conservation tolerance")
            self.conservation.append((Expression(item["expression"],names),item["atol"]))
    def evaluate(self: EquationDeckBackend,parameters:dict)->dict:
        require(isinstance(parameters,dict) and set(parameters)==set(self.parameters),"Complete equation deck inputs required")
        values={**_CONST,**{k:self.parameters[k].validate(v) for k,v in parameters.items()}}
        for key,kind,fn,controls in self.equations:
            if kind=="explicit":values[key]=fn.evaluate(values)
            elif kind=="coupled":
                state_exprs,res=fn;tol,budget=controls
                bounds=np.array([[f.evaluate(values) for f in row] for row in state_exprs],dtype=float)
                lower,upper,initial=bounds.T
                require(bool(np.all(lower<upper) and np.all(lower<=initial) and np.all(initial<=upper)),"Invalid coupled state bounds")
                scales=np.array([scale.evaluate(values) for _,scale in res])
                require(bool(np.all(scales>0)),"Positive residual scales required")
                calls=0
                def residuals(x: _EDAAny) -> _EDAAny:
                    nonlocal calls
                    calls+=1
                    require(calls<=budget,"Coupled residual evaluation budget exhausted")
                    v={**values,**dict(zip(key,map(float,x)))}
                    return np.array([expr.evaluate(v) for expr,_ in res])/scales
                opt=least_squares(residuals,initial,bounds=(lower,upper),max_nfev=budget,
                                  ftol=tol,xtol=tol,gtol=tol,x_scale="jac")
                require(opt.success and bool(np.all(np.isfinite(opt.x))) and
                        float(np.max(np.abs(residuals(opt.x))))<=tol,"Coupled system residual acceptance failed")
                values.update(zip(key,map(float,opt.x)))
            else:
                residual,lo,hi=fn;lower,upper=lo.evaluate(values),hi.evaluate(values);tol,steps=controls
                require(lower<upper,"Invalid implicit bracket")
                def root(x: _EDAAny) -> _EDAAny:return residual.evaluate({**values,key:float(x)})
                a,b=root(lower),root(upper)
                require(a==0 or b==0 or (a<0<b) or (b<0<a),"Implicit root not bracketed")
                values[key]=float(brentq(root,lower,upper,xtol=tol,maxiter=steps))
        for expression,tolerance in self.conservation:
            require(abs(expression.evaluate(values))<=tolerance,"Equation deck conservation check failed")
        return {key:values[key] for key in self.outputs}
