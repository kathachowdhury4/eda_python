"""Typed audit tools; provenance and external signoff are distinct."""
from typing import Any as _EDAAny
import ast,math,hashlib
import numpy as np
from ..spec import require
def dimensions(equation: '_EDAAny',variables: '_EDAAny',target: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    """SI exponent vectors [kg,m,s,A,K,mol,cd], arithmetic AST."""
    def walk(n: '_EDAAny') -> '_EDAAny':
        if isinstance(n,ast.Constant) and isinstance(n.value,(int,float)):return np.zeros(7)
        if isinstance(n,ast.Name) and n.id in variables:
            a=np.asarray(variables[n.id],float);require(a.shape==(7,) and np.isfinite(a).all(),"Dimension");return a
        if isinstance(n,ast.UnaryOp) and isinstance(n.op,(ast.USub,ast.UAdd)):return walk(n.operand)
        if isinstance(n,ast.BinOp):
            a=walk(n.left)
            if isinstance(n.op,ast.Pow):
                require(isinstance(n.right,ast.Constant) and isinstance(n.right.value,(int,float)),"Constant exponent");return a*n.right.value
            b=walk(n.right)
            if isinstance(n.op,(ast.Add,ast.Sub)):require(np.allclose(a,b,atol=0,rtol=0),"Incompatible addition");return a
            if isinstance(n.op,ast.Mult):return a+b
            if isinstance(n.op,ast.Div):return a-b
        raise ValueError("Unsupported dimension expression")
    require(len(equation)<=1000,"Equation budget");a=walk(ast.parse(equation,mode='eval').body);t=np.asarray(target,float);require(t.shape==(7,),"Target dimension")
    return dict(dimension=a,matches=bool(np.array_equal(a,t)))
def boundary_audit(nodes: '_EDAAny',tets: '_EDAAny',boundary: '_EDAAny',initial: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    from ..upgrade086.fem import Tetra
    m=Tetra(nodes,tets);v=np.asarray(initial,float);require(v.shape==(m.n,) and np.isfinite(v).all(),"Initial state")
    used={};conflicts=[]
    for b in boundary:
        require(b['kind'] in ('dirichlet','neumann') and len(b['nodes'])>0,"Boundary kind")
        for i in b['nodes']:
            require(i in m.bn,"Boundary node not on mesh")
            if i in used and used[i]!=b['kind']:conflicts.append(i)
            used[i]=b['kind']
    return dict(unassigned=sorted(set(m.bn)-set(used)),conflicts=sorted(set(conflicts)),initial_finite=True,complete=set(used)==set(m.bn) and not conflicts)
def corner_audit(required: '_EDAAny',observations: '_EDAAny',limit: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(len(required)>0 and len(set(required))==len(required) and limit>0,"Corner coverage")
    o={r['id']:r for r in observations};require(len(o)==len(observations),"Duplicate corner")
    bad=[]
    for k in required:
        if k not in o:continue
        r=o[k];a,b,u=r['actual'],r['reference'],r['uncertainty'];require(u>=0 and all(math.isfinite(x) for x in [a,b,u]),"Corner data")
        if abs(a-b)+u>limit:bad.append(k)
    return dict(missing=sorted(set(required)-set(o)),outside=bad,passes=not bad and set(required)<=set(o))
def photonic_connectivity(shapes: '_EDAAny',layer: '_EDAAny') -> 'list[_EDAAny]':
    """Manhattan GDS-extracted polygons connectivity (geometric only)."""
    from ..upgrade083.layout import rects
    s=[x for x in shapes if x['layer']==layer];require(len(s)<=3000 and len({x['id'] for x in s})==len(s),"Geometry count")
    b=[rects(x['polygon']) for x in s];parents=list(range(len(s)))
    def root(a: '_EDAAny') -> '_EDAAny':
        while parents[a]!=a:parents[a]=parents[parents[a]];a=parents[a]
        return a
    def touch(a: '_EDAAny',b: '_EDAAny') -> '_EDAAny':return min(a[1],b[1])>=max(a[0],b[0]) and min(a[3],b[3])>=max(a[2],b[2])
    for i in range(len(s)):
        for j in range(i):
            if any(touch(a,c) for a in b[i] for c in b[j]):parents[root(i)]=root(j)
    groups={}
    for i,x in enumerate(s):groups.setdefault(root(i),[]).append(x['id'])
    return list(groups.values())
def odb_features(text: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    """Restricted ODB++ line-feature interchange; no directory/job semantics."""
    require(len(text)<=2000000,"Feature data")
    result=[]
    for line in text.splitlines():
        line=line.strip()
        if not line or line.startswith('#'):continue
        a=line.split()
        # L xs ys xe ye symbol polarity dcode
        require(len(a)==8 and a[0]=='L' and a[6] in ('P','N'),"Supported feature record L only")
        xy=[float(x) for x in a[1:5]];require(all(math.isfinite(x) for x in xy),"Coordinates")
        result.append(dict(xy=xy,symbol=int(a[5]),polarity=a[6],dcode=int(a[7])))
    return dict(features=result,canonical=''.join('L '+' '.join(format(x,'.15g') for x in r['xy'])+' '+str(r['symbol'])+' '+r['polarity']+' '+str(r['dcode'])+'\n' for r in result))
