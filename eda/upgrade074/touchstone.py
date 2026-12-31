"""Bounded Touchstone v1 full S matrix import/export."""
from typing import Any as _EDAAny
import math
import numpy as np
from .network import req,pos,metrics
def export(rows: '_EDAAny',z0: '_EDAAny') -> '_EDAAny':
    req(pos(z0) and rows,'Touchstone real reference')
    text=[f'# Hz S RI R {z0:.17g}']
    for row in rows:
        S=np.asarray(row['s_real'])+1j*np.asarray(row['s_imag'])
        vals=[row['frequency_hz']]
        for z in S.ravel(order='F' if len(S)==2 else 'C'):vals.extend([z.real,z.imag])
        text.append(' '.join(format(float(v),'.17g') for v in vals))
    return '\n'.join(text)+'\n'
def parse(text: '_EDAAny',nports: '_EDAAny') -> 'dict[str, _EDAAny]':
    req(type(text) is str and len(text)<=10_000_000 and type(nports) is int and 1<=nports<=16,'Touchstone input budget')
    opt=None;vals=[]
    for line in text.splitlines():
        line=line.split('!',1)[0].strip()
        if not line:continue
        if line.startswith('#'):
            req(opt is None and not vals,'Touchstone option placement');t=line[1:].lower().split()
            req(len(t)==5 and t[0] in ('hz','khz','mhz','ghz') and t[1]=='s' and t[2] in ('ri','ma','db') and t[3]=='r','Supported Touchstone options')
            try:z=float(t[4])
            except ValueError:raise ValueError('Reference impedance syntax')
            req(pos(z),'Positive Touchstone reference');opt=(t[0],t[2],z)
        else:
            req(opt is not None and not line.startswith('['),'Explicit v1 option line and data only')
            try:vals.extend(float(x) for x in line.split())
            except ValueError:raise ValueError('Invalid Touchstone number')
    width=1+2*nports*nports;req(opt is not None and len(vals)%width==0 and 1<=len(vals)//width<=2000 and np.isfinite(vals).all(),'Complete Touchstone records')
    unit,mode,z=opt;scale={'hz':1.,'khz':1e3,'mhz':1e6,'ghz':1e9}[unit];rows=[];last=0.
    for i in range(0,len(vals),width):
        f=vals[i]*scale;req(f>last,'Increasing positive Touchstone frequencies');last=f
        pairs=np.array(vals[i+1:i+width]).reshape(-1,2);a,b=pairs.T
        if mode=='ri':c=a+1j*b
        else:
            if mode=='ma':req(np.all(a>=0),'Nonnegative MA magnitude');m=a
            else:m=10**(a/20)
            c=m*np.exp(1j*np.pi*b/180)
        req(np.isfinite(c).all(),'Nonfinite scattering matrix')
        S=c.reshape((nports,nports),order='F' if nports==2 else 'C')
        rows.append({'frequency_hz':f,'s_real':S.real.tolist(),'s_imag':S.imag.tolist(),**metrics(S)})
    return {'reference_ohm':z,'nports':nports,'rows':rows,'scope':'Touchstone v1, full S matrix (two-port column-major, other sizes row-major), RI/MA/DB, common real reference; passivity reported not forced'}
