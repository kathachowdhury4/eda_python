"""Coherent array-factor solver with exact root-of-unity nulls."""
from typing import Any as _EDAAny
import math
from fractions import Fraction
import numpy as np
from mpmath import mp
from ..spec import require,positive,result

def farfield(weights: '_EDAAny',spacing: '_EDAAny',wavelength: '_EDAAny',angle_deg: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(spacing=spacing,wavelength=wavelength);require(1<=len(weights)<=10000 and any(w!=0 for w in weights),'Array weights')
    angle=Fraction(angle_deg)%360;cosines={0:Fraction(1),60:Fraction(1,2),90:Fraction(0),120:Fraction(-1,2),180:Fraction(-1),240:Fraction(-1,2),270:Fraction(0),300:Fraction(1,2)}
    turns=(Fraction(spacing)/Fraction(wavelength)*cosines[angle])%1 if angle in cosines else None
    if turns is not None and turns.denominator in (1,2,3,4,6):
        q=turns.denominator;n=turns.numerator;groups=[Fraction(0) for _ in range(q)]
        for i,w in enumerate(weights):groups[i*n%q]+=Fraction(w)
        norm=sum(abs(Fraction(w)) for w in weights)
        # Exact squared norm in Q(i) or Q(sqrt(-3)).
        if q==1:p=groups[0]**2
        elif q==2:p=(groups[0]-groups[1])**2
        elif q==3:p=(2*groups[0]-groups[1]-groups[2])**2/4+3*(groups[1]-groups[2])**2/4
        elif q==4:p=(groups[0]-groups[2])**2+(groups[1]-groups[3])**2
        else:p=(2*(groups[0]-groups[3])+groups[1]-groups[2]-groups[4]+groups[5])**2/4+3*(groups[1]+groups[2]-groups[4]-groups[5])**2/4
        return result(dict(normalized_power=float(p/(norm*norm))),array_certificate=dict(method='exact_rational_root_of_unity',root_order=q,exact_null=p==0))
    scope=max(0,int(math.log10(spacing))-int(math.log10(wavelength)));precision=max(100,scope+100);scale=max(map(abs,weights));a=np.asarray(weights,dtype=np.longdouble)/np.longdouble(scale)
    with mp.workdps(precision):
        if turns is not None:phase=2*mp.pi*mp.mpf(turns.numerator)/turns.denominator
        else:phase=mp.fmod(2*mp.pi*mp.mpf(spacing)/wavelength*mp.cos(mp.mpf(angle.numerator)/angle.denominator*mp.pi/180),2*mp.pi)
        # Keep the high-precision phase in extended precision for normal cases.
        ph=np.longdouble(str(phase));theta=np.remainder(np.arange(len(a),dtype=np.longdouble)*ph,2*np.longdouble(str(mp.pi)))
        real=math.fsum(float(v) for v in a*np.cos(theta));imag=math.fsum(float(v) for v in a*np.sin(theta));nm=math.fsum(float(abs(v)) for v in a);power=(math.hypot(real,imag)/nm)**2
    if power<1e-14:
        # Adaptive arbitrary precision when cancellation threatens the result.
        # 400 decimal digits cover the allowed 1e±150 dynamic range.
        with mp.workdps(max(400,scope+400)):
            if turns is not None:phase=2*mp.pi*mp.mpf(turns.numerator)/turns.denominator
            else:phase=2*mp.pi*mp.mpf(spacing)/wavelength*mp.cos(mp.mpf(angle.numerator)/angle.denominator*mp.pi/180)
            norm=mp.fsum(abs(mp.mpf(w)) for w in weights);s=mp.fsum(mp.mpf(w)*mp.exp(mp.j*phase*i) for i,w in enumerate(weights));power=float((abs(s)/norm)**2)
        method='adaptive_precision_cancellation'
    else:method='conditioned_compensated_sum'
    return result(dict(normalized_power=power),array_certificate=dict(method=method,exact_null=False))
