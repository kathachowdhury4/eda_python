"""Timing, power, arbitration and coherence implementations."""
from typing import Any as _EDAAny
import math
from scipy.special import log_ndtr
from ..spec import require, positive, nonnegative, result
from ..upgrade038.numeric import product


def priority(requests: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1 <= len(requests) <= 10000, "request trace")
    cache = {}
    grants = []
    for row in requests:
        require(isinstance(row, list) and 1 <= len(row) <= 128, "request width")
        try:
            pattern = bytes(row)
        except (ValueError, TypeError):
            require(all(x in (0, 1) for x in row), "binary requests")
            pattern = bytes(map(int, row))
        if pattern not in cache:
            require(max(pattern) <= 1, "binary requests")
            cache[pattern] = pattern.find(b'\x01')
        grants.append(cache[pattern])
    return result(dict(grants=grants))


def msi(events: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1 <= len(events) <= 10000, "trace length")
    states = ("II", "SI", "IS", "SS", "MI", "IM")
    # Columns: cache 0 read/write, cache 1 read/write.
    transition = (
        (1, 4, 2, 5), (1, 4, 3, 5), (3, 4, 2, 5),
        (3, 4, 3, 5), (4, 4, 3, 5), (3, 4, 5, 5),
    )
    invalidation = (
        (0,0,0,0), (0,0,0,1), (0,1,0,0),
        (0,1,0,1), (0,0,0,1), (0,1,0,0),
    )
    state = invalid = 0
    trace = []
    for cache, op in events:
        require(cache in (0, 1) and op in ("R", "W"), "event")
        event = int(cache) * 2 + (op == "W")
        invalid += invalidation[state][event]
        state = transition[state][event]
        trace.append(states[state])
    return result(dict(invalidations=invalid, final_state=states[state]), trace=trace)


def recovery(release: '_EDAAny',previous_clock: '_EDAAny',next_clock: '_EDAAny',recovery: '_EDAAny',removal: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(recovery=recovery,removal=removal)
    require(previous_clock<=release<=next_clock and previous_clock<next_clock,"edge order")
    return result(dict(recovery_slack=math.fsum([next_clock,-release,-recovery]),removal_slack=math.fsum([release,-previous_clock,-removal])))


def leakage(i0: '_EDAAny',vgs: '_EDAAny',vth: '_EDAAny',slope_v: '_EDAAny',vdd: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(slope_v=slope_v);nonnegative(i0=i0,vdd=vdd)
    x=(vgs-vth)/slope_v;require(x<=50,"subthreshold range")
    power=math.exp(math.log(vdd)+math.log(i0)+x) if vdd and i0 else 0.
    return result(dict(power_w=power))


def toggle(bits: '_EDAAny',c: '_EDAAny',v: '_EDAAny',f: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(len(bits)>=2 and all(b in (0,1) for b in bits),"binary trace")
    nonnegative(c=c,v=v,f=f)
    rising=sum(a==0 and b==1 for a,b in zip(bits,bits[1:]))
    return result(dict(power_w=product([rising,c,v,v,f],[len(bits)-1])))


def activity(bits: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(len(bits)>=2 and all(b in (0,1) for b in bits),"binary trace")
    # Count a binary transition in packed bytes with C-level substring scans.
    b=bytes(map(int,bits));n=len(b)-1
    up=b.count(b'\x00\x01');down=b.count(b'\x01\x00')
    return result(dict(rising_activity=up/n,toggle_fraction=(up+down)/n))


def elmore(resistances: '_EDAAny',capacitances: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(len(resistances)==len(capacitances)>0,"ladder size")
    require(min(resistances)>=0 and min(capacitances)>=0,"nonnegative RC")
    total=0.;terms=[]
    for r,c in zip(reversed(resistances),reversed(capacitances)):
        total+=c
        terms.append(r*total)
    return result(dict(delay_s=math.fsum(terms)))


def eye(high: '_EDAAny',low: '_EDAAny',sigma: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(sigma=sigma);require(high>low,"eye levels")
    gap=high-low
    return result(dict(ber=math.exp(float(log_ndtr(-gap/(2*sigma)))),six_sigma_opening=math.fsum([high,-low,-6*sigma])))
