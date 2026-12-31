"""Second-order charge-conservative BDF2 MNA for uniform time steps."""
from __future__ import annotations
from typing import Any
import numpy as np
from eda.spec import require
from eda.upgrade070.mna import Circuit
from eda.observability import instrument

@instrument("upgrade096.circuit.bdf2")
def bdf2(spec: dict[str, Any], duration_s: float, steps: int) -> dict[str, Any]:
    require(type(steps) is int and 2 <= steps <= 20000 and np.isfinite(duration_s) and duration_s > 0, "BDF2 time controls")
    circuit = Circuit(spec)
    dt = duration_s / steps
    for element in circuit.elements:
        for time, _ in element.get("waveform", []):
            if 0 < time < duration_s:
                require(abs(time/dt-round(time/dt)) < 1e-8, "Source breakpoint must align to BDF2 grid")
    x, q, _ = circuit.dc(time=0.)
    rows = [{"time_s": 0., **circuit.display(x)}]
    older_x, older_q = x.copy(), q.copy()
    worst = 0.
    for step in range(1, steps+1):
        time = step*dt
        if step == 1:
            prior, h = (x, q), dt
        else:
            prior, h = ((4*x-older_x)/3, (4*q-older_q)/3), 2*dt/3
        new_x, new_q, _, history, residual = circuit.newton(x, circuit.z(time), prior, h)
        worst = max(worst, float(np.max(abs(residual))))
        rows.append({"time_s": time, **circuit.display(new_x), "newton_iterations": len(history)})
        older_x, older_q, x, q = x, q, new_x, new_q
    return {"status": "PASS", "method": "BDF2 with backward Euler startup", "rows": rows,
            "max_absolute_kcl_residual": worst, "steps": steps}

@instrument("upgrade096.circuit.backward_euler")
def backward_euler(spec: dict[str,Any],duration_s: float,steps: int) -> dict[str,Any]:
    require(type(steps) is int and 2<=steps<=20000 and np.isfinite(duration_s) and duration_s>0,"Backward Euler controls")
    solver=Circuit(spec)
    return solver.transient(duration_s,duration_s/steps,adaptive=False,max_steps=steps+2)
