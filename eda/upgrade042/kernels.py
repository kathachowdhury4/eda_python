"""Round-robin arbitration for bounded binary request traces."""
from typing import Any as _EDAAny
from bisect import bisect_left
from ..spec import require, result


def arbitrate(requests: '_EDAAny', initial: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(0 < len(requests) <= 10000, "request trace length")
    width = len(requests[0])
    require(1 <= width <= 128 and 0 <= initial < width, "arbiter dimensions")
    pointer = initial
    grants = []
    active_by_pattern = {}
    granted_cycles = 0
    for row in requests:
        require(len(row) == width, "request width changed")
        try:
            pattern = bytes(row)
        except (TypeError, ValueError):
            require(all(value in (0, 1) for value in row), "binary requests required")
            pattern = bytes(map(int, row))
        if pattern not in active_by_pattern:
            require(max(pattern) <= 1, "binary requests required")
            active_by_pattern[pattern] = [i for i, bit in enumerate(pattern) if bit]
        active = active_by_pattern[pattern]
        if not active:
            grants.append(-1)
            continue
        index = bisect_left(active, pointer)
        grant = active[index if index < len(active) else 0]
        grants.append(grant)
        granted_cycles += 1
        pointer = (grant + 1) % width
    return result(dict(grants=grants, granted_cycles=granted_cycles))
