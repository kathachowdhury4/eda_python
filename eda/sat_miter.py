"""CNF Tseitin miter for binary combinational JSON netlists.

No HDL parser, sequential equivalence or X/Z semantics. SymPy DPLL backend;
existing 12-input/256-gate validation bounds are retained. SAT witnesses are
replayed by the original evaluator before being returned.
"""
from typing import Any as _EDAAny
from sympy import Symbol, And, Or, Not, Xor, Equivalent, to_cnf
from sympy.logic.inference import satisfiable
from .digital import order, eval_net
from .spec import require, result
from .errors import NumericalError
from .observability import instrument


@instrument("sat_miter")
def sat_miter(left: '_EDAAny', right: '_EDAAny') -> 'dict[str, _EDAAny]':
    lseq, rseq = order(left), order(right)
    require(set(left['inputs']) == set(right['inputs']) and
            set(left['outputs']) == set(right['outputs']) and
            len(set(left['outputs'])) == len(left['outputs']) and
            len(set(right['outputs'])) == len(right['outputs']), "Matching unique I/O ports required")
    inputs = {name: Symbol('input_' + str(i)) for i, name in enumerate(left['inputs'])}
    clauses = []
    counter = 0

    def fresh() -> '_EDAAny':
        nonlocal counter
        counter += 1
        return Symbol('aux_' + str(counter))

    def constraint(symbol: '_EDAAny', expr: '_EDAAny') -> None:
        clauses.append(to_cnf(Equivalent(symbol, expr), simplify=False))

    def encode(sequence: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
        nets = dict(inputs)
        for gate in sequence:
            args = [nets[a] for a in gate['args']]
            op = gate['op']
            symbol = fresh()
            if op in ('NOT', 'BUF'):
                constraint(symbol, Not(args[0]) if op == 'NOT' else args[0])
            else:
                # Binary decomposition prevents exponential XOR CNF expansion.
                base = {'AND': And, 'NAND': And, 'OR': Or, 'NOR': Or, 'XOR': Xor}[op]
                acc = args[0]
                for i, item in enumerate(args[1:]):
                    last = i == len(args) - 2
                    dest = symbol if last else fresh()
                    expr = base(acc, item)
                    if last and op in ('NAND', 'NOR'):
                        expr = Not(expr)
                    constraint(dest, expr)
                    acc = dest
            nets[gate['id']] = symbol
        return nets

    a, b = encode(lseq), encode(rseq)
    differences = []
    for output in left['outputs']:
        bit = fresh()
        constraint(bit, Xor(a[output], b[output]))
        differences.append(bit)
    clauses.append(Or(*differences))
    cnf = And(*clauses)
    solution = satisfiable(cnf, algorithm='dpll2')
    if solution is False:
        return result(dict(equivalent=True, auxiliary_variables=counter),
                      status='unsat_miter', counterexample=None)
    values = {name: int(bool(solution.get(symbol, False))) for name, symbol in inputs.items()}
    actual_left = eval_net(left, values, sequence=lseq)
    actual_right = eval_net(right, values, sequence=rseq)
    if actual_left == actual_right:
        raise NumericalError('SAT witness failed independent simulation')
    return result(dict(equivalent=False, auxiliary_variables=counter), status='sat_miter',
                  counterexample=dict(inputs=values, left=actual_left, right=actual_right))
