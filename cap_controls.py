"""Test mistaken upper and lower levels, scale and curvature errors."""

import json
from pathlib import Path
from cylinder import F, upper, lower, symbolic, certify, need, R


def reject(fn, *args):
    try:
        fn(*args)
    except ValueError:
        return
    raise ArithmeticError("invalid test was accepted")


terms = symbolic()
rows = json.loads(Path("caps.json").read_text())
need(len(rows) == 2)
for row in rows:
    x, A, a, lo, hi, b = map(F, row)
    reject(upper, terms, x, A, a, lo, b)
    reject(upper, terms, x, A, a, hi, F(1, 4))
    reject(upper, terms, x, A, a, hi, b, F("1.005"))
    reject(lower, x, A, a, hi)
reject(certify, {(0, 0): R(1)})
reject(certify, {(0, 0): R(-1), (1, 1): R(1)})
print("10 cylinder controls rejected")
