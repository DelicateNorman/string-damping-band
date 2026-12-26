"""Real and imaginary cubic resultant, signed Bernstein tests and planar lower bound."""

from fractions import Fraction as F
from math import comb
import json
from pathlib import Path
import sympy as s
from flint import arb as R, ctx
from check import ball, need, verify

ctx.prec = 240


def symbolic():
    p, q, d, h, j, w = s.symbols("p q d h j w")
    u = p * p + h - w * w
    a = q * u - 2 * p * w * (w + j) - 2 * d * p
    b = -u * (w + j) - 2 * p * q * w + 2 * d * w
    r = s.Poly(s.resultant(a, b, w), h, j, p, q, d)
    need(all(idx[1] % 2 == 0 for idx, _ in r.terms()))
    return r.terms()


def subdivision(row):
    left, right = [], []
    while row:
        left.append(row[0])
        right.append(row[-1])
        row = [(v + w) / 2 for v, w in zip(row, row[1:])]
    return left, right[::-1]


def certify(coef):
    # Power basis to tensor Bernstein basis on [0,1]^2.
    n = max(i for i, j in coef)
    m = max(j for i, j in coef)
    net = [
        [
            sum(
                c * comb(k, i) * comb(l, j) / comb(n, i) / comb(m, j)
                for (i, j), c in coef.items()
                if i <= k and j <= l
            )
            for k in range(n + 1)
        ]
        for l in range(m + 1)
    ]
    sg = 1 if net[0][0] > 0 else -1
    need(sg == -1)
    todo = [(net, 0)]
    cells = depth = 0
    while todo:
        a, h = todo.pop()
        if all(sg * t > 0 for row in a for t in row):
            cells += 1
            depth = max(h, depth)
            continue
        need(
            h < 80
            and all(sg * v > 0 for row in [a[0], a[-1]] for v in [row[0], row[-1]])
        )
        for half in zip(*(subdivision(row) for row in a)):
            todo.append((list(zip(*half)), h + 1))
    return (n, m), sg, cells, depth


def upper(terms, x, A, a, c, b, scale=F(1)):
    need(
        0 < scale
        and 0 < b < F(1, 5)
        and 0 < a
        and F(1, 5) <= x <= F(2, 5)
        and A > 0
        and c > 0
    )
    y = 1 - 2 * x
    p, q, d = map(ball, (1 / (A * x) - c, 2 / (A * y) - c, 1 / (A * A * x * y)))
    alpha = R.pi() * ball(scale * a / x)
    beta = R.pi() * ball(scale * (1 / (2 * x) + 1 / y) / a)
    B = ball(b)
    coef = {}
    for (i, j, u, v, w), k in terms:
        f = int(k) * alpha ** (2 * i) * beta**j * p**u * q**v * d**w
        for l in range(j + 1):
            key = i + l, j // 2
            coef[key] = coef.get(key, 0) + f * comb(j, l) * (-B) ** l * (1 + B / 4) ** (
                j - l
            )
    return certify(coef)


def lower(x, A, a, c):
    data = dict(
        lengths=list(map(str, (x, 1 - 2 * x, x))),
        scale=str(A),
        target=str(c),
        basis=[
            [str(a), str(a / 2 + 1 / (2 * a)), "0"],
            [str(-a), str(-a / 2 + 1 / (2 * a)), "0"],
            ["0", "0", "1"],
        ],
    )
    return verify(data, True)


def main():
    terms = symbolic()
    for row in json.loads(Path("caps.json").read_text()):
        x, A, a, lo, hi, b = map(F, row)
        print("cylinder", row[4], upper(terms, x, A, a, hi, b))
        print("planar", row[3], lower(x, A, a, lo))


if __name__ == "__main__":
    main()
