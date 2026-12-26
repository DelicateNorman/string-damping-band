"""Two mandatory lattice tests for a single symmetric convex subset of {g <= c}."""

import json
from copy import deepcopy
from itertools import product
from math import ceil
from pathlib import Path
import sys
from flint import acb_poly, acb, arb, ctx
from check import rational, ball, need, parameters, stable


def point(basis, i, j):
    return tuple(i * a + j * b for a, b in zip(*basis))


def parse(row):
    need(type(row) is dict and set(row) == {"generators", "exceptions"})
    G = row["generators"]
    need(type(G) is list and len(G) == 2)
    need(all(type(x) is list and len(x) == 2 for x in G))
    B = [tuple(map(rational, g)) for g in G]
    (a, b), (c, d) = B
    area = abs(a * d - b * c)
    need(0 < area < 1)
    E = row["exceptions"]
    need(type(E) is list and 1 <= len(E) <= 32)
    seen = set()
    vectors = []
    for ij in E:
        need(type(ij) is list and len(ij) == 2 and all(type(v) is int for v in ij))
        i, j = ij
        need((i, j) != (0, 0))
        key = max((i, j), (-i, -j))
        need(key not in seen)
        seen.add(key)
        vectors.append(point(B, i, j))
    return B, area, seen, vectors


def check_exception(L, A, r, u, v):
    # Independently isolate the roots of the scalar cubic of Section 3.
    p, q, w = [
        acb_poly([acb(0, arb.pi() * ball(b)), ball(l)])
        for l, b in zip(L, [u, -u - v, v])
    ]
    a = ball(A)
    poly = p + q + w + a * (p * q + q * w + 2 * p * w) + a * a * p * q * w
    roots = poly.roots(1.0e-30, maxprec=800)
    need(len(roots) == 3 and any(-z.real < ball(r) for z in roots))


def integers(n):
    yield 0
    for i in range(1, n):
        yield i
        yield -i


def verify(data):
    need(type(data) is dict and set(data) == {"lengths", "scale", "target", "lattices"})
    copy = dict(data)
    rows = copy.pop("lattices")
    need(type(rows) is list and len(rows) == 2)
    copy["basis"] = None  # parameters reads only lengths, scale and target
    L, A, r, D, E, p, T = parameters(copy)
    d, e, t = list(map(ball, D)), list(map(ball, E)), ball(r)

    def exterior(u, v):
        h = [a / b for a, b in zip([u, -u - v, v], L)]
        if 3 * (max(h) - min(h)) >= 2 * T:
            return 0
        stable(d, e, [arb.pi() * ball(a) for a in h], t)
        return 1

    A1, A2 = map(parse, rows)
    for data1 in (A1, A2):
        for u, v in data1[3]:
            check_exception(L, A, r, u, v)
    pairs = 0
    for (u, v), (w, z) in product(A1[3], A2[3]):
        exterior((w - u) / 2, (z - v) / 2)
        pairs += 1

    counts = []
    U, V = 2 * T * L[0] / 3, 2 * T * L[2] / 3
    for basis, area, skip, vectors in (A1, A2):
        (a, b), (c, d0) = basis
        n = ceil((abs(d0) * U + abs(c) * V) / area)
        m = ceil((abs(b) * U + abs(a) * V) / area)
        need(n * m <= 1000000)
        count = 0
        for i in range(n):
            for j in integers(m):
                if (i == 0 and j <= 0) or (i, j) in skip:
                    continue
                count += exterior(*point(basis, i, j))
        counts.append(count)
    return T, counts, pairs, max(A1[1], A2[1])


def controls(ref):
    bad = [
        dict(ref, target="3.84"),
        dict(ref, target=True),
        dict(ref, scale="0"),
        dict(ref, lengths=["0.3395", "0.322", "0.3395"]),
    ]
    for i, field, value in [
        (0, "generators", [["1", "0"], ["0", "1"]]),
        (0, "exceptions", [[True, 0]]),
        (0, "exceptions", [[1, 0], [-1, 0]]),
        (1, "exceptions", [[2, 1], [3, 1], [3, -1], [-4, 1]]),
        (1, "exceptions", [[2, 1], [3, 1], [-4, 1]]),
        (1, "exceptions", [[2, 1], [3, 1], [-3, 1], [-4, 1], [1, 0]]),
    ]:
        z = deepcopy(ref)
        z["lattices"][i][field] = value
        bad.append(z)
    for z in bad:
        try:
            verify(z)
        except ValueError:
            continue
        raise ArithmeticError("faulty obstruction passed")
    print(len(bad), "obstruction controls rejected")


if __name__ == "__main__":
    ctx.prec = 200
    file = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("obstruction.json")
    trial = json.loads(file.read_text())
    T, N, pairs, upper = verify(trial)
    print("obstruction level", trial["target"], "tail T", T, "exterior cubics", N)
    print("excluded midpoints", pairs, "critical determinant at most", upper)
    if len(sys.argv) == 1:
        controls(trial)
