"""Exhaustion of all planar lattices of determinant at most one at the witness design."""

from cylinder import F, R, ctx, symbolic, upper, need, ball

ctx.prec = 128


def coeff():
    x, A, c, a = map(F, ("0.3395", "0.298", "3.79488", "0.654"))
    y = 1 - 2 * x
    p, q, d = map(ball, (1 / (A * x) - c, 2 / (A * y) - c, 1 / (A * A * x * y)))
    C = {}
    for (i, j, u, v, w), k in symbolic():
        t = i, j // 2
        C[t] = (
            C.get(t, 0)
            + int(k)
            * (R.pi() * ball(a / x)) ** (2 * i)
            * (R.pi() * ball((1 / (2 * x) + 1 / y) / a)) ** j
            * p**u
            * q**v
            * d**w
        )

    return [[C.get((i, j), R(0)) for j in range(3)] for i in range(4)]


C = coeff()


def val(x, y):
    u = x * x
    v = y * y
    t = R(0)
    for a, b, c in C[::-1]:
        t = t * u + (c * v + b) * v + a
    return t


def forbidden(x, y, s):
    u = abs(x)
    v = abs(y)
    if u < s and v < s * (1 + b / 4) - b * u * u / s:
        return True
    if u > 6 or v > 2:
        return False
    return val(x, y) < 0


b = R(157) / 1000


def run(side):
    stack = [[(0.9921875, 1.0), (0.0, 1.0), (0.0, 1.0), (0.0, 1.0)]]
    cnt = 0
    while stack:
        box = stack.pop()
        s, l, t, r = [R((lo + hi) / 2, (hi - lo) / 2) for lo, hi in box]
        D = s * s + (1 - s * s) * l
        if side:
            x, y = s, s * t * (1 - 3 * b / 4)
            z, w = r * s, D / s + r * y
        else:
            x, y = s * t, s * (1 + b / 4 - b * t * t)
            z, w = r * x - D / y, r * y
        cnt += 1
        if val(x, y) < 0:
            continue
        if any(
            forbidden(z + i * x, w + i * y, s)
            for i in [0, -1, 1, -2, 2, -3, 3, -4, 4, -5]
        ):
            continue
        if any(
            forbidden(2 * z + i * x, 2 * w + i * y, s)
            for i in [1, -1, -3, 3, -5, 5, -7, 7, -9]
        ):
            continue
        if not side and any(
            forbidden(j * z + i * x, j * w + i * y, s)
            for j in [3, 4, 5]
            for i in [1 - j, -1 - j, 2 - j, -2 - j, 3 - j, 4 - j]
        ):
            continue
        j = max(range(4), key=lambda i: (box[i][1] - box[i][0]) * [2, 0.01, 1, 1][i])
        lo, hi = box[j]
        m = (lo + hi) / 2
        need(hi - lo >= 1.0e-9)
        for part in [(lo, m), (m, hi)]:
            new = list(box)
            new[j] = part
            stack.append(new)
    print("covered", side, cnt)


if __name__ == "__main__":
    print(
        "smallest scale",
        upper(
            symbolic(),
            F(".3395"),
            F(".298"),
            F(".654"),
            F("3.79488"),
            F(".157"),
            F(127, 128),
        ),
    )
    for side in [True, False]:
        run(side)
