"""Use actual binary alternating tensors. Field model u^2=u+1."""

from itertools import combinations
from random import Random
from functools import reduce
from operator import xor


def times(a, b):
    return (a if b & 1 else 0) ^ (((a << 1) ^ (7 if a & 2 else 0)) if b & 2 else 0)


def triple(a, b, c):
    return times(times(a, b), c)


def coord(x, i):
    return (x >> (2 * i)) & 3


def conjugate(a):
    return times(a, a)


def twist(x, m):
    return sum(times(coord(x, i), 2) << (2 * i) for i in range(m))


def act(x, rows):
    return reduce(xor, (r for i, r in enumerate(rows) if x >> i & 1), 0)


def nullity(rows):
    z = list(rows)
    for p in range(len(z)):
        if not z[p]:
            continue
        lob = z[p] & -z[p]
        for j in range(p + 1, len(z)):
            if z[j] & lob:
                z[j] ^= z[p]
    return z.count(0)


def binary(m, pure, mixed):
    # determinant rows (coordinate i, coordinate j, coordinate k or its square)
    n = 2 * m
    a = [[0] * n for _ in range(n)]

    def value(x, y, z):
        val = 0
        for family, change in [(pure, lambda u: u), (mixed, conjugate)]:
            for (i, j, k), weight in family.items():
                for u, v, w in ((x, y, z), (y, z, x), (z, x, y)):
                    term = times(coord(u, i), coord(v, j)) ^ times(
                        coord(u, j), coord(v, i)
                    )
                    val ^= triple(term, change(coord(w, k)), weight)
        # Trace of a+b*u is b.
        return val >> 1

    for i, j, k in combinations(range(n), 3):
        if value(1 << i, 1 << j, 1 << k):
            for x, y, z in ((i, j, k), (j, k, i), (k, i, j)):
                a[x][y] |= 1 << z
                a[x][z] |= 1 << y
    return a


def radical(a, x):
    return [act(x, y) for y in a]


def hit(x, m, mixed):
    y = [0] * m
    for (i, j, k), c in mixed.items():
        r = times(c, conjugate(coord(x, k)))
        y[i] ^= times(r, coord(x, j))
        y[j] ^= times(r, coord(x, i))
    return not any(y)


def pf(rows):
    if not rows:
        return 1
    ans = 0
    for j in range(1, len(rows)):
        rest = [r for r in range(1, len(rows)) if r != j]
        ans ^= times(rows[0][j], pf([[rows[r][s] for s in rest] for r in rest]))
    return ans


def detect(x, m, pure):
    h = [[0] * m for _ in range(m)]
    for (i, j, k), v in pure.items():
        for a, b, c in ((i, j, k), (j, k, i), (k, i, j)):
            h[b][c] ^= times(v, coord(x, a))
            h[c][b] = h[b][c]
    skip = next(j for j in range(m) if coord(x, j))
    return (
        pf(
            [
                [v for k, v in enumerate(row) if k != skip]
                for j, row in enumerate(h)
                if j != skip
            ]
        )
        == 0
    )


def check():
    rng = Random(271)
    tests = pfchecks = comparisons = 0
    for m in (3, 4, 5, 6):
        pure = {c: rng.randrange(4) for c in combinations(range(m), 3)}
        forms = [
            ({}, 64),
            ({(0, 1, 2): 1}, 19),
            ({(1, 2, 2): 1, (0, 2, 1): 1, (0, 1, 0): 1}, 22),
        ]
        for _ in range(2):
            forms.append(
                (
                    {
                        (i, j, k): rng.randrange(4)
                        for i, j in combinations(range(m), 2)
                        for k in range(m)
                    },
                    None,
                )
            )
        for mixed, score in forms:
            a = binary(m, pure, mixed)
            b = binary(m, pure, {})
            successes = cost = 0
            q = 4**m
            for x in range(q):
                r = radical(a, x)
                assert act(x, r) == 0
                ok = act(twist(x, m), r) == 0
                assert ok == hit(x, m, mixed)
                comparisons += 1
                successes += ok
                if not x:
                    continue
                k = nullity(r)
                assert k >= 2 and k % 2 == 0
                cost += (1 << k) - 4
                if m == 5 and (not mixed or (score and x % 64 == 0)):
                    assert r == radical(b, x)
                    assert (k >= 6) == detect(x, m, pure)
                    pfchecks += 1
            if score:
                assert successes * 64 == score * q
                h = 0 if score == 64 else 3
                if m % 2 == 0:
                    assert cost >= 12 * (4 ** (m - h) - 1)
                elif m >= 5:
                    assert cost >= 60 * (4 ** ((m + 3) // 2 - h) - 1)
            else:
                assert successes * 64 <= 18 * q
            tests += 1
    print(
        tests,
        "forms;",
        comparisons,
        "binary contractions;",
        pfchecks,
        "Pfaffian comparisons",
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    check()
