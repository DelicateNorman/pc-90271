"""Finite inputs and stress tests; the proof itself is analytic."""

from collections import Counter
from itertools import product

K = range(4)


def mul(a, b):
    return 1 + ((a + b - 2) % 3) if a and b else 0


def sq(a):
    return mul(a, a)


def candidates(row):
    a, b, c, d, e, f = row
    return {
        (s, t)
        for s, t in product(K, repeat=2)
        if not (mul(t ^ a, sq(s)) ^ mul(b, sq(t)) ^ c)
        and not (mul(s ^ d, sq(s)) ^ mul(e, sq(t)) ^ f)
    }


def slices():
    classes = Counter()
    for row in product(K, repeat=6):
        a, b, c, d, e, f = row
        count = len(candidates(row))
        sig = (bool(e), bool(b), bool(d))
        classes[sig] = max(count, classes[sig])
        if not e and not b and (c or f):
            assert count < 4 + int(bool(d))
        if not e and b and not d:
            if f != 1:
                assert count <= 1
            else:
                assert count == (2 if (c ^ mul(b, sq(a))) else 6)
    for e, b, d in classes:
        assert classes[e, b, d] == (
            4 - int(b != d) if e else (3 if d else 6) if b else 4 + int(d)
        )
    print("4096 planar systems; branch maxima", dict(classes))
    assert len(candidates((0, 1, 0, 0, 0, 1))) == 6  # fails a discarded cap of five


def evaluate(x, y):
    return mul(x[0], y[0]) ^ mul(x[1], y[1]) ^ mul(x[2], y[2])


def planes():
    vectors = list(product(K, repeat=3))
    points = [v for v in vectors if next((z for z in v if z), 0) == 1]

    def mask(row, i):
        z = 0
        for j, v in enumerate(points):
            a = evaluate(row, [mul(u, u) for u in v])
            for s in K:
                if mul(v[i], s) == a:
                    z |= 1 << (j * 4 + s)
        return z

    R = [[mask(r, i) for r in vectors] for i in range(3)]
    keep = sum(1 << (4 * j) for j in range(21))

    def score(q):
        return ((q | q >> 1 | q >> 2 | q >> 3) & keep).bit_count()

    hist = Counter(1 + 3 * score(a & b & c) for a, b, c in product(*R))
    print(sorted(hist.items()))
    assert hist == {
        1: 51840,
        4: 129780,
        7: 45360,
        10: 22680,
        13: 10080,
        16: 315,
        19: 1008,
        22: 1080,
        64: 1,
    }
    # Test the two mixed models, including the counterexample to a cap of 19.
    for rows, want in [
        (((0, 0, 0), (0, 0, 0), (0, 0, 1)), 19),
        (((0, 0, 1), (0, 1, 0), (1, 0, 0)), 22),
    ]:
        a, b, c = [r[vectors.index(v)] for r, v in zip(R, rows)]
        assert 1 + 3 * score(a & b & c) == want
        for s, t, z in vectors:
            h = [evaluate(v, [sq(s), sq(t), sq(z)]) for v in rows]
            hit = (
                mul(s, h[1]) == mul(t, h[0])
                and mul(t, h[2]) == mul(z, h[1])
                and mul(s, h[2]) == mul(z, h[0])
            )
            if want == 22:
                pred = not (
                    (mul(t, sq(s)) ^ mul(z, sq(t))) or (mul(s, sq(s)) ^ mul(z, sq(z)))
                )
            else:
                pred = not z or not (s or t)
            assert hit == pred


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    slices()
    planes()
