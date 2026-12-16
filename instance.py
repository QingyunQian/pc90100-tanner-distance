"""PC-90100. Reconstruct the graph, matrices and logical quotient over F2."""
from itertools import product
from pathlib import Path


HA = [1, 2, 4, 8, 14, 13, 11, 7]
GA = [14, 13, 11, 7, 1, 2, 4, 8]
GB = [3, 6, 7, 5, 1, 2, 4]
HB = [1, 2, 4, 8, 13, 7, 14]
A = [0, 0, 1, 1, 3, 4, 5, 9]
B = [0, 0, 1, 1, 3, 3, 4]
P = [0, 1, 2, 4, 5, 6, 3]


def mul(x, y):
    b, a = divmod(x, 3)
    d, c = divmod(y, 3)
    return 3*((b+d) % 4) + (a+(-1)**b*c) % 3


def inv(x):
    return next(j for j in range(12) if mul(x, j) == 0)


def tensor(a, b, k):
    return sum(b << (k*i) for i in range(4) if a >> i & 1)


def graph():
    hx, hz = [], []
    for i, j, g in product(range(8), range(7), range(12)):
        l, r = mul(inv(A[i]),g), mul(g,B[j])
        hx.append((g,mul(l,B[j]),tensor(HA[i],GB[j],3),tensor(HA[i],GB[P[j]],3)))
        hz.append((r,l,tensor(GA[i],HB[P[j]],4),tensor(GA[i],HB[j],4)))
    return hx, hz


def rows(edges, b):
    h = [0]*(24*b)
    for q, (u, v, a, c) in enumerate(edges):
        for j in range(b):
            if a >> j & 1:
                h[b*u+j] |= 1 << q
            if c >> j & 1:
                h[b*(12+v)+j] |= 1 << q
    return h


def rref(matrix):
    a = list(matrix)
    pivots = []
    for j in range(672):
        i = len(pivots)
        k = next((k for k in range(i, len(a)) if (a[k] >> j) & 1), None)
        if k is None:
            continue
        a[i], a[k] = a[k], a[i]
        for k in range(len(a)):
            if k != i and (a[k] >> j) & 1:
                a[k] ^= a[i]
        pivots.append(j)
    return dict(zip(pivots, a))


def detectors(stabs, checks):
    a, span = rref(stabs), rref(checks)
    extra = []
    for j in range(672):
        if j in a:
            continue
        v = (1 << j) | sum(((r >> j) & 1) << i for i, r in a.items())
        for i in sorted(span):
            if (v >> i) & 1:
                v ^= span[i]
        if v:
            extra.append(v)
            span[(v & -v).bit_length()-1] = v
    assert len(extra) == 4 and len(rref(checks + extra)) == 672-len(a)
    assert all((s & v).bit_count() % 2 == 0 for s in stabs for v in checks+extra)
    return extra


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    gx, gz = graph()
    hx, hz = rows(gx,12), rows(gz,16)
    print("rank HX HZ", len(rref(hx)), len(rref(hz)))
    print("row weights", sorted({x.bit_count() for x in hx+hz}))
    assert len(rref(hx))+len(rref(hz)) == 668
    with open("graph.txt", "w", encoding="ascii") as f:
        for edges, stabs, checks in [(gz,hx,hz),(gx,hz,hx)]:
            extra = detectors(stabs,checks)
            for q,e in enumerate(edges):
                tag = sum(((v >> q) & 1) << k for k,v in enumerate(extra))
                print(*e,tag,file=f)


if __name__ == "__main__":
    main()
