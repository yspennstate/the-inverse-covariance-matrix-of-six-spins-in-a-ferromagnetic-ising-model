"""Exact check of the polynomial inequalities used for six observed spins.

Variables: X_e = exp(2(K_e-H)) for the six pairs e of four pins, d = exp(2H).
A = adj(M)/16 with M = sum_s w_s s s^T over the eight sign rows with s_0 = 1 and
w_s = d^(number of opposite pairs + [s_0 s_1 s_2 s_3 = 1]) * prod X_e over opposite pairs.
After X_e = 1 + x_e and d = 1 + h every coefficient listed below must be nonnegative.
Integer arithmetic only (numpy int64, with an overflow bound checked).
"""
from fractions import Fraction
from itertools import combinations, product
from math import comb
import random
import numpy as np

PAIRS = list(combinations(range(4), 2))
IDX = {p: k for k, p in enumerate(PAIRS)}
IDX.update({(j, i): k for (i, j), k in list(IDX.items())})
ROWS = [(1,) + t for t in product((1, -1), repeat=3)]


def weight(s):
    e = [int(s[i] != s[j]) for i, j in PAIRS]
    return tuple(e) + (sum(e) + int(s[0] * s[1] * s[2] * s[3] == 1),)


def add(P, Q, c=1):
    R = dict(P)
    for k, v in Q.items():
        R[k] = R.get(k, 0) + c * v
    return {k: v for k, v in R.items() if v}


def mul(P, Q):
    R = {}
    for a, u in P.items():
        for b, v in Q.items():
            k = tuple(map(sum, zip(a, b)))
            R[k] = R.get(k, 0) + u * v
    return {k: v for k, v in R.items() if v}


def det3(m):
    (a, b, c), (d, e, f), (g, h, i) = m
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


def adjugate():
    A = [[{} for _ in range(4)] for _ in range(4)]
    for L in combinations(ROWS, 3):
        n = []
        for i in range(4):
            m = det3([[s[c] for c in range(4) if c != i] for s in L])
            assert m % 4 == 0
            n.append((-1) ** i * m // 4)
        mono = tuple(map(sum, zip(*(weight(s) for s in L))))
        for i, j in product(range(4), repeat=2):
            if n[i] * n[j]:
                A[i][j] = add(A[i][j], {mono: n[i] * n[j]})
    return A


def y(i, j, c):
    """(d X_ij)^c + sign handled by the caller."""
    k = [0] * 7
    k[IDX[i, j]] = k[6] = c
    return tuple(k)


ONE = {(0,) * 7: 1}


def plus(i, j, c=2):
    return {y(i, j, c): 1, (0,) * 7: 1}


def minus(i, j, c=2):
    return {y(i, j, c): 1, (0,) * 7: -1}


def ray(i, c=2):
    """Cleared vector  -e_i + sum_j coth(c K_ij) e_j."""
    others = [j for j in range(4) if j != i]
    V = [None] * 4
    q = ONE
    for j in others:
        q = mul(q, minus(i, j, c))
    V[i] = {k: -v for k, v in q.items()}
    for j in others:
        q = plus(i, j, c)
        for l in others:
            if l != j:
                q = mul(q, minus(i, l, c))
        V[j] = q
    return V


def unit(i):
    return [ONE if j == i else {} for j in range(4)]


def pair(u, A, v):
    out = {}
    for i, j in product(range(4), repeat=2):
        if u[i] and v[j]:
            out = add(out, mul(mul(u[i], v[j]), A[i][j]))
    return out


def shift(P):
    dims = [max(k[a] for k in P) + 1 for a in range(7)]
    T = np.zeros(dims, dtype=np.int64)
    for k, v in P.items():
        T[k] = v
    bound = sum(abs(v) for v in P.values()) * 2 ** sum(n - 1 for n in dims)
    if bound >= 2 ** 63:
        T = T.astype(object)
    for a, n in enumerate(dims):
        B = np.array([[comb(r, j) for r in range(n)] for j in range(n)], dtype=T.dtype)
        T = np.moveaxis(np.tensordot(B, T, axes=(1, a)), 0, a)
    return T


def report(name, P):
    T = shift(P)
    nz = T[T != 0]
    print(f"{name:46s} nonzero {nz.size:7d}  min {nz.min()}  sum {nz.sum()}", flush=True)
    return bool(nz.min() > 0)


def evaluate(P, pt):
    s = Fraction(0)
    for k, v in P.items():
        t = Fraction(v)
        for b, e in zip(pt, k):
            t *= b ** e
        s += t
    return s


def main():
    A = adjugate()
    rnd = random.Random(7)
    for _ in range(5):   # the Cauchy-Binet expansion against a direct cofactor matrix
        pt = [1 + Fraction(rnd.randint(0, 30), rnd.randint(1, 20)) for _ in range(7)]
        w = [evaluate({weight(s): 1}, pt) for s in ROWS]
        M = [[sum(a * s[i] * s[j] for a, s in zip(w, ROWS)) for j in range(4)] for i in range(4)]
        for i, j in product(range(4), repeat=2):
            cof = det3([[M[r][c] for c in range(4) if c != j] for r in range(4) if r != i])
            assert (-1) ** (i + j) * cof == 16 * evaluate(A[i][j], pt)
    e, V = [unit(i) for i in range(4)], [ray(0), ray(1)]
    ok = []
    ok.append(report("(a) A01", A[0][1]))
    ok.append(report("(b) A00 - A01", add(A[0][0], A[0][1], -1)))
    ok.append(report("(c) sum coth(2K0j) A0j - A00, cleared", pair(V[0], A, e[0])))
    p, q = plus(0, 1), minus(0, 1)
    f0 = [{k: -v for k, v in q.items()}, p, q, q]
    f1 = [p, {k: -v for k, v in q.items()}, q, q]
    ok.append(report("(d) reduced product of two rays, cleared", pair(f0, A, f1)))
    print("all nonnegative:", ok)
    print("direct expansions of the remaining products")
    report("    ray 0 with e1", pair(V[0], A, e[1]))
    report("    ray 0 with ray 1", pair(V[0], A, V[1]))
    pt = [Fraction(101, 100)] * 6 + [Fraction(1)]
    print("control, coth(4K) in (c):", float(evaluate(pair(ray(0, 4), A, e[0]), pt)), "(negative)")


if __name__ == "__main__":
    main()
