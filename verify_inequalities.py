"""Exact tests on small graphs, and the data of Figure 2.

Every check works from the definition of the Ising model. Couplings enter as rational
numbers exp(J) and exp(g), so all sign tests are exact.
Run: python3 verify_inequalities.py [number of graphs]
"""
import math
import random
import sys
from fractions import Fraction as F
from itertools import combinations, product


def inverse(M):
    n = len(M)
    A = [list(r) + [F(int(i == j)) for j in range(n)] for i, r in enumerate(M)]
    for c in range(n):
        p = next(r for r in range(c, n) if A[r][c] != 0)
        A[c], A[p] = A[p], A[c]
        A[c] = [x / A[c][c] for x in A[c]]
        for r in range(n):
            if r != c and A[r][c] != 0:
                f = A[r][c]
                A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    return [r[n:] for r in A]


def law(n, bond):
    """Unnormalized weights; bond[(i,j)] = exp(J_ij)."""
    out = {}
    for s in product((1, -1), repeat=n):
        w = F(1)
        for (i, j), t in bond.items():
            w = w * t if s[i] == s[j] else w / t
        out[s] = w
    return out


def moments(p, obs):
    Z = sum(p.values())
    return [[sum(w * s[i] * s[j] for s, w in p.items()) / Z for j in obs] for i in obs]


def graph(rnd, n, density):
    vals = [F(11, 10), F(5, 4), F(3, 2), F(2), F(3)]
    return {e: rnd.choice(vals) for e in combinations(range(n), 2) if rnd.random() < density}


def field_F(n, bond, g, u, v, x):
    """F_x at the field with exp(g_i), exp(u_i), exp(v_i) given."""
    def zm(h):
        Z = m = F(0)
        for s, w in base.items():
            for i in range(n):
                w = w * h[i] if s[i] == 1 else w / h[i]
            Z += w
            m += w * s[x]
        return Z, m / Z
    base = law(n, bond)
    r = {}
    for a, b in product((1, -1), repeat=2):
        r[a, b] = zm([g[i] * u[i] ** a * v[i] ** b for i in range(n)])
    D = r[1, -1][1] + r[-1, 1][1] - r[1, 1][1] - r[-1, -1][1]
    return r[1, 1][0] * r[-1, -1][0] * D


def pin_data(p, n):
    """K, H (floats) and cubic coefficients of the spins 4..n-1 for the pins 0..3."""
    pi, mean = {}, {}
    for s, w in p.items():
        k = s[:4]
        pi[k] = pi.get(k, 0) + w
        m = mean.setdefault(k, [F(0)] * (n - 4))
        for i in range(4, n):
            m[i - 4] += w * s[i]
    logs = {k: math.log(w) for k, w in pi.items()}
    T = {k: k[0] * k[1] * k[2] * k[3] for k in pi}
    K = {(a, b): sum(k[a] * k[b] * l for k, l in logs.items()) / 16 for a, b in combinations(range(4), 2)}
    H = -sum(T[k] * l for k, l in logs.items()) / 16
    beta = [[sum(T[k] * k[a] * mean[k][i] / pi[k] for k in pi) / 16 for a in range(4)] for i in range(n - 4)]
    return K, H, beta


def five_spin_example():
    p = {}
    for a, b, c, x, y in product((1, -1), repeat=5):
        S, T = a + b + c, a * b * c
        p[a, b, c, x, y] = (F(1, 3) if abs(S) == 3 else F(1, 18)) * (1 + F(x * (S + T), 8)) / 2 * (1 + F(y * (S - T), 4)) / 2
    assert sum(p.values()) == 1
    for s, t in product(p, repeat=2):
        up, lo = tuple(map(max, s, t)), tuple(map(min, s, t))
        assert p[up] * p[lo] >= p[s] * p[t]
    M = moments(p, range(5))
    assert min(min(r) for r in M) > 0
    assert inverse(M)[3][4] == F(3, 113)
    print("five-spin example: log-supermodular, covariances positive, inverse entry 3/113")


def main():
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 60
    rnd = random.Random(2026)
    five_spin_example()

    strict = 0
    for _ in range(N):
        n = rnd.randint(1, 4)
        bond = graph(rnd, n, 0.7)
        vec = lambda: [rnd.choice([F(1), F(6, 5), F(3, 2), F(3)]) for _ in range(n)]
        a, b, u, v, x = vec(), vec(), vec(), vec(), rnd.randrange(n)
        P = field_F(n, bond, [s * t for s, t in zip(a, b)], u, v, x)
        Q = field_F(n, bond, [s / t for s, t in zip(a, b)], u, v, x)
        assert P >= abs(Q)
        strict += P > abs(Q)
    print("four-field inequality:", N, "cases,", strict, "strict")

    entries = worst = 0
    dots = []
    for _ in range(N):
        n = 8
        bond = graph(rnd, n, rnd.choice([0.35, 0.5, 0.7]))
        p = law(n, bond)
        for obs in (range(6), (0, 1, 2, 3, 6, 7)):
            K = inverse(moments(p, obs))
            for i, j in combinations(range(6), 2):
                entries += 1
                assert K[i][j] <= 0
        # regression of a triple on five observed spins
        Z = sum(p.values())
        G = inverse(moments(p, range(5)))
        c = [sum(w * s[0] * s[1] * s[2] * s[i] for s, w in p.items()) / Z for i in range(5)]
        for i in (3, 4):
            assert sum(G[i][j] * c[j] for j in range(5)) <= 0
        Kp, H, beta = pin_data(p, n)
        assert H > -1e-12 and min(Kp.values()) > H - 1e-12
        for bx in beta:
            for a, b in product(range(4), repeat=2):
                if a != b and bx[a] > 0:
                    k = Kp[min(a, b), max(a, b)] - H
                    r = float(bx[a] / -bx[b])
                    assert bx[b] < 0 and r <= math.tanh(2 * k) + 1e-9
                    dots.append((k, r))
    print("inverse entries:", entries, "all <= 0; pairs with a positive cubic coefficient:", len(dots))

    # control: one antiferromagnetic bond must break the sign somewhere
    bad = 0
    for _ in range(N):
        bond = graph(rnd, 7, 0.6)
        bond[0, 1] = F(1, 3)
        K = inverse(moments(law(7, bond), range(6)))
        bad += any(K[i][j] > 0 for i, j in combinations(range(6), 2))
    print("control with one antiferromagnetic bond: sign violated in", bad, "of", N)
    assert bad > 0

    with open("fig_random.dat", "w") as f:
        for k, r in dots[:700]:
            if k <= 1.25:
                f.write(f"{k:.5f} {r:.5f}\n")
    with open("fig_star.dat", "w") as f:
        for q in [0.05 * i for i in range(1, 24)]:
            h = [3.0, q, 0.4, 0.6]
            p = {s: math.exp(s[4] * sum(x * y for x, y in zip(h, s))) for s in product((1, -1), repeat=5)}
            Kp, H, beta = pin_data(p, 5)
            f.write(f"{Kp[0, 1] - H:.5f} {-beta[0][0] / beta[0][1]:.5f}\n")


if __name__ == "__main__":
    main()
