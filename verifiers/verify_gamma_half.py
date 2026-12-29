#!/usr/bin/env python3
"""Exact rational verifier for fractional-to-half-integral domination
(Theorem 1.5: Gamma_half >= 14/13, exact finite optima I_3 = 23L - 1 and
E_4 = 28L - 2 for all L >= 2, explicit 67-vertex metric witness at L = 8)
and the K_4 non-metric dual-potential counterexample (Section 7.3).

Uses only the Python 3.10+ standard library. Run with assertions enabled (do not pass -O).
"""
from fractions import Fraction as Q
import itertools
import math
import sys

if sys.version_info < (3, 10):
    raise SystemExit("Python 3.10 or newer is required")
if not __debug__:
    raise SystemExit("Assertions must be enabled (do not pass -O)")

# 8-vertex core: vertices 0,1,2,3,4,6,5=A,7=B
CORE_E = [
    (0, 1), (3, 6), (2, 7), (4, 5), (5, 7),
    (0, 3), (0, 4), (1, 6), (1, 7), (2, 4), (2, 6), (3, 5),
]
CORE_C = [1, 1, 2, 2, 2, 1, 2, 1, 1, 2, 2, 1]


def dot(a, b):
    assert len(a) == len(b)
    return sum(x * y for x, y in zip(a, b))


def cut_vec(edges, mask):
    return [((mask >> u) ^ (mask >> v)) & 1 for u, v in edges]


def check_connected(n, edges, y, k):
    """Exact integer Stoer-Wagner minimum-cut verification >= k."""
    denom = math.lcm(*(Q(v).denominator for v in y))
    adj = [[0] * n for _ in range(n)]
    for (i, j), val in zip(edges, y):
        assert val >= 0
        adj[i][j] = adj[j][i] = int(Q(val) * denom)
    verts = list(range(n))
    while len(verts) > 1:
        weights = dict.fromkeys(verts, 0)
        prev = None
        while weights:
            curr = max(weights, key=weights.get)
            w = weights.pop(curr)
            if not weights:
                assert w >= denom * k
                verts.remove(curr)
                for v in verts:
                    adj[v][prev] = adj[prev][v] = adj[prev][v] + adj[curr][v]
                break
            prev = curr
            for v in weights:
                weights[v] += adj[curr][v]


def shortest_path_metric(n, edges, costs):
    inf = sum(costs) + 1
    d = [[inf] * n for _ in range(n)]
    for i in range(n):
        d[i][i] = 0
    for (i, j), w in zip(edges, costs):
        d[i][j] = d[j][i] = w
    for h in range(n):
        for i in range(n):
            for j in range(n):
                if d[i][h] + d[h][j] < d[i][j]:
                    d[i][j] = d[i][h] + d[h][j]
    assert all(d[i][j] <= d[i][h] + d[h][j] for i, j, h in itertools.product(range(n), repeat=3))
    return d


def evaluate_core_lines(k):
    """Exhaustive branch-and-bound over core minimum-multiplicity vectors for k in {3, 4}."""
    cuts = [[i for i, (u, v) in enumerate(CORE_E) if ((s >> u) ^ (s >> v)) & 1] for s in range(1, 128)]
    tests = [[] for _ in CORE_E]
    for T in sorted(cuts, key=len):
        tests[max(T)].append(T[:-1])
    a = [0] * 12
    lines = {}
    goal = 28 if k == 4 else 24
    cap = goal + 5 * k // 2

    def rec(i, slope, inter):
        if i == 12:
            key = (slope, inter)
            if key not in lines:
                lines[key] = tuple(a)
            return
        need = 0
        par = -1
        for T in tests[i]:
            w = sum(a[h] for h in T)
            need = max(need, k - w)
            if k == 4:
                if par >= 0 and par != w % 2:
                    return
                par = w % 2
        for v in range(need, 6 if k == 4 else 4):
            if par >= 0 and par != v % 2:
                continue
            a[i] = v
            u = max(v, k - v) if i < 5 else v
            A = slope + CORE_C[i] * u
            B = inter + v - u
            if A > cap or (A > goal and 2 * (A - goal) + B - (k * (4 - i) if i < 5 else 0) > 0):
                continue
            rec(i + 1, A, B)

    rec(0, 0, 0)
    print(f"core branch-and-bound k={k}: {len(lines)} lines, min={min(lines)}")
    return lines


def check_core_family():
    x0 = [Q(1)] * 5 + [Q(1, 2)] * 7
    check_connected(8, CORE_E, x0, 2)
    assert dot(CORE_C, x0) == 13
    # Dual certificate on 8-vertex core (masks: {2}=4, {3}=8, {4}=16, {6}=64, {2,4,5,7}=180, V\{0,1}=252)
    lam = {4: Q(1), 8: Q(1, 2), 16: Q(1), 64: Q(1, 2), 180: Q(1, 2), 252: Q(1, 2)}
    u = [1, 0, 1, 1, 2] + [0] * 7
    assert sum(u) + 2 * sum(lam.values()) == 13
    assert all(sum(w * cut_vec(CORE_E, s)[j] for s, w in lam.items()) + u[j] <= c for j, c in enumerate(CORE_C))

    w4 = (1, 2, 2, 2, 2, 2, 1, 1, 2, 1, 1, 0)
    w3 = (1, 2, 2, 2, 2, 1, 1, 1, 1, 0, 1, 0)
    for k, a, b, y in [(4, 28, -2, w4), (3, 23, -1, w3)]:
        d = evaluate_core_lines(k)
        assert (a, b) in d and all(A >= a and 2 * A + B >= 2 * a + b for A, B in d)
        check_connected(8, CORE_E, y, k)
        if k == 4:
            assert all(dot(y, cut_vec(CORE_E, 1 << i)) % 2 == 0 for i in range(8))
        v = [max(h, k - h) if i < 5 else h for i, h in enumerate(y)]
        assert dot(v, CORE_C) == a and sum(y) - sum(v) == b
    assert all(v >= u for v, u in zip(w4, w3))
    assert Q(14, 13) > Q(16, 15) and Q(3, 2) / Q(14, 13) == Q(39, 28)
    assert Q(28 * 8 - 2, 26 * 8) == Q(111, 104) > Q(16, 15)
    assert Q(2 * (2 * 5 - 1), 3 * 5) > Q(7, 6)
    print("core family dual and exact formulas I_3 = 23L - 1, E_4 = 28L - 2 passed")


def check_explicit_metric(L=8):
    assert L >= 2
    n = 8
    edges, lengths, F_vec, I_vec, M_vec = [], [], [], [], []
    w3_init = [1, 2, 2, 2, 2, 1, 1, 1, 1, 0, 1, 0]
    w4_init = [1, 2, 2, 2, 2, 2, 1, 1, 2, 1, 1, 0]
    for j, ((u, v), p, i_val, m_val) in enumerate(zip(CORE_E, CORE_C, w3_init, w4_init)):
        h = p * L if j < 5 else 1
        path = [u] + list(range(n, n + h - 1)) + [v]
        n += h - 1
        for idx, (s, t) in enumerate(zip(path, path[1:])):
            edges.append((min(s, t), max(s, t)))
            lengths.append(1 if j < 5 else L * p)
            F_vec.append(4 if j < 5 else 2)
            I_vec.append(i_val if idx == 0 else max(i_val, 3 - i_val))
            M_vec.append(m_val if idx == 0 else max(m_val, 4 - m_val))
    assert n == 8 * L + 3
    dist = shortest_path_metric(n, edges, lengths)
    assert all(dist[i][j] > 0 for i in range(n) for j in range(n) if i != j)

    def cost(T):
        return sum(dist[u][v] * z for (u, v), z in T.items())

    def split_off(x_init, k):
        T = dict(zip(edges, x_init))
        check_connected(n, edges, x_init, k)
        for v in range(n):
            while True:
                neighbors = [(a + b - v, (a, b)) for (a, b), z in T.items() if z and v in (a, b) for _ in range(z)]
                if len(neighbors) == k:
                    break
                assert len(neighbors) > k
                for (a, e1), (b, e2) in itertools.combinations(neighbors, 2):
                    U = T.copy()
                    U[e1] -= 1
                    U[e2] -= 1
                    if a != b:
                        h = (min(a, b), max(a, b))
                        U[h] = U.get(h, 0) + 1
                    try:
                        check_connected(n, list(U), list(U.values()), k)
                    except AssertionError:
                        continue
                    T = U
                    break
                else:
                    raise AssertionError("no eligible splitting-off pair")
        return {e: z for e, z in T.items() if z}

    x_sep = split_off(F_vec, 8)
    y_half = split_off(M_vec, 4)
    h_three = dict(zip(edges, I_vec))
    assert cost(x_sep) == 52 * L and cost(y_half) == 28 * L - 2 and cost(h_three) == 23 * L - 1
    check_connected(n, edges, I_vec, 3)
    for sol, k in [(x_sep, 8), (y_half, 4)]:
        check_connected(n, list(sol), list(sol.values()), k)
        assert all(dot(cut_vec(list(sol), 1 << i), list(sol.values())) == k for i in range(n))
    print(f"explicit positive metric n={n} (L={L}) passed: SEP={13*L}, I_3={23*L-1}, E_4={28*L-2}")


def check_k4_nonmetric_dual():
    """Verify the K_4 non-metric counterexample showing that pi_v >= 0 can fail without the triangle inequality."""
    # Vertices 0,1,2,3; x*_e = 2/3 on all 6 edges; c_{0i} = 0, c_{ij} = 1 (1<=i<j<=3)
    pi = [Q(-1, 2), Q(1, 2), Q(1, 2), Q(1, 2)]
    edges = list(itertools.combinations(range(4), 2))
    c = {e: (0 if 0 in e else 1) for e in edges}
    for u, v in edges:
        assert pi[u] + pi[v] == c[(u, v)]
    assert 2 * sum(pi) == sum(Q(2, 3) * c[e] for e in edges) == 2
    assert c[(1, 2)] > c[(0, 1)] + c[(0, 2)]
    print("K_4 non-metric dual counterexample passed")


if __name__ == "__main__":
    check_core_family()
    check_explicit_metric(8)
    check_k4_nonmetric_dual()
    print("CERTIFIED: all Gamma_half and dual-potential checks passed")
