#!/usr/bin/env python3
"""Exact rational verifier for atom rounding (Theorems 1.1 and 1.2) and the
subdivided triangular prism obstruction (Theorem 1.4).

Uses only the Python 3.10+ standard library. Run with assertions enabled (do not pass -O).
"""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement
from math import factorial
import json
import pathlib
import sys

if sys.version_info < (3, 10):
    raise SystemExit("Python 3.10 or newer is required")
if not __debug__:
    raise ValueError("Assertions must be enabled (do not pass -O)")

ROOT = pathlib.Path(__file__).resolve().parent


# Exact field arithmetic in Q[r], r^2 = A*r + B, where r is the positive root.
class Q:
    def __init__(self, a=0, b=0):
        self.a, self.b = (a.a, a.b) if isinstance(a, Q) else (F(a), F(b))

    def __add__(self, other):
        other = Q(other)
        return Q(self.a + other.a, self.b + other.b)

    __radd__ = __add__

    def __neg__(self):
        return Q(-self.a, -self.b)

    def __sub__(self, other):
        return self + (-Q(other))

    def __rsub__(self, other):
        return Q(other) + (-self)

    def __mul__(self, other):
        other = Q(other)
        return Q(
            self.a * other.a + B * self.b * other.b,
            self.a * other.b + self.b * other.a + A * self.b * other.b,
        )

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = Q(other)
        conj = Q(other.a + A * other.b, -other.b)
        denom = other * conj
        assert denom.b == 0 and denom.a
        return self * conj * Q(1 / denom.a)

    def __rtruediv__(self, other):
        return Q(other) / self

    def __eq__(self, other):
        diff = self - other
        return not (diff.a or diff.b)

    def sign(self):
        if not self.b:
            return (self.a > 0) - (self.a < 0)
        lo, hi = F(0), F(2)
        assert B > 0 and hi * hi - A * hi - B > 0
        while True:
            y, z = self.a + self.b * lo, self.a + self.b * hi
            if min(y, z) > 0:
                return 1
            if max(y, z) < 0:
                return -1
            mid = (lo + hi) / 2
            val = mid * mid - A * mid - B
            if val == 0:
                return Q(self.a + self.b * mid).sign()
            if val > 0:
                hi = mid
            else:
                lo = mid

    def __lt__(self, other):
        return (self - other).sign() < 0

    def __gt__(self, other):
        return (self - other).sign() > 0

    def vec(self):
        return [str(self.a), str(self.b)]

    def enclosure(self):
        lo, hi = -10**15, 10**15
        assert F(lo, 10**11) < self < F(hi, 10**11)
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if self < F(mid, 10**11):
                hi = mid
            else:
                lo = mid
        return [str(F(x, 10**11)) for x in (lo, hi)]


E = [(0, 1), (0, 2), (1, 3), (0, 5), (1, 5), (2, 3), (2, 4), (3, 4), (4, 5)]
X = [F(1, 2), 1, 1] + [F(1, 2)] * 5 + [1]


def cut(mask, idx):
    a, b = E[idx]
    return ((mask >> a) ^ (mask >> b)) & 1


for mask in range(1, 32):
    assert sum(val for i, val in enumerate(X) if cut(mask, i)) >= 2
for v in range(6):
    assert sum(val for i, val in enumerate(X) if v in E[i]) == 2

TREES = [
    set(t)
    for t in combinations(range(9), 5)
    if all(any(cut(mask, i) for i in t) for mask in range(1, 32))
]
assert len(TREES) == 75

U_SET, V_SET = {1, 3}, {2, 4}
D_SET = U_SET | V_SET


def is_ee(tree):
    return all(len(tree & (s | {0})) == 2 for s in (U_SET, V_SET))


SWAP = [5, 1, 2, 6, 7, 0, 3, 4, 8]
assert 2 + 3 + F(5, 2) == F(15, 2) < 8
for t in TREES:
    opposite = {SWAP[i] for i in t}
    assert opposite in TREES
    if {1, 2} <= t and len(t & {0, 5}) == 1:
        assert len(t & {3, 4, 6, 7}) == 2 - int(8 in t)
        if 8 in t:
            assert is_ee(t) + is_ee(opposite) <= 1
        else:
            assert len(t & {3, 4}) == 1 and len(t & D_SET) == 3
    if {1, 2} <= t:
        assert not ({0, 5} <= t)
        if 8 not in t and len(t & {0, 5}) == 1:
            assert not is_ee(t)


def witness(n):
    global A, B
    A = F(9 - n * n, 3 * (n - 1))
    B = F(2 * (n + 1), n - 1)
    r = Q(0, 1)
    h = r + F(n + 1, 2)
    l = 10 * h * r / ((n - 5) * (2 * h + r))
    w = [Q(1), h, h, r, r, Q(1), r, r, l]
    assert all(val > 0 for val in w)
    weights = []
    for t in TREES:
        prod = Q(1)
        for i in t:
            prod *= w[i]
        weights.append((t, prod))

    def total(fn):
        return sum((prod * fn(t) for t, prod in weights), Q())

    Z = total(lambda t: 1)
    assert Z == r * (r + 2) * (2 * h + r + 2) * (2 * h * l + 2 * h * r + l * r)
    q = F(n - 1, n)
    p = q / 2
    for i in range(9):
        assert total(lambda t: i in t) / Z == (X[i] * q if i != 8 else F(5, n))
    assert 1 - (1 - F(5, n)) / (n - 5) == q
    pee = total(is_ee) / Z
    assert pee == h * r * (
        h * l * r + 2 * h * l + 2 * h * r * r + 2 * l * r + 2 * l + 2 * r * r + 4 * r
    ) / Z

    def cond(flag, fn):
        return total(lambda t: fn(t) if (0 in t) == flag else 0) / (
            Z * (p if flag else 1 - p)
        )

    def parity(t, s):
        return (-1) ** len(t & s)

    def det(flag, s):
        return cond(flag, lambda t: parity(t, s))

    def diff(s):
        return cond(0, lambda t: len(t & s)) - cond(1, lambda t: len(t & s))

    alpha = diff(D_SET)
    assert diff(U_SET) == diff(V_SET) and alpha == diff(U_SET) + diff(V_SET)
    for s in (U_SET, V_SET, D_SET):
        sgn = 1 if s == D_SET else -1
        assert total(lambda t: parity(t, s if sgn == 1 else s | {0})) / Z == (
            1 - p
        ) * det(0, s) + sgn * p * det(1, s)
    out_val = (1 + det(0, U_SET) + det(0, V_SET) + det(0, D_SET)) / 4
    in_val = (1 - det(1, U_SET) - det(1, V_SET) + det(1, D_SET)) / 4
    assert out_val == cond(0, is_ee) and in_val == cond(1, is_ee)
    assert pee == (1 - p) * out_val + p * in_val
    assert all(len(t & D_SET) >= 2 for t in TREES if 0 not in t)
    sm = cond(0, lambda t: len(t & D_SET) - 2)
    pr = cond(0, lambda t: len(t & D_SET) == 4)
    poly = lambda x: x * x - sm * x + pr
    assert poly(0) > 0 and poly(F(85, 100)) < 0 and poly(1) > 0
    assert 0 < alpha < F(41, 100) and F(35, 100) < p / q < F(6, 10)
    left, right = F(85, 100), F(1)
    for _ in range(40):
        mid = (left + right) / 2
        if poly(mid) > 0:
            right = mid
        else:
            left = mid
    assert poly(left) < 0 and poly(right) > 0

    H = h / (h + 2 + r)
    assert h * (H - 1) + (2 + r) * H == 0
    assert alpha == (h * (1 - H) * (1 - H) + r) / (h * (1 - H) + r)
    if n == 30:
        assert pee == (-5158 + 89987 * r) / 129600
    if n == 41:
        assert pee == (-5685 + 88960 * r) / 95817
    table = {
        20: [290943, 873241, 100384, 179841, 138126],
        30: [207046, 916127, 76904, 129463, 102307],
        41: [156704, 938810, 60515, 98650, 79118],
        100: [67669, 974985, 27798, 43110, 35377],
        1000: [6976, 997499, 2977, 4481, 3728],
    }
    for value, integer in zip([alpha, None, out_val, in_val, pee], table[n]):
        lo_b, hi_b = F(integer, 10**6), F(integer + 1, 10**6)
        if value is None:
            assert lo_b < left < right < hi_b
        else:
            assert lo_b < value < hi_b
    if n == 30:
        assert F(".10230") < pee < F(".10231")
    if n == 41:
        assert F(".07911") < pee < F(".07912")
    if n == 1000:
        assert pee < F(".004") and pee < F(8, n)
    data = dict(
        alpha=alpha,
        alpha_u=diff(U_SET),
        P_EE=pee,
        P_EE_out=out_val,
        P_OO_in=in_val,
        mu_sum=sm,
        mu_product=pr,
        star_out=det(0, U_SET),
        star_in=det(1, U_SET),
        detD_out=det(0, D_SET),
        detD_in=det(1, D_SET),
        h=h,
        l=l,
    )
    print(f"prism n={n}: P_EE = a + b*r {pee.vec()}, alpha {alpha.vec()}")
    return dict(
        A=str(A),
        B=str(B),
        mu3_interval=[str(left), str(right)],
        exact={k: v.vec() for k, v in data.items()},
        intervals={k: v.enclosure() for k, v in data.items()},
    )


def check_pure_matrix():
    q = F(40, 41)
    p = 2 * q - F(3, 2)
    assert F(".35") < p / q < F(".60")
    K = [[F(i == j) if i % 2 == 0 or j % 2 == 0 else F(1, 2) for j in range(4)] for i in range(4)]
    for i in range(4):
        for j in range(4):
            assert sum(K[i][k] * K[k][j] for k in range(4)) == K[i][j]
    assert sum(K[i][i] for i in range(4)) == 3
    for i in (0, 2):
        assert K[i][i] + K[i + 1][i + 1] + p == 2 * q
        assert (1 - 2 * p) * (1 - 2 * K[i + 1][i + 1]) == 0
    assert p / q == F(37, 80)
    assert F(1 + (-1) ** 3, 4) == 0


def expminus(x):
    assert x >= 0
    return 1 / sum(x**i / factorial(i) for i in range(12))


def check_bounds():
    E_fn = expminus
    rows = {}
    for name, h, s, cap, goal, split in [
        ("matched", ".96", "1.667", "1", ".115", "0 .004 .025 .14"),
        ("ordinary", ".992", "3.001", ".65", ".05", "0 .225 .26 .36"),
        ("large", ".992", "1.901", "1", ".02", "0 .08"),
    ]:
        h, s, cap, goal = map(F, (h, s, cap, goal))
        other = (1 - 2 * E_fn(2 * h) - max(E_fn(2 * h), ((s - 2) / 2) ** 4 if s > 2 else 0)) / 4
        assert other > goal
        row = {"other": str(other)}
        pts = list(map(F, split.split()))
        for a, b in zip(pts, pts[1:] + [h]):
            assert 0 <= a < b <= h
            d_val = min(cap, min(1, max(0, s - a - 1)) ** 2 * E_fn(2 * a))
            star = ((3 - 2 * h + 2 * b) / 3) ** 3 * E_fn(2 * b)
            val = (1 - d_val - 2 * star) / 4
            assert val > goal
            row[str(a)] = str(val)
        rows[name] = row

    # eps dominates every trace error used in the paper (at most 2 * 10^-6 / n with n > 50)
    eps = F(1, 10**6)
    assert 2 * F(50, 51) - 1 - eps > F(".96")
    assert 2 * F(250, 251) - 1 - eps > F(".992")
    assert F(5, 3) + eps < F("1.667") and 3 + eps < F("3.001")
    assert F("1.9") + eps < F("1.901")
    assert E_fn(F(".432")) < F(".65")
    assert (4 * F(250, 251) - 3 - F(".216") - eps) / 2 > F(".38")
    assert (1 + F(".216") + eps) / 2 < F(".61")
    assert min(t * (1 - t) for t in (F(".38"), F(".61"))) > F(".216")
    assert 2 * F(250, 251) * F(".55") - 2 * eps > 1
    assert (2 - 2 * F(".55")) * F(".05") == F(".045")
    assert F(".045") / 2 * F(".98") > F(".022") and 2 * (1 - F(".98")) > F(".022")
    assert F(1, 250) > F(".022") / 6 and F(1, 50) > F(".115") / 6
    assert F(3, 2) - F(".115") / 6 == F(1777, 1200) < F("1.483")
    # Theorem 1.1 beats Theorem 1.2: delta/(2(2+delta)) < 1/2 always, and < 1/4 since delta < 2
    assert F(".115") / 6 == F(23, 1200) > F(11, 1000) == F(".022") / 2 > F(".022") / 4
    assert F(1, 2) + 2 * F(1, 6) + F(".000001") < 1
    for coefficient, ratio in [(".02", F(449, 300)), (".10", F(89, 60)), (".102", F("1.483"))]:
        assert F(3, 2) - F(coefficient) / 6 == ratio
    assert F(4, 3) * F(50, 51) > 1 and F(2, 3) > eps
    assert F(1, 3) + eps < 1 and F(1, 4) - F(1, 16) == F(3, 16)
    assert F(3, 16) / 4 == F(3, 64)
    assert E_fn(F("1.984")) < F(".65")

    assert F(".98") - F(".216") > 0
    assert F(".61") + eps < F(250, 251) * F(".62")
    assert F(".62") * (F(".05") - F(".02")) < F(".55") * F(".05")
    assert 4 * F(250, 251) - 1 - 2 * F(".13") - eps > F("2.72")
    assert F(3) - 2 * F(".87") + eps < F("1.261")
    assert E_fn(F("1.44")) < F(".24") and F(".261") ** 2 < F(".24")
    assert F(".13") * F(".87") > F(".11")
    assert 2 * E_fn(F("1.984")) < F(".276")
    assert ((F("3.001") - 2) / 2) ** 4 < F(".24")
    assert 4 * F(250, 251) - 3 - eps > F(".9838")
    assert F(250, 251) > F(".996")

    grid = list(map(F, "0 .05 .06 .07 .08 .10 .125 .15 .18 .2 .216".split()))
    parts = []
    for l_val, d_val in zip(grid, grid[1:]):
        a = (1 - F(".016") - d_val) / 2 - F(".0001")
        b = (1 + d_val) / 2 + F(".0001")
        x = b / F(".996")
        assert 0 < a < b < 1
        loss = min(a * (1 - a), b * (1 - b)) - d_val
        assert loss > 0
        star = ((F("1.016") + 2 * d_val) / 3) ** 3 * E_fn(2 * d_val)
        pr = max(F(0), (1 - E_fn(2 * l_val) - 2 * star) / 4)
        parts.append((x, loss, pr))

    scores = []
    for triple in combinations_with_replacement(parts, 3):
        g_sum = sum(t[1] for t in triple)
        good = max(F(".05"), (1 - F(".276") - max(F(".24"), E_fn(2 * (F(".11") + g_sum)))) / 4)
        score = 2 * good - sum(x * max(0, good - pr) for x, loss, pr in triple)
        assert score > F(".045")
        scores.append(score)
    rows["triples"] = [len(scores), str(min(scores))]
    return rows


if __name__ == "__main__":
    check_pure_matrix()
    result = dict(bounds=check_bounds(), prisms={str(n): witness(n) for n in (20, 30, 41, 100, 1000)})
    cert_path = ROOT / "atom_certificates.json"
    if "--write" in sys.argv:
        cert_path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    assert result == json.loads(cert_path.read_text())
    print("CERTIFIED: atom rounding and subdivided prism checks passed")
