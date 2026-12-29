#!/usr/bin/env python3
"""Exact scalar certificates for arbitrary-depth exact-cut rounding
(Sections 4, 5, and 6: 0.011 matching lemma, polygon-only hierarchy,
thirds, quarters with the 1/144 center-of-triangle step, and general delta-gapped points).

Uses only the Python 3.10+ standard library. Run with assertions enabled (do not pass -O).
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, combinations_with_replacement as multisets
from math import factorial
from multiprocessing import Pool
import os
import sys

if sys.version_info < (3, 10):
    raise SystemExit("Python 3.10 or newer is required")
if not __debug__:
    raise SystemExit("Assertions must be enabled (do not pass -O)")


@lru_cache(None)
def E(t):
    """Certified rational upper bound on exp(-t) for t >= 0."""
    assert t >= 0
    return 1 / sum(t**j / F(factorial(j)) for j in range(14))


def flow(q):
    """Certified lower bound on (1 - q) * (27/4) * q^2 * exp(-2)."""
    return (1 - q) * F(27, 4) * q * q * F(1353, 10000)


def ceiling(q):
    """Upper bound B(q) = (1 + max(exp(-2(1-q)), q^2)) / 2."""
    return (1 + max(E(2 - 2 * q), q * q)) / 2


def polygon_cell(i):
    """Interval enclosure of the polygon-parent bound on [1/2 + i/20000, 1/2 + (i+1)/20000]."""
    L = F(1, 2) + F(i, 20000)
    H = L + F(1, 20000)
    results = []
    for q in map(F, (".012", ".116", ".2", ".21")):
        horizontal = H * (2 * L * (1 - L) + q * (2 * H - 1))
        assert horizontal < F(".38") if q >= F(".2") else horizontal < F(".34")
        if q == F(".21"):
            inherited = (
                1
                + (2 * H - 1)
                * (
                    (1 - L) * max(0, 1 - 2 * L + 2 * q)
                    + H * max(E(2 * (L - q)), max(0, H + q - 1) ** 2)
                )
            ) / 2
            results.append(horizontal + inherited)
    return max(results)


def basic():
    for i, lo in enumerate([".3678", ".1353", ".0497"], 1):
        assert sum((-F(i)) ** j / factorial(j) for j in range(24)) > F(lo)
    assert E(F(2)) < F(".136")
    assert flow(F(".21")) > F(".0317")
    assert F(".0317") * (1 - F(".931")) > F(".00218")
    # Joint parity for non-half bundles in thirds and quarters
    assert (1 - 2 * F(".136") - E(F(2, 3))) / 4 > F(".02")
    # Poisson-Binomial atom at 1 on [2/3, 4/3]
    for t in (F(2, 3), F(4, 3)):
        assert t * F(".3678") > 0
        assert t * sum((-t) ** j / factorial(j) for j in range(18)) > F(1, 3)
        assert t * (1 - t / 2) > F(1, 3)
    assert F(1, 3) * F(1, 2) * F(1, 3) * F(1, 3) > F(".01845")
    # Common electrical comparison, tangent at 1/2
    a = F(489, 1000)
    assert F(1, 9) + F(4, 9) ** 2 / (4 * a) < F(".213")
    assert F(".046") * (1 + 1 / F(".955")) + F(".511") * F(".213") < a * (1 - a)
    # 0.011 even-even matching lemma
    assert 1 - 2 * F(".136") - 4 * F(".011") > E(F(".4"))
    for m in (F(".06"), F(".2")):
        assert 1 - E(2 * m) - 3 * F(".368") * m > 4 * F(".011")
    assert F(".12") + F(".53") * (F(1, 9) + F(4, 9) ** 2 / (4 * F(".47"))) < F(".47") * F(".53")
    assert 1 - F(".06") * F(".53") / F(".47") > F(".93")
    # Flow polynomial factorization: (z - q/2)^2 * (z + 4q) vs (z + q)^3 - (27/4)*q^2*z
    assert [4 * F(1, 4), F(1, 4) - 4, 4 - 1, 1] == [1, 3 - F(27, 4), 3, 1]
    print("common inequalities passed")


def mixed():
    d, y, l, p, s, h, q = map(F, (".0075", ".021", ".0009", ".00000074", "1.72", ".00084", ".012"))
    assert flow(q) > p * s and s * ceiling(q) < F(".9804")
    assert (1 - 4 * l) / 2 > max(d, y)
    assert p < F(".5") * F(".0497") * (1 - 4 * l) * (F(".5") - 4 * l) * (y - 4 * l) * (d - 4 * l)
    for r in (d, y):
        ratio = (1 + r) / (1 - r)
        assert (1 + r) / 2 < F(".511") and ratio * r < F(".022")
        assert 1 - 4 * r > E(F(".092"))
        assert (1 + r) / 2 * r < F(".011")
    assert (1 + y) / (1 - y) * y < F(".022")
    assert 2 * y * (1 + y) < 2 * (1 + y) / (1 - y) * y < F(".044")
    assert F(".022") / F(".489") < F(".046")
    assert (1 - 2 * F(".044") - F(".136")) / 4 > 2 * (2 * y + 2 * F(".022")) + p
    assert (1 + d) / 2 < F(".504") and d * (1 + d) / (1 - d) < F(".0077")
    assert F(".504") + F(".0077") < F(".512")
    assert (1 - F(".022") / F(".489")) > F(".954")
    assert 1 - 2 * y / (1 - y) > F(".955")
    assert s * F(".522") < F(".90")
    for U in (F(".9"), F(1)):
        t = 1 - F(".511") - (1 - U + F(".011")) / F(".489")
        assert t > 0
        for j in (1, 2):
            saved = (2 - U - F(".511") - (j - 1) * F(".022")) / 2 + j * t / 10
            assert saved >= 2 - s + h
    assert (2 - F(".9") - F(".533")) / 2 > 2 - s + h
    assert s - 1 - F(".34") * s > h and s / 2 > h
    # Expected degree repairs
    assert min(F(".01") * F(".99"), l * (1 - l), F(".0196")) * F(".98") > h
    assert (F(".8") - F(".511") - F(".022")) * (1 - l) / 2 > F(".00086") > h
    assert F(".97") * l * (1 - l) > F(".00086")
    assert F(".0196") * F(".1791") > F(".00086")
    assert F(".0196") * F(".94") > 2 * h
    assert F(".0196") * (2 - 4 * F(".02")) > 2 - (1 - h) * (3 - 2 * F(".504"))
    assert 1 - F(".0077") > F(".992")
    assert (F(".9991") - F(".8") - F(".02")) * F(".0196") > h
    assert F(".02") * F(".98") >= F(".0196") and F(".512") * F(".488") > F(".0196")
    assert (F(".48") - F(".02")) * F(".0196") > F(".0077") + h
    assert F(".48") + F(".504") < 1 - h
    assert F(".496") * F(".504") > F(".011")
    assert F(".489") > 2 * F(".022")
    assert 2 - 4 * h < (1 - h) * (2 - 2 * h)
    assert (1 - h) * (3 - F(".504")) > 2 and (1 - h) * (4 - 2 * F(".504")) > 2
    assert (1 - h) * (2 + 4 * h) > 2
    b = F(".992") * p * h
    assert b / (2 + b) > F("3.05e-10") * F("1.00001")
    print("arbitrary gap passed:", b / (2 + b))


def thirds():
    P, h, r, d, g, q = map(F, (".0289", ".01845", ".013", ".01632", ".002", ".2"))
    assert flow(q) > P
    assert P / 2 > g
    assert F(4, 81) * F(".0497") > F(".0024")
    assert E(F(4, 3)) / 6 + F(".5") < F(".564")
    assert (1 + E(F(2, 3)) * F(1, 3) * (F(1, 3) + 2 * q)) / 2 < F(".564")
    assert (1 + E(F(2, 3)) / 9) / 2 < F(".564")
    assert F(".564") * P < d and max(F(2, 3), (1 + E(F(2, 3))) / 2) * h < d
    assert h > d + g and r > 2 * d / 3 + g
    for u in (F(0), F(2, 3)):
        assert (2 - u) * (r - F(".0012")) + u * d + g <= P
    assert F(2, 3) * (h + d) + g < P
    assert q * P + max(h, ceiling(q) * P) + g < P
    assert (1 + E(2 * (F(2, 3) - q)) / 3) / 2 < F(".566")
    assert (1 + F(1, 3) * (1 - F(4, 3) + 2 * q)) / 2 < F(".566")
    assert F(2, 3) * (F(4, 9) + q / 3) * P + max(F(2, 3) * h, F(".566") * P) + g < P
    print("thirds passed")


def quarter():
    p, s, q, R, h = map(F, (".0045", "2.265", ".116", "1.34", ".04"))
    assert flow(q) > p * s
    assert p * R < min(F(1, 144), F(9, 64) * F(".0497"))
    # Center-of-triangle check for the half-mass bundle of a three-child quarter node:
    # 10 feasible quarter splits + Poisson-Binomial atom at 1 > 1/3 on [3/4, 3/2]
    splits = [
        (a1, a2)
        for a1 in (F(0), F(1, 4), F(1, 2))
        for a2 in (F(0), F(1, 4), F(1, 2), F(3, 4))
        if F(1, 4) <= a1 + a2 <= F(1)
    ]
    assert len(splits) == 10
    assert min((a1 * 2) * (1 - a2 * F(4, 3)) + (1 - a1 * 2) * (a2 * F(4, 3)) for a1, a2 in splits) == F(1, 3)
    for t in (F(3, 4), F(3, 2)):
        assert t * (1 - t / 2) > F(1, 3)
        fact = 1
        num = F(1)
        for j in range(1, 16):
            fact *= j
            num += t**j / fact
        rem = t**16 / (fact * 16 * (1 - t / 17))
        assert t / (num + rem) > F(1, 3)
    assert 1 - 2 * F(".136") - 4 * p > E(F(".4"))
    for m in (F(".02"), F(".2")):
        assert 1 - E(2 * m) - 2 * F(".368") * m > 4 * p
    assert E(F(1)) < F(".368")
    assert F(".25") - F(".01") == F(".24") > F(".1875")
    assert F(".5") + 2 * F(".01") == F(".52")
    assert F(".5") + F(".5") * E(F(".5")) < F(".804")
    assert s / 2 > h
    assert F(".04") * 2 < F(".1875")
    # Horizontal group parity
    assert (1 + F(".5") * E(F(3, 2))) / 2 < F(".57")
    assert (1 + F(".5") * (F(".5") + 2 * q) * E(F(1))) / 2 < F(".57")
    assert (1 + F(".5") * 2 * q * E(F(".5"))) / 2 < F(".57")
    assert max(F(".75"), (1 + E(F(".5"))) / 2) * R < F(".57") * s
    assert F(".57") * s / 4 < F(".323") and F(".52") * s / 2 < F(".59")
    assert 4 * F(".323") + h < R
    for u in (F(0), F(".75")):
        assert (2 - u) + 4 * u * F(".323") + h < s
        assert (2 - u) * R / 2 + 4 * u * F(".323") + h < s
    assert max(R, ceiling(q) * s) + F(".34") * s + h < s
    assert (1 - h) * 3 > 8 * F(".323")
    count = 0
    worst = (F(0), ())
    for k in range(1, 7):
        for W in multisets([(i, b) for i in range(4) for b in range(1 + (i <= 2))], k):
            u = sum(i for i, b in W) * F(1, 4)
            if u > 2:
                continue
            count += 1
            a = sum(i == 2 and b for i, b in W)
            l = sum(b for i, b in W)
            H = 2 * k - u - l * F(1, 2)
            D = sum(F(".59") if i == 2 and b else i * F(".323") for i, b in W)
            M = max(H / 2, a, H - (k * (k - 1) - a * (a - 1)) * F(3, 8), k + F(1, 4) - l * F(1, 2) if k >= 2 else H)
            assert D <= (1 - h) * M
            worst = max(worst, (D / M, W))
    for m in range(4, 9):
        assert (1 - h) * (m - 1 - (m // 2 if m >= 5 else 0) * F(1, 2)) >= 8 * F(".323")
    assert (1 - h) * F(7, 2) > 8 * F(".323")
    b = p * h
    assert b / (2 + b) > F(".000089") * F("1.00001")
    assert count == 1220 and worst[0] == F(2149, 2250)
    assert F(9, 64) * F(".0497") > F(".0069")
    assert F(".5") + F(".02") < F(".75")
    print("quarters passed:", count, "Hall rows, worst", worst[0])


def final_checks():
    for g, out in [(F(".002"), F(".00199")), (F(".00218"), F(".00217"))]:
        assert g * (1 - g) > out * F("1.00001")
    assert F(".00199") / 8 == F(".00024875")
    assert F(3, 2) - F(".00024875") == F("1.49975125")
    assert F(".000089") / 10 == F(".0000089")
    assert F(3, 2) - F(".0000089") == F("1.4999911")
    assert F("3.05e-10") / 2 == F("1.525e-10")
    assert F(".000089") / 2 == F(".0000445")
    assert F(".00217") / 2 == F(".001085")
    assert F(200, 10**10) < F(".00001")
    # K_6 minus a perfect matching has all nontrivial cuts >= 3 (four half bundles at one child)
    K = {e: F(1, 2) for e in combinations(range(6), 2) if e[0] // 2 != e[1] // 2}
    for S in range(2, 64, 2):
        val = sum(x for (i, j), x in K.items() if ((S >> i) ^ (S >> j)) & 1)
        assert val >= (2 if S.bit_count() in (1, 5) else 3)
    print("final rate and finite checks passed")


if __name__ == "__main__":
    basic()
    mixed()
    thirds()
    quarter()
    final_checks()
    workers = min(16, os.cpu_count() or 1)
    with Pool(workers) as pool:
        z = max(pool.map(polygon_cell, range(10000), chunksize=50))
    assert z < F(".931")
    print("polygon intervals passed: 10000 cells, upper bound", z)
    print("CERTIFIED: all exact-cut hierarchy scalar checks passed")
