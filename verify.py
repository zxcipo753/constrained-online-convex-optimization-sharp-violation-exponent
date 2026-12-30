#!/usr/bin/env python3
"""Finite checks for the sharp violation exponent in constrained online convex
optimization. Requires Python 3.9 or later and only the standard library.

All numerical tests use integers, fractions or enclosing rational intervals.
They complement the general arguments in the proof.
"""

from fractions import Fraction as F
from itertools import product
from math import ceil, isqrt


def check(ok, name):
    if not ok:
        raise AssertionError(name)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def path(p, k):
    if p == 0:
        return [()]
    prev = path(p - 1, k)
    return [x + (j,) for j in range(k) for x in (prev if j % 2 == 0 else prev[::-1])]


def lift(a, s):
    """Stereographic image of a/s returned as integer numerator and denominator."""
    n = dot(a, a)
    return tuple(2 * s * x for x in a) + (s * s - n,), s * s + n


def schedule(M, H):
    # R+1 = A^M and T/(R+1)=A^(2M). For the theorem grids this gives
    # exactly the specified k, without evaluating a logarithm.
    A = 256
    power = A ** M
    R, T = power - 1, power ** 3
    check(216 * A * (A + 1) < (A - 1) ** 3, "infinite debt bound")
    check(216 * 128 * 129 >= 127 ** 3, "negative control for the debt bound")
    for inverse_scale in (2, 4, 32):  # 1/sigma at mu = 0, 1/2, 15/16
        first = 4 * (R + 2 * M + 1) * H * inverse_scale ** 2
        total = first * (power - 1) // (A - 1)
        check(total <= T, "phase horizon at the test budget")
        check(T > 2 * H * inverse_scale, "hit exceeds tolerance")
        check(3 * first > 8 * H * inverse_scale ** 2 * (R + 2 * M),
              "a missed phase exceeds the regret budget")
    # cost = sum_{i<j} A^(i-1) (j-i)^2, before multiplying by 27*sigma^2*h*n1.
    n, cost = 1, 0
    for j in range(1, M + 1):
        check(216 * cost < n, "finite phase debt")
        cost = A * cost + j * j
        n *= A


def grid(d, k, s):
    # General mesh 1/s with h=1/H. In the theorem s=(d-1)k.
    p, H = d - 1, 4 * s * s
    points = path(p, k)
    check(len(set(points)) == len(points) == pow(k, p), "path coverage")
    check(all(dot(x, x) <= s * s for x in points), "patch domain")
    angles = [lift(a, s) for a in points]
    for v, den in angles:
        check(dot(v, v) == pow(den, 2), "unit normal")
    products = {}
    for i, (a, da) in enumerate(angles):
        for j, (b, db) in enumerate(angles):
            num, den = dot(a, b), da * db
            products[i, j] = num, den
            if i != j:
                check(2 * H * (den - num) >= 4 * den, "separation")
            if abs(i - j) == 1:
                check(2 * H * (den - num) <= 16 * den, "neighbors")
    order = list(range(len(angles)))
    phases = [
        (j, H - level)
        for level in range(s * s)
        for j in (order if level % 2 == 0 else order[::-1])
    ]
    pairs = 0
    for j, (b, rj) in enumerate(phases):
        check(4 * (rj - 1) >= 3 * H, "surviving inner ball")
        if j and phases[j - 1][1] != rj:
            check(phases[j - 1][0] == b, "direction at radial transition")
        for i in range(j):
            a, ri = phases[i]
            num, den = products[a, b]
            # (ri/H) - (rj/H) <u_i,u_j>, scaled by H*den.
            gap = ri * den - rj * num
            check(gap >= den, "later tip cut off")
            check(gap <= 9 * pow(j - i, 2) * den, "9h times squared lag exceeded")
            # Squared tip distance scaled by H^2*den.
            distance = (ri - rj) ** 2 * den + 2 * ri * rj * (den - num)
            check(distance <= 17 * (j - i) ** 2 * H * den, "quadratic lag")
            pairs += 1
    M = len(phases)
    check(F(M, 16 * H) == F(k ** p, 64), "radial contribution")
    schedule(M, H)
    return M, pairs


def lower():
    """Check the grid traversal and stopping argument in Section 2."""
    coarse_grids = [grid(d, 3, 4) for d in (2, 3)]
    check(sum(m for m, _ in coarse_grids) == 192, "coarse grid phase count")
    tests = coarse_grids + [
        grid(d, k, (d - 1) * k) for d, k in [(2, 5), (3, 3), (4, 2), (5, 2), (6, 1)]
    ]
    # At h=1/64, the north pole and image of 1/64 are too close.
    # A jump from the north pole to the image of 3/4 is too long.
    a, den = lift((1,), 64)
    check(64 * a[-1] > 63 * den, "too-close negative control")
    a, den = lift((3,), 4)
    check(64 * (den - a[-1]) > 9 * den, "long-jump negative control")
    check(64 * den - 63 * a[-1] > 9 * den, "missing reversal negative control")
    print(
        f"PASS grids and schedules | {sum(m for m, _ in tests)} phases, "
        f"{sum(n for _, n in tests)} phase pairs"
    )


def quadratic():
    """Test the loss extension and both update costs on rational examples."""
    for mu, r in product((F(0), F(1, 2), F(255, 256)), (F(3, 4), F(1))):
        sigma = (1 - mu) / 2
        y = sigma * r
        c = 1 - mu - mu * y
        check(sigma <= c <= 2 * sigma and mu * (1 + sigma) <= 1,
              "tip slope and padding")
        for x, b in product((F(-1), y - sigma / 20, y, F(1)), (F(0), F(1, 8))):
            gap = mu * (x * x + b * b - y * y) / 2 - (1 - mu) * (x - y)
            check(gap == c * (y - x) + mu * ((x - y) ** 2 + b * b) / 2,
                  "quadratic loss gap")
    check(F(2, 3) < F(5, 6) ** 2, "cut factor using e < 3")
    for lam, s in product((F(1, 2), F(7, 3), F(512)),
                          (F(-1), F(0), F(1, 16), F(1), F(2))):
        # Scalar expression in the worst direction with ||a||=1.
        for r in (F(-2), -s / (2 * lam), F(0), F(1, 3)):
            check(lam * r * r + s * r + s * s / (4 * lam)
                  == lam * (r + s / (2 * lam)) ** 2, "joint square")
            z = lam * r * r + F(1, 16)
            doubled = z + 2 * r + 1 / lam
            updated = z + r + 1 / (2 * lam)
            check(2 * updated == z + doubled and updated ** 2 >= z * doubled > 0,
                  "cut update at the midpoint")
    print("PASS quadratic losses and potential update")


def ball_game():
    """Enclose the first two rounds in dimension 3 with T=4 and lambda=1.

    First use f=-x_1, g=0, then f=0, g=1-x_1. Subsequent functions are zero.
    For r=x_1, a score is ||x||^2 + b*r + c. Integrating over the transverse
    disk gives pi*(A^(1-p)-B^(1-p))/(p-1), where A=r^2+b*r+c and B=1+b*r+c.
    Bound each term on dyadic intervals, rounding outward to a fixed grid.
    """
    unit = 2 ** 48
    count = 1024
    def slices(b, c, power, start=-count):
        def inverse(z):
            # floor and ceiling of unit*z^(1-power)
            scaled = unit / z ** (power - 1)
            return scaled.numerator // scaled.denominator, ceil(scaled)

        for i in range(start, count):
            left, right = F(i, count), F(i + 1, count)
            vertex = max(left, min(right, -F(b, 2)))
            amin = vertex ** 2 + b * vertex + c
            amax = max(x ** 2 + b * x + c for x in (left, right))
            bmin, bmax = sorted(1 + b * x + c for x in (left, right))
            check(0 < amin <= amax and amin <= bmin, "slice domain")
            low = max(0, inverse(amax)[0] - inverse(bmin)[1])
            high = inverse(amin)[1] - inverse(bmax)[0]
            check(0 <= low <= high, "outward rounding")
            yield i, low, high

    # Common factors cancel in each comparison. Symmetry gives x_1=0.
    old = sum(lo for _, lo, _ in slices(0, F(1, 4), 4))
    mass = list(slices(-1, F(1, 2), 4))
    lo, hi = sum(a for _, a, _ in mass), sum(b for _, _, b in mass)
    check(0 < lo <= hi < old, "reciprocal integral on ordinary round")
    den_lo = den_hi = num_lo = num_hi = 0
    for i, a, b in slices(-1, F(1, 2), 5):
        den_lo += a
        den_hi += b
        num_lo += i * (a if i >= 0 else b)
        num_hi += (i + 1) * (b if i >= 0 else a)
    check(num_lo > 0 and den_lo > 0, "positive axial moment")
    lower = F(num_lo, count * den_hi)
    upper = F(num_hi, count * den_lo)
    check(0 < lower < upper < F(3, 4), "second action and strict cut")
    left_mass = sum(a for i, a, _ in mass if F(i + 1, count) <= lower)
    right_mass = sum(a for i, a, _ in mass if F(i, count) >= upper)
    check(8 * min(left_mass, right_mass) >= 3 * hi, "both sides above 3/8")
    # The relaxed cut is r>=3/4. Its score increment is 1/(2*lambda)=1/2.
    after = sum(b for _, _, b in slices(-1, F(1), 4, 3 * count // 4))
    check(0 < 6 * after <= 5 * lo, "simultaneous update and deletion")
    print("PASS rational enclosures for a 3-ball with a singleton comparator")


def forced_path():
    """Check the projection and step conditions for the m=2 path in d=4."""
    k = 3
    n = 256
    T = n * n
    h = F(1, 4 * k * k)
    directions = []
    for i in range(k):
        v, den = lift((i,), k)
        directions.append(tuple(F(j, den) for j in v))
    p = (F(0), F(0))
    t, cost = T // 2, F(0)
    cuts = []

    def move(target, normal=None):
        nonlocal p, t, cost
        delta = tuple(y - x for x, y in zip(p, target))
        square = dot(delta, delta) * (4 * n) ** 2
        steps = isqrt(square.numerator // square.denominator)
        steps += steps * steps < square
        check(steps > 0 and (steps - 1) ** 2 < square <= steps ** 2, "subdivision")
        w = tuple(v / steps for v in delta)
        for _ in range(steps):
            zz = F(t, T) - dot(p, p)
            uu = F(1, T) - dot(w, w)
            check(dot(p, p) <= F(1, 16) and zz >= F(7, 16), "available last plane")
            check(dot(p, w) ** 2 < zz * uu, "orthogonal completion exists")
            if normal is not None:
                depth = -dot(w, normal) / 2
                side = dot(p, normal) - depth
                check(depth > 0 and side > 0, "strict hit with feasible origin")
                cost += depth
            p = tuple(x + v for x, v in zip(p, w))
            if normal is not None:
                check(dot(p, normal) == side - depth, "strictly feasible after cut")
            t += 1
        check(p == target, "target reached")
        if normal is not None:
            # The last cut on this segment is the strongest one.
            cuts.append((normal, side))
        check(all(dot(p, a) < b for a, b in cuts), "all prior cuts at each endpoint")

    for level in range(k * k):
        r = 1 - level * h
        for u in directions[::1 if level % 2 == 0 else -1]:
            move(tuple(x * r / 4 for x in u))
            move(tuple(x * (r - h / 2) / 4 for x in u), u)
    check(t <= T and cost == F(k, 64), "path horizon and violation")
    print("PASS projected path and strict feasibility")


def mesh_and_perturbations():
    """Check grid parameters, then test deviations in a four-dimensional state."""
    for d, t in product((2, 3, 7, 20), (2, 3, 16, 129)):
        q, p = d + 1, d + 2
        r, delta = F(1, 4 * t), F(1, 4 * t ** 2)
        ell = (r / (8 * t)) ** d / (2 * t) ** q
        u = delta * ell / (1024 * p * t)
        M = d / (r * u)
        check(M == 2 ** (6 * d + 15) * d * (d + 2) * t ** (3 * d + 5), "mesh size")
        check(2 * d * u + 12 * p * t * u / ell <= delta / 32, "log weight error")
        check(delta / 16 + 3 * u * (1 + delta / 16) <= delta / 8, "integral error")
        check((delta / 4) / (1 - delta / 8) <= delta / 2, "normalization")
    # n=8, t-1=17, past cut p_1 <= 1/4. Test x=y +/- e_j/64
    # against a local perturbation of a free direction. For the fourth
    # coordinate use that direction itself with the corresponding sign.
    n = 8
    y = (F(1, 8), F(0), F(1, 2), F(0))
    check(n * n * dot(y, y) == 17, "history norm")
    for j, sign in product(range(4), (-1, 1)):
        a, x = [F(0)] * 4, list(y)
        x[j] += F(sign, 64)
        s = F(sign, 256)
        if j == 3:
            a[3] = F(sign)
        else:
            a[j] = 2 * s / (1 + s * s)
            a[3] = (1 - s * s) / (1 + s * s)
        check(dot(a, a) == 1 and dot(x, x) < 1, "test sphere and action")
        final2 = n * n - 2 * n * dot(a, y)
        num = n * y[0] - a[0]
        check(num > 0 and 16 * num ** 2 < final2, "strictly feasible comparator")
        check((n - dot(a, x)) ** 2 < final2 <= (n - dot(a, y)) ** 2,
              "action perturbation violates the exact budget")
    print("PASS mesh constants and forced-play perturbations")


def caps():
    """Check the cylinder geometry and the power mean step in Section 5."""
    heights = [F(1, i * i) for i in range(1, 17)] + [F(2), F(3, 2), F(1, pow(2, 200))]
    for v in heights:
        check(0 <= 2 - v < 2 - v / 3, "cap extent")
        check(pow(2 - v / 3, 2) + v <= 4, "cylinder inclusion")
        check(pow(2 - v / 3, 2) + 4 * v > 4, "oversized cylinder negative control")
        check((2 - v / 3) - (2 - v) == 2 * v / 3, "cylinder length")
    for d in range(2, 65):
        check((3 ** (d + 1)) ** 2 == 9 ** (d + 1), "volume constant")
        beta = F(d + 1, 2)
        check(1 - 1 / beta == F(d - 1, d + 1), "matching exponent")
        # Take v_i = a_i^2. Test the power-mean bound raised to d+1.
        for seq in [[F(1, 8)] * 9, [F(1, j) for j in range(1, 10)]]:
            left = pow(sum(a * a for a in seq), d + 1)
            right = pow(len(seq), d - 1) * pow(sum(pow(a, d + 1) for a in seq), 2)
            check(
                left <= right and (left == right) == (len(set(seq)) == 1),
                "depth-to-violation bound",
            )
    print(f"PASS caps and exponents | {len(heights)} heights, dimensions 2 to 64")


if __name__ == "__main__":
    for test in (lower, quadratic, ball_game, caps, forced_path, mesh_and_perturbations):
        test()
    print("PASS all finite checks")
