#!/usr/bin/env python3
"""Finite checks for the sharp violation exponent in constrained online convex
optimization. Requires Python 3.9 or later and only the standard library.

All numerical tests use integers, fractions or enclosing rational intervals.
They complement the general arguments in the proof.
"""

from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, factorial, isqrt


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


def schedule(d, M, H):
    # Set T = 128^(4M). Since exp(5) > 128, log(T) < 20M. Use a larger
    # integer regret budget and hence longer allowances than in the proof.
    A = 128
    T = pow(A, 4 * M)
    budget = (4 * d + 7) * pow(A, 2 * M) * (isqrt(20 * M) + 1)
    first = 4 * (budget + 1) * H
    n, weighted, total = first, 0, 0
    for j in range(1, M + 1):
        # weighted = sum_{i<j} n_i (j-i)^2, before multiplying by 9h.
        check(72 * weighted < n, "earlier comparator loss below one eighth of the phase scale")
        check(n - 18 * weighted > 2 * H * budget, "failed phase must exceed budget")
        total += n
        weighted = A * weighted + first * j * j
        n *= A
    check(total == first * (pow(A, M) - 1) // (A - 1) <= T, "phase horizon")
    check(T > 2 * H, "hit depth must exceed 1/T")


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
            pairs += 1
    M = len(phases)
    check(F(M, 2 * H) == F(pow(k, p), 8), "total violation")
    schedule(d, M, H)
    return M, pairs


def lower():
    """Check the grid traversal and stopping argument in Section 2."""
    check(sum(F(pow(5, i), factorial(i)) for i in range(11)) > 128, "exp(5)")
    check(72 * 128 * 129 < pow(127, 3), "infinite debt bound")
    check(72 * 64 * 65 >= pow(63, 3), "weaker ratio should fail the 1/8 test")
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


@lru_cache(None)
def exp_bounds(t):
    """For t>=0 sum through term 36 and bound the rest by a geometric series."""
    check(0 <= t <= 3, "exponential enclosure range")
    term = total = F(1)
    for i in range(1, 37):
        term = term * t / i
        total += term
    return total, total + (term * t / 37) / (1 - F(t, 38))


def phi_bounds(z, q):
    if z < 0:
        return exp_bounds(-z)
    value = pow(1 + F(z, q), -q)
    return value, value


def scalar():
    """Check the scaled derivative bounds and both sides of the loss update."""
    updates = crossings = 0
    for d in (2, 3, 8, 20):
        q = d + 4
        for m, u in product(
            (-2 * q, -1, -F(1, 8), 0, 1, pow(2, 80)),
            (0, F(1, pow(2, 40)), F(1, 8), 1, 2, pow(2, 40)),
        ):
            sigma = q + max(m, 0)
            z = m + sigma * u
            check(sigma <= q + max(z, 0) <= sigma * (1 + u), "scaled log derivative")
        for z, a in product(
            (-2, -1, -F(1, 2), -F(1, 8), 0, F(1, 16), F(1, 2), 1, 9, pow(2, 40)),
            (F(i, j) for i, j in product((-1, 1), (1, 2, 4, pow(2, 20)))),
        ):
            lo, hi = phi_bounds(z, q)
            new_lo, new_hi = phi_bounds(z + a, q)
            factor = 1 - a * F(q, q + max(z, 0)) + 3 * a * a
            check(hi / 3 <= new_lo and new_hi <= lo * factor, "two-sided update")
            updates += 1
            crossings += z * (z + a) < 0
    check(crossings > 0, "no strict branch crossings")
    print(f"PASS scalar inequalities | {updates} updates, {crossings} strict branch crossings")


def constants(d):
    q = d + 4
    J = F(q, q - d - 2)
    b = F(1, 2 * pow(3, q) * pow(4, d + 1))
    kappa = pow(b / q, 2)
    check(kappa == b * b / (4 * J * J), "side probability constant")
    return q, J, b, kappa


def integral(q, power, n, offset, slope, left, right):
    """Integrate r^n*(1+(offset+slope*r)/q)^(-power) on an interval."""
    a = q + offset
    low, high = a + slope * left, a + slope * right
    check(left <= right and q <= low <= high, "polynomial branch")
    if slope == 0:
        return (pow(right, n + 1) - pow(left, n + 1)) / (n + 1) * pow(a / q, -power)
    # Substitute u=a+slope*r and expand (u-a)^n.
    check(power > n + 1, "unexpected logarithmic integral")
    poly = F(0)
    for i in range(n + 1):
        e = i - power + 1
        poly += comb(n, i) * pow(-a, n - i) * (pow(high, e) - pow(low, e)) / e
    return pow(q, power) * poly / pow(slope, n + 1)


def cone(d, m, slope, tau):
    """Integrate exactly on 0<=r<=1, x=(L*r,y), |y_i|<=delta*r.

    The score m+slope*[r-tau]_+ is convex and nonnegative. The axial
    marginal of Lebesgue measure is L*(2*delta)^(d-1)*r^(d-1) dr.
    """
    q, J, b, kappa = constants(d)
    m, slope, tau = map(F, (m, slope, tau))

    def moment(power, j, end):
        # Integrate r^(d-1+j) (1+Z(r)/q)^(-power) from 0 to end.
        n = d - 1 + j
        v = integral(q, power, n, m, F(0), F(0), min(end, tau))
        if end <= tau:
            return v
        return v + integral(q, power, n, m - slope * tau, slope, tau, end)

    P = moment(q, 0, F(1))
    w0, w1, w2 = (moment(q + 1, j, F(1)) for j in range(3))
    c = w1 / w0
    check(0 < c < 1, "interior barycenter")
    Pleft = moment(q, 0, c)
    wleft, firstleft = (moment(q + 1, j, c) for j in (0, 1))
    absleft = c * wleft - firstleft
    absright = (w1 - firstleft) - c * (w0 - wleft)
    check(absleft == absright > 0, "absolute first moments")
    width = min(F(1), tau + (q + m) / slope) if slope else F(1)
    pm, wm = pow(1 + m / q, -q), pow(1 + m / q, -q - 1)
    for L, delta in [(F(1), F(1)), (F(1), F(1, pow(2, 256))), (F(1, pow(2, 256)), F(1))]:
        scale = L * pow(2 * delta, d - 1)
        volume, W = scale * pow(width, d) / d, L * width
        check(0 < scale * P <= J * pm * volume, "normalizer")
        second = scale * pow(L, 2) * (w2 - 2 * c * w1 + c * c * w0)
        check(0 < second <= J * wm * volume * pow(W, 2), "directional variance")
        check(2 * L * scale * absleft >= b * wm * volume * W, "absolute moment")
        for ps, ws in [(Pleft, wleft), (P - Pleft, w0 - wleft)]:
            check(pow(scale * L * absleft, 2) <= second * scale * ws, "Cauchy-Schwarz")
            check(ps >= pm * ws / wm and ps >= kappa * P, "mass transfer")
    return 3


def continuous():
    """Evaluate the directional mass estimates of Lemma 2 on truncated cones."""
    cases = 0
    for d, m, slope, tau in product(
        (2, 3, 5, 8), (0, pow(2, 20)), (0, F(1, 32), 32, pow(2, 35)), (0, F(1, 5))
    ):
        cases += cone(d, m, slope, tau)
    print(
        f"PASS continuous mass | {cases} exact cone cases, "
        "axial and transverse scales down to 2^-256"
    )


def ball_game():
    """Run the exact policy on a 3-ball. The last constraint forces x*=e_1.

    T=64 and r=x[0]. On rounds 1..3, f(r)=r/(8*eta), so the score
    increment is rational. We have eta>=1/8 because log(64)>4.
    With g(r)=cut+1/T-r the new relaxed domain has r>=cut. Pad with
    zero functions, which leave the state and its integral unchanged.
    """
    q, _, _, kappa = constants(3)
    check(pow(exp_bounds(F(1))[1], 4) < 64, "loss Lipschitz bound")
    eps, step = F(1, 64), F(1, 8)
    offset, slope, left = F(0), F(0), F(-1)

    def moment(power, n, right=F(1)):
        # Normalized ball slice has mass (3/4)*(1-r^2) dr.
        def term(j):
            return integral(q, power, j, offset, slope, left, right)

        return F(3, 4) * (term(n) - term(n + 2))

    potential = moment(q, 0)
    check(potential == 1, "initial ball normalization")
    for t in range(1, 4):
        play = moment(q + 1, 1) / moment(q + 1, 0)
        cut = (1 + play) / 2 if t < 3 else 1 - eps
        check(left < play < cut <= 1 - eps, "valid adaptive hit")
        oldside = moment(q, 0, play)
        check(kappa * potential <= oldside <= (1 - kappa) * potential, "ball cut sides")
        offset, slope, left = offset - step * play, slope + step, cut
        updated = moment(q, 0)
        check(updated <= (1 + 12 * pow(step, 2) - kappa / 3) * potential, "online recurrence")
        potential = updated
    check(left + eps == 1, "singleton feasible comparator")
    phi_at_tip = pow(1 + (offset + slope) / q, -q)
    check(
        potential >= pow(eps / 2, 3) * phi_at_tip >= F(1, pow(64, 6 + q)),
        "final integral on relaxed neighborhood",
    )
    print("PASS exact 3-ball game | 3 adaptive cuts, 61 zero rounds, singleton comparator")


def grid_updates():
    """Test centering and deletion on finite grids, including a control using phi."""
    q, _, _, kappa = constants(2)
    eta = F(1, 16)
    pts = [(F(i, 3), F(j, 3)) for i, j in product(range(-2, 3), repeat=2) if i * i + j * j <= 5]
    linear = nonlinear = 0
    for m in (1, 4, 16):
        z = [m + x + y / 4 for x, y in pts]
        phi = [pow(1 + t / q, -q) for t in z]
        w = [pow(1 + t / q, -q - 1) for t in z]
        for n in [(1, 0), (0, 1), (F(3, 5), F(4, 5))]:
            v = [dot(n, pt) for pt in pts]
            c, wrong = dot(v, w) / sum(w), dot(v, phi) / sum(phi)
            check(dot([x - wrong for x in v], w) != 0, "wrong center negative control")
            for sign in (-1, 1):
                gone = [i for i, x in enumerate(v) if sign * (x - c) > 0]
                oldgone = sum(phi[i] for i in gone)
                check(oldgone >= kappa * sum(phi), "discrete side mass")
                for hinge in (False, True):

                    def loss(x, sign=sign, hinge=hinge):
                        return max(0, sign * x) if hinge else sign * x

                    dz = [eta * (loss(x) - loss(c)) for x in v]
                    if hinge:
                        check(dot(dz, w) > 0, "strict Jensen improvement")
                        nonlinear += 1
                    else:
                        check(dot(dz, w) == 0, "linear cancellation")
                        linear += 1
                    newz = [t + a for t, a in zip(z, dz)]
                    check(min(newz) >= 0, "polynomial update domain")
                    new = [pow(1 + t / q, -q) for t in newz]
                    removed = sum(new[i] for i in gone)
                    check(removed >= oldgone / 3, "post-update deletion")
                    check(sum(new) <= (1 + 12 * pow(eta, 2)) * sum(phi), "drift bound")
                    check(
                        sum(new) - removed <= (1 + 12 * pow(eta, 2) - kappa / 3) * sum(phi),
                        "simultaneous update and deletion",
                    )
    print(f"PASS discrete updates | {linear} linear, {nonlinear} hinge, wrong-center control")


def caps():
    """Check the cylinder geometry and the power mean step in Section 5."""
    heights = [F(1, i * i) for i in range(1, 17)] + [F(2), F(3, 2), F(1, pow(2, 200))]
    for v in heights:
        check(0 <= 2 - v < 2 - v / 2, "cap extent")
        check(pow(2 - v / 2, 2) + v <= 4, "cylinder inclusion")
        check(pow(2 - v / 2, 2) + 4 * v > 4, "oversized cylinder negative control")
    for d in range(2, 65):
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
    for test in (lower, scalar, continuous, ball_game, grid_updates, caps):
        test()
    print("PASS all finite checks")
