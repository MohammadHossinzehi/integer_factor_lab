"""Lenstra's elliptic curve method on Montgomery curves.

Curves are B*y^2 = x^3 + A*x^2 + x in projective (X : Z) coordinates, which
lets every group operation skip y and avoid inversions entirely. Curves come
from Suyama's parametrisation, which guarantees a group order divisible by 12
and noticeably raises the chance that the order is smooth.

Stage 1 multiplies a point by every prime power <= B1 with a Montgomery
ladder. Stage 2 uses the standard baby step giant step pairing: a prime
q = m*D +/- j in (B1, B2] kills the point modulo p exactly when
x(m*D*P) == x(j*P), so we multiply up X_m*Z_j - X_j*Z_m over all such pairs and
take one gcd at the end.
"""

import random
from math import gcd

from .arith import primes_up_to

__all__ = ["ecm", "ecm_one_curve", "suyama_curve", "CurveFactorFound"]


class CurveFactorFound(Exception):
    """Raised when building a curve stumbles on a factor of n directly."""

    def __init__(self, factor):
        super().__init__(factor)
        self.factor = factor


def suyama_curve(sigma, n):
    """Return (point, a24) for Suyama's curve with parameter sigma.

    a24 = (A + 2) / 4 is the only curve constant the x only formulas need.
    """
    u = (sigma * sigma - 5) % n
    v = 4 * sigma % n
    x0 = pow(u, 3, n)
    z0 = pow(v, 3, n)
    num = pow(v - u, 3, n) * (3 * u + v) % n
    den = 16 * x0 * v % n
    g = gcd(den, n)
    if g != 1:
        raise CurveFactorFound(g)
    a24 = num * pow(den, -1, n) % n
    return (x0, z0), a24


def xdbl(P, a24, n):
    X, Z = P
    s = (X + Z) * (X + Z) % n
    d = (X - Z) * (X - Z) % n
    t = s - d
    return s * d % n, t * (d + a24 * t) % n


def xadd(P, Q, diff, n):
    """x(P + Q) given x(P), x(Q) and x(P - Q)."""
    Xp, Zp = P
    Xq, Zq = Q
    Xd, Zd = diff
    u = (Xp - Zp) * (Xq + Zq) % n
    v = (Xp + Zp) * (Xq - Zq) % n
    add, sub = u + v, u - v
    return Zd * add * add % n, Xd * sub * sub % n


def ladder(P, k, a24, n):
    """Montgomery ladder: x(k*P) for k >= 1."""
    if k == 1:
        return P
    R0, R1 = P, xdbl(P, a24, n)
    for bit in bin(k)[3:]:
        if bit == "1":
            R0, R1 = xadd(R1, R0, P, n), xdbl(R1, a24, n)
        else:
            R0, R1 = xdbl(R0, a24, n), xadd(R1, R0, P, n)
    return R0


def _stage1(P, B1, a24, n, primes):
    for p in primes:
        if p > B1:
            break
        pk = p
        while pk * p <= B1:
            pk *= p
        P = ladder(P, pk, a24, n)
    return P


def _stage2(Q, B1, B2, a24, n, primes):
    D = 2310 if B2 >= 1_000_000 else 210
    # Baby steps: x(j*Q) for odd j < D/2 coprime to D.
    Q2 = xdbl(Q, a24, n)
    baby = {1: Q}
    prev_prev, prev = Q, Q  # x(-Q) == x(Q)
    j = 1
    while j + 2 < D // 2:
        nxt = xadd(prev, Q2, prev_prev, n)
        j += 2
        baby[j] = nxt
        prev_prev, prev = prev, nxt
    baby = {j: P for j, P in baby.items() if gcd(j, D) == 1}
    # Z coordinates are never normalised (that would cost inversions), so the
    # test x(R) == x(baby) is done as the cross product X_r*Z_j - X_j*Z_r.
    prime_set = set(p for p in primes if B1 < p <= B2)
    if not prime_set:
        return 1
    T = ladder(Q, D, a24, n)
    m = max(1, B1 // D)
    R_prev = ladder(Q, m * D, a24, n)
    R = ladder(Q, (m + 1) * D, a24, n)
    acc = 1
    m_max = B2 // D + 1

    def accumulate(mm, Rm, acc):
        base = mm * D
        Xr, Zr = Rm
        for jj, (Xj, Zj) in baby.items():
            if (base - jj) in prime_set or (base + jj) in prime_set:
                acc = acc * (Xr * Zj - Xj * Zr) % n
        return acc

    acc = accumulate(m, R_prev, acc)
    mm = m + 1
    while mm <= m_max:
        acc = accumulate(mm, R, acc)
        R_prev, R = R, xadd(R, T, R_prev, n)
        mm += 1
    return acc


def ecm_one_curve(n, sigma, B1, B2=None, primes=None):
    """Run one Suyama curve. Return a nontrivial factor or None."""
    if B2 is None:
        B2 = 100 * B1
    if primes is None:
        primes = primes_up_to(B2)
    try:
        P, a24 = suyama_curve(sigma, n)
    except CurveFactorFound as found:
        return found.factor if 1 < found.factor < n else None
    Q = _stage1(P, B1, a24, n, primes)
    g = gcd(Q[1], n)
    if 1 < g < n:
        return g
    if g == n:
        return None
    acc = _stage2(Q, B1, B2, a24, n, primes)
    g = gcd(acc, n)
    return g if 1 < g < n else None


def ecm(n, B1=2000, curves=50, B2=None, rng=None):
    """Try up to ``curves`` random curves; return a factor or None."""
    if n % 2 == 0:
        return 2
    if B2 is None:
        B2 = 100 * B1
    rng = rng or random.Random(0xEC)
    primes = primes_up_to(B2)
    for _ in range(curves):
        sigma = rng.randrange(6, min(n - 1, 1 << 32))
        f = ecm_one_curve(n, sigma, B1, B2, primes)
        if f:
            return f
    return None
