"""Multiple polynomial quadratic sieve (MPQS) with the single large prime variation.

The goal is a congruence of squares X^2 == Y^2 (mod N) with X != +/-Y, which
gives the factor gcd(X - Y, N). We collect relations Y_i^2 == g_i (mod N) where
every g_i factors over a small factor base, then use GF(2) linear algebra to
pick a subset whose product of g_i is a perfect square.

Polynomials (Silverman's MPQS). Choose a prime q with (N/q) = 1, set a = q^2,
lift b with b^2 == N (mod a) by Hensel, and c = (b^2 - N)/a. Then

    (a*x + b)^2 - N = a * g(x),   g(x) = a*x^2 + 2*b*x + c,

and because a is a square, Y = (a*x + b) * q^-1 satisfies Y^2 == g(x) (mod N).
With a near sqrt(2N)/M, |g(x)| stays below about M*sqrt(N/2) on [-M, M], which
is what makes smooth values common. A fresh q gives a fresh polynomial, so
the sieve interval stays short no matter how many relations we need.

Large primes. A value whose cofactor after the factor base is a single prime
L below ``large_prime_factor * pmax`` is kept as a partial relation. Two
partials sharing L multiply into a full relation with L^2 on the square side.
"""

import math
from dataclasses import dataclass, field
from math import gcd, isqrt

from .arith import is_square, jacobi, primes_up_to, sqrt_mod_prime
from .linalg import left_nullspace
from .primality import is_prime

__all__ = ["quadratic_sieve", "Relation", "choose_parameters", "QSStats"]


@dataclass
class Relation:
    """Y^2 == sign * prod(base[i]**exps[i]) * extra^2 (mod N)."""

    Y: int
    exps: dict  # factor base index -> exponent; index 0 is the sign (-1)
    extra: int = 1

    def value(self, base):
        v = 1
        for i, e in self.exps.items():
            v *= base[i] ** e
        return v * self.extra * self.extra


@dataclass
class QSStats:
    polynomials: int = 0
    full: int = 0
    combined: int = 0
    partials: int = 0
    base_size: int = 0
    interval: int = 0
    dependencies_tried: int = 0
    relations: list = field(default_factory=list, repr=False)


# (decimal digits, factor base size, half interval M). Tuned for CPython.
_PARAMS = [
    (12, 40, 3000),
    (16, 60, 5000),
    (20, 100, 8000),
    (24, 150, 12000),
    (28, 220, 20000),
    (32, 320, 30000),
    (36, 450, 40000),
    (40, 650, 50000),
    (44, 900, 65000),
    (50, 1300, 80000),
    (60, 2200, 100000),
]


def choose_parameters(n):
    digits = len(str(n))
    for d, fb, m in _PARAMS:
        if digits <= d:
            return fb, m
    return _PARAMS[-1][1], _PARAMS[-1][2]


def _factor_base(n, size):
    base = [-1, 2]
    roots = [None, None]
    limit = max(100, size * 20)
    while True:
        for p in primes_up_to(limit):
            if p == 2 or p in base:
                continue
            if jacobi(n % p, p) == 1:
                base.append(p)
                roots.append(sqrt_mod_prime(n, p))
                if len(base) - 1 >= size:
                    return base, roots
        limit *= 2


def _next_poly_prime(q, n, pmax):
    """Next prime q > previous with (N/q) = 1 and q > pmax."""
    q = max(q + 1, pmax + 1)
    while True:
        if is_prime(q) and n % q and jacobi(n % q, q) == 1:
            return q
        q += 1


def _make_poly(q, n):
    a = q * q
    b0 = sqrt_mod_prime(n, q)
    # Hensel lift b0 (root mod q) to a root mod q^2.
    t = ((n - b0 * b0) // q) * pow(2 * b0, -1, q) % q
    b = (b0 + t * q) % a
    if b > a // 2:
        b = a - b  # smaller |b| keeps |g(x)| balanced around x = 0
    c = (b * b - n) // a
    return a, b, c


def quadratic_sieve(n, base_size=None, M=None, large_prime_factor=64,
                    extra_relations=12, max_polynomials=200_000, stats=None):
    """Return a nontrivial factor of n, or None.

    n must be odd, composite, not a perfect power and free of factors below
    the factor base bound; ``factor.factorint`` guarantees all of that.
    """
    if n % 2 == 0:
        return 2
    if is_square(n):
        return isqrt(n)
    fb_size, m_default = choose_parameters(n)
    base_size = base_size or fb_size
    M = M or m_default
    stats = stats if stats is not None else QSStats()
    base, roots = _factor_base(n, base_size)
    for p in base[1:]:
        if n % p == 0:
            return p
    pmax = base[-1]
    stats.base_size, stats.interval = len(base), M
    large_bound = pmax * large_prime_factor
    logs = [0, 1] + [int(round(math.log2(p))) for p in base[2:]]
    size = 2 * M + 1
    # Expected log2 |g(x)| near the interval edge, minus slack for the large
    # prime and for the small primes we deliberately skip in the sieve.
    target_bits = math.log2(M * math.sqrt(n / 2.0))
    threshold = int(target_bits - math.log2(large_bound) - 4)
    sieve_from = 2  # base[0] is the sign and base[1] is 2; both are handled by trial division

    full, partials = [], {}
    need = len(base) + extra_relations
    q = int(math.sqrt(math.sqrt(2.0 * n) / M))
    polys = 0
    while len(full) < need:
        polys += 1
        if polys > max_polynomials:
            return None
        q = _next_poly_prime(q, n, pmax)
        a, b, c = _make_poly(q, n)
        qinv = pow(q, -1, n)
        ainv_roots = []
        sieve = [0] * size
        for idx in range(sieve_from, len(base)):
            p = base[idx]
            ainv = pow(a % p, -1, p)
            t = roots[idx]
            r1 = (t - b) * ainv % p
            r2 = (-t - b) * ainv % p
            ainv_roots.append((p, r1, r2))
            lg = logs[idx]
            start1 = (r1 + M) % p
            for i in range(start1, size, p):
                sieve[i] += lg
            if r2 != r1:
                start2 = (r2 + M) % p
                for i in range(start2, size, p):
                    sieve[i] += lg
        for i in range(size):
            if sieve[i] < threshold:
                continue
            x = i - M
            g = (a * x + 2 * b) * x + c
            exps = {}
            if g < 0:
                exps[0] = 1
                g = -g
            if g == 0:
                continue
            e = 0
            while g % 2 == 0:
                g //= 2
                e += 1
            if e:
                exps[1] = e
            for k, (p, r1, r2) in enumerate(ainv_roots):
                xm = x % p
                if xm != r1 and xm != r2:
                    continue
                e = 0
                while g % p == 0:
                    g //= p
                    e += 1
                if e:
                    exps[k + sieve_from] = e
            Y = (a * x + b) * qinv % n
            if g == 1:
                full.append(Relation(Y, exps))
                stats.full += 1
            elif g < large_bound and is_prime(g):
                other = partials.get(g)
                if other is None:
                    partials[g] = Relation(Y, exps)
                    stats.partials += 1
                else:
                    if gcd(g, n) != 1:
                        return gcd(g, n)
                    merged = dict(other.exps)
                    for k2, e2 in exps.items():
                        merged[k2] = merged.get(k2, 0) + e2
                    full.append(Relation(Y * other.Y % n, merged, g))
                    stats.combined += 1
    stats.polynomials = polys
    stats.relations = full

    rows = []
    for rel in full:
        v = 0
        for k, e in rel.exps.items():
            if e & 1:
                v |= 1 << k
        rows.append(v)
    for dep in left_nullspace(rows, len(base)):
        stats.dependencies_tried += 1
        X = 1
        total = {}
        extra = 1
        for i in dep:
            rel = full[i]
            X = X * rel.Y % n
            extra = extra * rel.extra % n
            for k, e in rel.exps.items():
                total[k] = total.get(k, 0) + e
        Ysq = extra
        for k, e in total.items():
            if k == 0:
                continue  # even count of negatives: sign is +1
            Ysq = Ysq * pow(base[k], e // 2, n) % n
        f = gcd(X - Ysq, n)
        if 1 < f < n:
            return f
    return None
