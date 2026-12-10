"""Pollard's p minus 1 method with a prime gap stage 2.

Finds a prime factor p of n whenever p - 1 is B1 smooth apart from at most one
prime in (B1, B2]. The method is cheap and occasionally spectacular, which is
why every serious factoring pipeline runs it once before ECM.
"""

from math import gcd

from .arith import primes_up_to

__all__ = ["pollard_pm1"]


def pollard_pm1(n, B1=100_000, B2=None, base=2, gcd_every=128):
    """Return a nontrivial factor of n or None."""
    if n % 2 == 0:
        return 2
    if B2 is None:
        B2 = 50 * B1
    primes = primes_up_to(B2)

    # Stage 1: x = base ** E where E = prod of p**k <= B1.
    x = base % n
    for p in primes:
        if p > B1:
            break
        pk = p
        while pk * p <= B1:
            pk *= p
        x = pow(x, pk, n)
    g = gcd(x - 1, n)
    if 1 < g < n:
        return g
    if g == n:
        return None

    # Stage 2: walk primes q in (B1, B2] using precomputed x**gap for the
    # (always even, always small) gaps between consecutive primes.
    stage2 = [p for p in primes if p > B1]
    if not stage2:
        return None
    gap_powers = {}
    xq = pow(x, stage2[0], n)
    acc = (xq - 1) % n
    prev = stage2[0]
    for i, q in enumerate(stage2[1:], 1):
        gap = q - prev
        step = gap_powers.get(gap)
        if step is None:
            step = gap_powers[gap] = pow(x, gap, n)
        xq = xq * step % n
        acc = acc * (xq - 1) % n
        prev = q
        if i % gcd_every == 0:
            g = gcd(acc, n)
            if 1 < g < n:
                return g
            if g == n:
                return None
    g = gcd(acc, n)
    return g if 1 < g < n else None
