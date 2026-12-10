"""The pipeline that ties every method together.

Strategy, cheapest first, the same shape used by PARI, YAFU and msieve:

1. trial division by primes below 10_000
2. perfect power detection
3. primality test (deterministic MR / BPSW)
4. Pollard rho (short budget)          finds factors up to ~12 digits
5. Pollard p minus 1                   finds p with smooth p - 1, any size
6. ECM in rising B1 tiers              finds factors up to ~20 digits here
7. MPQS                                cost depends on n, not on the factor

Every split is recursed on until all pieces are prime, and each split is
logged with the method that produced it so the CLI can explain its work.
"""

import random
from collections import Counter
from dataclasses import dataclass

from .arith import perfect_power, primes_up_to
from .ecm import ecm
from .pm1 import pollard_pm1
from .primality import is_prime
from .qs import quadratic_sieve
from .rho import pollard_rho_brent

__all__ = ["factorint", "factor_with_trace", "find_factor", "Step", "METHODS"]

_TRIAL_PRIMES = primes_up_to(10_000)

# (B1, curves) tiers for ECM, roughly GMP ECM's 15, 20 and 25 digit levels.
_ECM_TIERS = [(2_000, 25), (11_000, 90), (50_000, 300)]


@dataclass(frozen=True)
class Step:
    n: int
    factor: int
    method: str


def _rho(n, budget):
    for c in range(1, 20):
        f = pollard_rho_brent(n, c=c, max_steps=budget)
        if f:
            return f
    return None


def _ecm_tiers(n, rng):
    for B1, curves in _ECM_TIERS:
        f = ecm(n, B1=B1, curves=curves, rng=rng)
        if f:
            return f
    return None


METHODS = {
    "rho": lambda n, rng: _rho(n, 1 << 26),
    "pm1": lambda n, rng: pollard_pm1(n, B1=1_000_000),
    "ecm": lambda n, rng: _ecm_tiers(n, rng),
    "qs": lambda n, rng: quadratic_sieve(n),
}


def find_factor(n, method="auto", rng=None):
    """Return (factor, method_name) for an odd composite n that is not a perfect power."""
    rng = rng or random.Random(n & 0xFFFFFFFF)
    if method != "auto":
        return METHODS[method](n, rng), method
    if n < (1 << 64):
        return _rho(n, 1 << 26), "rho"
    f = _rho(n, 1 << 15)
    if f:
        return f, "rho"
    f = pollard_pm1(n, B1=50_000)
    if f:
        return f, "pm1"
    digits = len(str(n))
    if digits <= 30:
        # Balanced semiprimes this small fall to MPQS faster than to ECM.
        f = quadratic_sieve(n)
        if f:
            return f, "qs"
    f = _ecm_tiers(n, rng)
    if f:
        return f, "ecm"
    return quadratic_sieve(n), "qs"


def factor_with_trace(n, method="auto"):
    """Return (Counter of prime -> exponent, list of Step)."""
    if not isinstance(n, int):
        raise TypeError("n must be an int")
    if n == 0:
        raise ValueError("0 has no prime factorisation")
    result, trace = Counter(), []
    if n < 0:
        result[-1] = 1
        n = -n
    for p in _TRIAL_PRIMES:
        if p * p > n:
            break
        while n % p == 0:
            result[p] += 1
            n //= p
    if n > 1:
        if n <= _TRIAL_PRIMES[-1] ** 2:
            result[n] += 1  # survived trial division up to its square root
            n = 1
    stack = [(n, 1)] if n > 1 else []
    while stack:
        m, mult = stack.pop()
        if is_prime(m):
            result[m] += mult
            continue
        pp = perfect_power(m)
        if pp:
            base, k = pp
            trace.append(Step(m, base, "perfect power"))
            stack.append((base, mult * k))
            continue
        f, used = find_factor(m, method)
        if not f or not 1 < f < m:
            raise RuntimeError(f"{used} failed to split {m}; try --method auto")
        trace.append(Step(m, f, used))
        stack.append((f, mult))
        stack.append((m // f, mult))
    return result, trace


def factorint(n, method="auto"):
    """Prime factorisation of n as a dict {prime: exponent} (with -1 for negatives)."""
    result, _ = factor_with_trace(n, method)
    return dict(sorted(result.items()))
