"""Primality testing: deterministic Miller Rabin below 3.3e24, Baillie PSW above.

No composite is known to pass BPSW, and it has been verified exhaustively
below 2**64. Below 3317044064679887385961981 the first thirteen prime bases
make Miller Rabin fully deterministic (Sorenson and Webster, 2015), so the
answer there is a proof, not a probability.
"""

from .arith import is_square, jacobi, primes_up_to

__all__ = ["miller_rabin", "strong_lucas_prp", "is_prime", "next_prime"]

_SMALL_PRIMES = primes_up_to(1000)
_SMALL_SET = frozenset(_SMALL_PRIMES)
_DETERMINISTIC_BOUND = 3317044064679887385961981
_DETERMINISTIC_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)


def miller_rabin(n, base):
    """Strong probable prime test of odd n > 2 to a single base."""
    if n % 2 == 0:
        return n == 2
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    x = pow(base % n, d, n)
    if x in (0, 1, n - 1):
        return True
    for _ in range(s - 1):
        x = x * x % n
        if x == n - 1:
            return True
    return False


def _selfridge_parameters(n):
    """Selfridge method A: first D in 5, -7, 9, -11, ... with (D/n) = -1."""
    d = 5
    while True:
        j = jacobi(d, n)
        if j == -1:
            return d, 1, (1 - d) // 4
        if j == 0 and abs(d) != n:
            return None  # d shares a factor with n
        d = -d - 2 if d > 0 else -d + 2


def strong_lucas_prp(n):
    """Strong Lucas probable prime test with Selfridge parameters.

    Uses the standard binary ladder on (U_k, V_k, Q**k) modulo n.
    """
    if n == 2:
        return True
    if n < 2 or n % 2 == 0 or is_square(n):
        return False
    params = _selfridge_parameters(n)
    if params is None:
        return False
    D, P, Q = params
    d, s = n + 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1

    def half(x):
        # Division by 2 modulo odd n.
        return (x + n if x & 1 else x) // 2 % n

    U, V, Qk = 1, P % n, Q % n
    for bit in bin(d)[3:]:
        U, V = U * V % n, (V * V - 2 * Qk) % n
        Qk = Qk * Qk % n
        if bit == "1":
            U, V = half((P * U + V) % n), half((D * U + P * V) % n)
            Qk = Qk * Q % n
    if U == 0 or V == 0:
        return True
    for _ in range(s - 1):
        V = (V * V - 2 * Qk) % n
        Qk = Qk * Qk % n
        if V == 0:
            return True
    return False


def is_prime(n):
    """Return True if n is prime.

    Exact for n < 3.3e24; BPSW (no known counterexample) above that.
    """
    if n < 2:
        return False
    if n in _SMALL_SET:
        return True
    for p in _SMALL_PRIMES:
        if n % p == 0:
            return False
    if n < 1_000_000:  # passed trial division by every prime up to 1000
        return True
    if n < _DETERMINISTIC_BOUND:
        return all(miller_rabin(n, b) for b in _DETERMINISTIC_BASES)
    return miller_rabin(n, 2) and strong_lucas_prp(n)


def next_prime(n):
    """Smallest prime strictly greater than n."""
    if n < 2:
        return 2
    candidate = n + 1
    if candidate % 2 == 0:
        candidate += 1
    while not is_prime(candidate):
        candidate += 2
    return candidate
