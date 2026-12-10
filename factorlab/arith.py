"""Number theoretic building blocks shared by every factoring method.

Everything here is exact integer arithmetic on Python ints; nothing is
approximated with floats except the sieve logarithms in ``qs.py``.
"""

from math import gcd, isqrt

__all__ = [
    "gcd",
    "isqrt",
    "primes_up_to",
    "jacobi",
    "sqrt_mod_prime",
    "is_square",
    "integer_nthroot",
    "perfect_power",
    "modinv",
]


def primes_up_to(limit):
    """Return every prime p <= limit using a bytearray sieve of Eratosthenes."""
    if limit < 2:
        return []
    sieve = bytearray([1]) * (limit + 1)
    sieve[0] = sieve[1] = 0
    for p in range(2, isqrt(limit) + 1):
        if sieve[p]:
            sieve[p * p :: p] = bytes(len(range(p * p, limit + 1, p)))
    return [i for i, flag in enumerate(sieve) if flag]


def jacobi(a, n):
    """Jacobi symbol (a/n) for odd positive n, via quadratic reciprocity."""
    if n <= 0 or n % 2 == 0:
        raise ValueError("n must be a positive odd integer")
    a %= n
    result = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                result = -result
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            result = -result
        a %= n
    return result if n == 1 else 0


def sqrt_mod_prime(a, p):
    """Return r with r*r == a (mod p) for an odd prime p (Tonelli Shanks).

    Raises ValueError if a is a non residue.
    """
    a %= p
    if a == 0:
        return 0
    if p == 2:
        return a
    if jacobi(a, p) != 1:
        raise ValueError(f"{a} is not a quadratic residue mod {p}")
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    # Write p - 1 = q * 2**s with q odd.
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while jacobi(z, p) != -1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1:
            t2 = t2 * t2 % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c = i, b * b % p
        t, r = t * c % p, r * b % p
    return r


def is_square(n):
    if n < 0:
        return False
    r = isqrt(n)
    return r * r == n


def integer_nthroot(n, k):
    """Return (floor(n ** (1/k)), exact) for n >= 0 using integer Newton steps."""
    if n < 0:
        raise ValueError("n must be non negative")
    if k == 1 or n < 2:
        return n, True
    # Start above the true root so Newton decreases monotonically.
    x = 1 << ((n.bit_length() + k - 1) // k)
    while True:
        y = ((k - 1) * x + n // x ** (k - 1)) // k
        if y >= x:
            break
        x = y
    return x, x**k == n


def perfect_power(n):
    """Return (base, exponent) with the largest exponent such that base**exponent == n.

    Returns None when n is not a perfect power (or n < 4).
    """
    if n < 4:
        return None
    best = None
    for k in primes_up_to(n.bit_length()):
        root, exact = integer_nthroot(n, k)
        if exact:
            # Recurse so that 2**12 comes back as (2, 12) and not (64, 2).
            inner = perfect_power(root)
            if inner is None:
                best = (root, k)
            else:
                best = (inner[0], inner[1] * k)
            break
    return best


def modinv(a, n):
    """Inverse of a modulo n, or raise ZeroDivisionError carrying gcd(a, n)."""
    g = gcd(a % n, n)
    if g != 1:
        err = ZeroDivisionError(f"{a} is not invertible mod {n}")
        err.gcd = g
        raise err
    return pow(a, -1, n)
