"""Pollard rho with Brent's cycle detection and batched gcds.

Expected cost is O(sqrt(p)) modular multiplications where p is the smallest
prime factor, so rho is the right first tool for factors up to ~12 digits.
"""

from math import gcd

__all__ = ["pollard_rho_brent"]


def pollard_rho_brent(n, c=1, seed=2, max_steps=1 << 22, batch=128):
    """Return a nontrivial factor of composite n, or None if the walk fails.

    The iteration is x -> x*x + c (mod n). Products of |x - y| are
    accumulated ``batch`` at a time so that only one gcd is paid per batch;
    if a batch overshoots to gcd == n we replay it one step at a time.
    """
    if n % 2 == 0:
        return 2
    if n < 4:
        return None
    y, r, q, g = seed % n, 1, 1, 1
    x = ys = y
    steps = 0
    while g == 1:
        x = y
        for _ in range(r):
            y = (y * y + c) % n
        k = 0
        while k < r and g == 1:
            ys = y
            for _ in range(min(batch, r - k)):
                y = (y * y + c) % n
                q = q * abs(x - y) % n
            g = gcd(q, n)
            k += batch
        steps += r
        r *= 2
        if steps > max_steps:
            return None
    if g == n:
        # Replay the last batch one step at a time.
        while True:
            ys = (ys * ys + c) % n
            g = gcd(abs(x - ys), n)
            if g > 1:
                break
    return g if g != n else None
