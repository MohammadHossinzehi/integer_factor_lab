import random

import pytest

from factorlab.arith import (
    integer_nthroot,
    is_square,
    jacobi,
    modinv,
    perfect_power,
    primes_up_to,
    sqrt_mod_prime,
)


def brute_primes(n):
    return [k for k in range(2, n + 1) if all(k % d for d in range(2, int(k**0.5) + 1))]


def test_sieve_matches_brute_force():
    for n in (0, 1, 2, 3, 10, 97, 100, 1000, 2003):
        assert primes_up_to(n) == brute_primes(n)


@pytest.mark.parametrize("p", [p for p in primes_up_to(200) if p > 2])
def test_jacobi_equals_euler_criterion_for_primes(p):
    for a in range(p):
        euler = pow(a, (p - 1) // 2, p)
        expected = 0 if a == 0 else (1 if euler == 1 else -1)
        assert jacobi(a, p) == expected


def test_jacobi_is_multiplicative_in_the_modulus():
    rng = random.Random(7)
    odd = [n for n in range(3, 400, 2)]
    for _ in range(500):
        a = rng.randrange(-1000, 1000)
        m, n = rng.choice(odd), rng.choice(odd)
        assert jacobi(a, m * n) == jacobi(a, m) * jacobi(a, n)


def test_jacobi_rejects_even_modulus():
    with pytest.raises(ValueError):
        jacobi(3, 10)


@pytest.mark.parametrize("p", [3, 5, 7, 13, 17, 41, 73, 97, 113, 257, 641, 7681, 12289])
def test_tonelli_shanks_every_residue(p):
    # 17, 41, 73, 97, 113, 257, 641, 7681 and 12289 have large powers of two in
    # p - 1, which exercises the main Tonelli Shanks loop rather than the
    # p = 3 (mod 4) shortcut.
    residues = {x * x % p for x in range(p)}
    for a in range(p):
        if a in residues:
            r = sqrt_mod_prime(a, p)
            assert r * r % p == a
        else:
            with pytest.raises(ValueError):
                sqrt_mod_prime(a, p)


def test_tonelli_shanks_large_prime():
    p = 2**127 - 1
    rng = random.Random(1)
    for _ in range(50):
        x = rng.randrange(1, p)
        r = sqrt_mod_prime(x * x, p)
        assert r in (x, p - x)


def test_integer_nthroot_exhaustive_small():
    for k in range(1, 7):
        for n in range(0, 5000):
            r, exact = integer_nthroot(n, k)
            assert r**k <= n < (r + 1) ** k
            assert exact == (r**k == n)


def test_integer_nthroot_huge():
    x = 3**200 + 12345
    for k in (2, 3, 5, 17):
        r, exact = integer_nthroot(x**k, k)
        assert (r, exact) == (x, True)
        r, exact = integer_nthroot(x**k - 1, k)
        assert (r, exact) == (x - 1, False)


def test_perfect_power():
    assert perfect_power(2**12) == (2, 12)
    assert perfect_power(6**15) == (6, 15)
    assert perfect_power(10**18) == (10, 18)
    assert perfect_power(2**64 + 1) is None
    assert perfect_power(3) is None
    for b in range(2, 60):
        for e in range(2, 8):
            base, exp = perfect_power(b**e)
            assert base**exp == b**e and exp >= e


def test_is_square_and_modinv():
    assert all(is_square(k * k) for k in range(1000))
    assert not any(is_square(k * k + 1) for k in range(1, 1000))
    assert not is_square(-4)
    assert modinv(3, 7) * 3 % 7 == 1
    with pytest.raises(ZeroDivisionError) as info:
        modinv(6, 15)
    assert info.value.gcd == 3
