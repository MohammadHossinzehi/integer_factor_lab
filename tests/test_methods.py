"""Each splitting method on numbers built so we know the answer in advance."""

import random

import pytest

from factorlab.arith import primes_up_to
from factorlab.ecm import ecm, ecm_one_curve, ladder, suyama_curve, xadd, xdbl
from factorlab.linalg import left_nullspace, rank
from factorlab.pm1 import pollard_pm1
from factorlab.primality import is_prime, next_prime
from factorlab.qs import QSStats, quadratic_sieve
from factorlab.rho import pollard_rho_brent

RNG = random.Random(20261210)


def rand_prime(digits, rng=RNG):
    return next_prime(rng.randrange(10 ** (digits - 1), 10**digits))


# ---------------------------------------------------------------- rho


@pytest.mark.parametrize("dp", [3, 5, 7, 9, 10])
def test_rho_finds_small_factor_of_large_number(dp):
    p, q = rand_prime(dp), rand_prime(30)
    f = None
    for c in range(1, 10):
        f = pollard_rho_brent(p * q, c=c)
        if f:
            break
    assert f == p


def test_rho_even_and_budget():
    assert pollard_rho_brent(2 * 1000003) == 2
    # A tiny step budget on a 40 digit semiprime must give up cleanly.
    n = rand_prime(20) * rand_prime(20)
    assert pollard_rho_brent(n, max_steps=64) is None


# ---------------------------------------------------------------- p minus 1


def smooth_prime(bound, rng, extra=1):
    """A prime p where p - 1 = (product of primes <= bound) * extra."""
    # Distinct primes, so no prime power in p - 1 exceeds the bound.
    small = primes_up_to(bound)[1:]
    while True:
        k = extra
        for r in rng.sample(small, 12):
            k *= r
        if is_prime(2 * k + 1):
            return 2 * k + 1


def test_pm1_stage1_finds_smooth_prime_of_any_size():
    rng = random.Random(3)
    p = smooth_prime(2000, rng)
    q = rand_prime(40)
    assert pollard_pm1(p * q, B1=2000, B2=2000) == p


def test_pm1_stage2_catches_one_large_prime():
    rng = random.Random(4)
    big = next_prime(150_000)
    p = smooth_prime(500, rng, extra=big)
    q = rand_prime(30)
    assert pollard_pm1(p * q, B1=500, B2=500) is None  # stage 1 alone misses
    assert pollard_pm1(p * q, B1=500, B2=200_000) == p


# ---------------------------------------------------------------- ECM


def test_montgomery_ladder_is_a_group_action():
    # x(a*(b*P)) must equal x((a*b)*P); compare projective x via cross products.
    n = rand_prime(30)  # work in a field so the group law is exact
    P, a24 = suyama_curve(11, n)

    def same_x(A, B):
        return (A[0] * B[1] - A[1] * B[0]) % n == 0

    for a, b in [(3, 5), (7, 11), (12, 13), (101, 4)]:
        assert same_x(ladder(ladder(P, a, a24, n), b, a24, n), ladder(P, a * b, a24, n))
    # Differential addition: x(3P) from x(2P), x(P) and x(P).
    assert same_x(xadd(xdbl(P, a24, n), P, P, n), ladder(P, 3, a24, n))


def _legendre(a, p):
    a %= p
    return 0 if a == 0 else (1 if pow(a, (p - 1) // 2, p) == 1 else -1)


@pytest.mark.parametrize("p", [1009, 2003, 10007])
def test_suyama_group_order_divisible_by_twelve(p):
    """Count points by brute force and check Suyama's 12 | #E guarantee.

    For B*y^2 = f(x) = x^3 + A*x^2 + x, each x contributes 1 + chi(B)chi(f(x))
    points, plus the point at infinity. B is fixed (up to squares) by requiring
    the starting point to lie on the curve, so chi(B) = chi(f(x0)).
    """
    checked = 0
    for sigma in range(6, 80):
        try:
            (X, Z), a24 = suyama_curve(sigma, p)
        except Exception:
            continue
        A = (4 * a24 - 2) % p
        if (A * A - 4) % p == 0:
            continue  # singular curve
        x0 = X * pow(Z, -1, p) % p
        f = lambda x: (x * x * x + A * x * x + x) % p  # noqa: E731
        chi_b = _legendre(f(x0), p)
        if chi_b == 0:
            continue
        order = 1 + sum(1 + chi_b * _legendre(f(x), p) for x in range(p))
        assert order % 12 == 0, (sigma, order)
        # and the starting point really is annihilated by the group order
        assert ladder((X, Z), order, a24, p)[1] % p == 0
        checked += 1
    assert checked > 30


@pytest.mark.parametrize("dp,B1", [(8, 2000), (10, 2000), (12, 11000)])
def test_ecm_finds_medium_factor(dp, B1):
    p, q = rand_prime(dp), rand_prime(35)
    assert ecm(p * q, B1=B1, curves=300, rng=random.Random(dp)) == p


def test_ecm_single_curve_is_deterministic():
    p, q = rand_prime(9), rand_prime(25)
    n = p * q
    runs = [ecm_one_curve(n, sigma, 3000) for sigma in range(6, 60)]
    again = [ecm_one_curve(n, sigma, 3000) for sigma in range(6, 60)]
    assert runs == again
    assert p in runs


# ---------------------------------------------------------------- GF(2) algebra


def brute_rank(rows):
    basis = []
    for r in rows:
        for b in basis:
            r = min(r, r ^ b)
        if r:
            basis.append(r)
    return len(basis)


def test_left_nullspace_dependencies_are_genuine_and_complete():
    rng = random.Random(9)
    for _ in range(200):
        nrows, ncols = rng.randrange(1, 30), rng.randrange(1, 25)
        rows = [rng.getrandbits(ncols) for _ in range(nrows)]
        deps = left_nullspace(rows, ncols)
        for dep in deps:
            acc = 0
            for i in dep:
                acc ^= rows[i]
            assert acc == 0 and dep
        assert len(deps) == nrows - brute_rank(rows)
        assert rank(rows, ncols) == brute_rank(rows)


# ---------------------------------------------------------------- quadratic sieve


@pytest.mark.parametrize("digits", [8, 10, 12, 15, 18])
def test_qs_balanced_semiprimes(digits):
    p, q = rand_prime(digits), rand_prime(digits)
    assert quadratic_sieve(p * q) in (p, q)


def test_qs_relations_are_valid_congruences():
    p, q = rand_prime(13), rand_prime(13)
    n = p * q
    stats = QSStats()
    f = quadratic_sieve(n, stats=stats)
    assert f in (p, q)
    from factorlab.qs import _factor_base, choose_parameters

    base, _ = _factor_base(n, choose_parameters(n)[0])
    assert stats.relations and stats.full + stats.combined >= len(stats.relations)
    for rel in stats.relations:
        # Y^2 == (sign) * prod(p^e) * L^2  (mod n)
        assert rel.Y * rel.Y % n == rel.value(base) % n
    assert stats.combined > 0, "large prime variation should contribute"
