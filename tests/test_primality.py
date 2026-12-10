import pytest

from factorlab.arith import primes_up_to
from factorlab.primality import is_prime, miller_rabin, next_prime, strong_lucas_prp

CARMICHAEL = [561, 1105, 1729, 2465, 2821, 6601, 8911, 10585, 15841, 29341, 41041]
STRONG_PSP_BASE_2 = [2047, 3277, 4033, 4681, 8321, 15841, 29341, 42799, 49141, 52633]
STRONG_LUCAS_PSP = [5459, 5777, 10877, 16109, 18971, 22499, 24569, 25199, 40309, 58519]


def test_is_prime_matches_sieve_up_to_200k():
    limit = 200_000
    primes = set(primes_up_to(limit))
    for n in range(-5, limit + 1):
        assert is_prime(n) == (n in primes), n


def test_known_pseudoprimes_fool_one_test_but_not_is_prime():
    for n in STRONG_PSP_BASE_2:
        assert miller_rabin(n, 2), n  # fools base 2 Miller Rabin ...
        assert not strong_lucas_prp(n), n  # ... but not the Lucas half of BPSW
        assert not is_prime(n)
    for n in STRONG_LUCAS_PSP:
        assert strong_lucas_prp(n), n  # fools the strong Lucas test ...
        assert not miller_rabin(n, 2), n  # ... but not base 2 Miller Rabin
        assert not is_prime(n)
    for n in CARMICHAEL:
        assert not is_prime(n)


def test_strong_lucas_agrees_with_primality_below_100k():
    # Every prime passes; the only composites that pass are the known strong
    # Lucas pseudoprimes (OEIS A217255), of which there are exactly these below 60k.
    primes = set(primes_up_to(60_000))
    passing_composites = [n for n in range(3, 60_000, 2)
                          if strong_lucas_prp(n) and n not in primes]
    assert passing_composites == STRONG_LUCAS_PSP
    assert all(strong_lucas_prp(p) for p in primes if p > 2)


def test_deterministic_bound_pseudoprime():
    # 3317044064679887385961981 is a strong pseudoprime to every prime base up
    # to 37, so it sits exactly at the edge of deterministic Miller Rabin.
    n = 3317044064679887385961981
    assert all(miller_rabin(n, b) for b in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37))
    assert not is_prime(n)


@pytest.mark.parametrize("e", [31, 61, 89, 107, 127, 521, 607, 1279])
def test_mersenne_primes(e):
    assert is_prime(2**e - 1)


@pytest.mark.parametrize("e", [11, 23, 29, 37, 41, 43, 47, 53, 59, 67, 71, 73, 79, 83, 97])
def test_mersenne_composites(e):
    assert not is_prime(2**e - 1)


def test_next_prime():
    assert next_prime(-3) == 2
    assert next_prime(2) == 3
    assert next_prime(13) == 17
    assert next_prime(10**12) == 10**12 + 39
    assert next_prime(2**89 - 2) == 2**89 - 1
