import json
import random
from math import prod

import pytest

from factorlab import factor_with_trace, factorint, is_prime, next_prime
from factorlab.__main__ import _parse_int, main


def brute_factor(n):
    out, d = {}, 2
    while d * d <= n:
        while n % d == 0:
            out[d] = out.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


def rebuild(f):
    return prod(p**e for p, e in f.items())


def test_matches_brute_force_exhaustively_below_20k():
    for n in range(1, 20_000):
        assert factorint(n) == brute_factor(n), n


def test_random_products_of_mixed_sizes():
    rng = random.Random(42)
    for _ in range(40):
        primes = [next_prime(rng.randrange(10 ** (d - 1), 10**d))
                  for d in rng.choices([1, 2, 4, 6, 9, 11, 13], k=rng.randrange(2, 6))]
        n = prod(primes)
        f = factorint(n)
        assert rebuild(f) == n
        assert all(is_prime(p) for p in f)
        assert sorted(p for p, e in f.items() for _ in range(e)) == sorted(primes)


@pytest.mark.parametrize("n,expected", [
    (2**64 + 1, {274177: 1, 67280421310721: 1}),                       # Fermat F6
    (2**128 + 1, {59649589127497217: 1, 5704689200685129054721: 1}),   # Fermat F7
    (2**67 - 1, {193707721: 1, 761838257287: 1}),                      # Cole, 1903
    (600851475143, {71: 1, 839: 1, 1471: 1, 6857: 1}),
    (2**10 * 3**5 * 7**3, {2: 10, 3: 5, 7: 3}),
    (-360, {-1: 1, 2: 3, 3: 2, 5: 1}),
    (1, {}),
])
def test_famous_numbers(n, expected):
    assert factorint(n) == expected


def test_large_perfect_powers_and_repeated_large_primes():
    p, q = next_prime(10**15), next_prime(10**18)
    assert factorint(p**3 * q**2) == {p: 3, q: 2}
    assert factorint((p * q) ** 2) == {p: 2, q: 2}
    big = next_prime(10**40)
    assert factorint(big**2) == {big: 2}


def test_trace_records_every_split():
    n = next_prime(10**11) * next_prime(10**12) * next_prime(10**13)
    factors, trace = factor_with_trace(n)
    assert len(trace) == 2  # three primes need exactly two splits
    for step in trace:
        assert step.n % step.factor == 0 and 1 < step.factor < step.n


@pytest.mark.parametrize("method", ["rho", "pm1", "ecm", "qs"])
def test_forced_methods(method):
    p = next_prime(10**9 + 7)
    q = next_prime(10**10 + 19)
    if method == "pm1":
        # pick a prime whose p - 1 is smooth so p - 1 can succeed on its own
        p = 2 * 3**5 * 5**3 * 7**2 * 11 * 13 + 1
        while not is_prime(p):
            p += 2 * 3 * 5 * 7 * 11 * 13
        # ... and a safe prime q = 2r + 1 so that q - 1 is NOT smooth; otherwise
        # both primes fall out together and the gcd is n itself.
        r = next_prime(5 * 10**9)
        while not is_prime(2 * r + 1):
            r = next_prime(r)
        q = 2 * r + 1
    f = factorint(p * q, method=method)
    assert f == {min(p, q): 1, max(p, q): 1}


def test_errors():
    with pytest.raises(ValueError):
        factorint(0)
    with pytest.raises(TypeError):
        factorint(10.0)


def test_cli(capsys):
    assert main(["2**64+1", "--trace"]) == 0
    out = capsys.readouterr().out
    assert "274177 * 67280421310721" in out and "rho" in out
    assert main(["97", "91", "--isprime", "--json"]) == 0
    data = json.loads(capsys.readouterr().out)
    assert [d["prime"] for d in data] == [True, False]


def test_cli_parser_never_evaluates_names():
    assert _parse_int("1_000_003") == 1000003
    assert _parse_int("2^10 - 1") == 1023
    with pytest.raises(Exception):
        _parse_int("__import__('os')")
