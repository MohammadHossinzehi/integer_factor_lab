# integer_factor_lab

Integer factorisation from first principles in pure Python, with zero dependencies: Pollard rho, Pollard p−1 with a stage 2, Lenstra's elliptic curve method on Montgomery curves, and a multiple polynomial quadratic sieve with the large prime variation, fronted by a primality test that is a proof below 3.3 × 10²⁴ and Baillie PSW above it.

```
$ python -m factorlab "2**128+1" --trace
340282366920938463463374607431768211457 = 59649589127497217 * 5704689200685129054721    (0.867s)
              ecm: 340282366920938463463374607431768211457 -> 59649589127497217 * 5704689200685129054721
```

That is the seventh Fermat number. Morrison and Brillhart needed a mainframe and the continued fraction method to split it in 1970; here elliptic curves find its 17 digit factor in under a second on a laptop, in plain CPython.

## Why this exists

Factoring is where a lot of number theory stops being abstract. Each method in this repo exploits a different piece of structure, and the interesting engineering is in knowing which structure to bet on:

| Method | Finds p quickly when | Cost driven by |
| --- | --- | --- |
| Pollard rho (Brent) | p is small | √p multiplications |
| Pollard p−1 | p−1 is smooth | B1, B2, not the size of p |
| ECM (Suyama curves) | some random curve has a smooth order mod p | the size of p |
| MPQS | always | the size of n, not of p |

`factorint` runs them cheapest first, the same shape used by PARI, YAFU and msieve, and records which method produced each split so you can see the strategy at work.

I wanted something where every line is readable and every claim is tested against an oracle, rather than a wrapper over GMP.

## Quick start

Python 3.9 or newer, nothing to install.

```bash
git clone https://github.com/MohammadHossinzehi/integer_factor_lab
cd integer_factor_lab

python -m factorlab 600851475143
python -m factorlab "2**67-1" "2**64+1" --trace
python -m factorlab 1000000000000000003 --isprime
python -m factorlab 123456789012345678901 --method ecm --json

python -m pytest -q          # 135 tests, about 20 seconds
python benchmarks/bench.py   # timings for every method
```

As a library:

```python
from factorlab import factorint, is_prime, ecm, quadratic_sieve

factorint(2**67 - 1)        # {193707721: 1, 761838257287: 1}
factorint(-360)             # {-1: 1, 2: 3, 3: 2, 5: 1}
is_prime(2**521 - 1)        # True
```

## Measured performance

From `benchmarks/bench.py` on a single core, CPython 3.13:

| Task | Time |
| --- | --- |
| rho, 10 digit factor of a 50 digit number | 0.07 s |
| ECM, 15 digit factor of a 55 digit number (B1 = 50 000) | 0.6 s |
| MPQS, 30 digit balanced semiprime | 0.1 s |
| MPQS, 40 digit balanced semiprime | 1.3 s |
| MPQS, 44 digit balanced semiprime | 3.5 s |
| MPQS, 50 digit balanced semiprime | 14 s |
| MPQS, 56 digit balanced semiprime | 145 s |

Roughly half of all relations come from pairing partial relations through the large prime variation, which is why the sieve keeps up as long as it does.

## How it works

### Primality (`primality.py`)

Below 3317044064679887385961981 Miller Rabin with the first thirteen prime bases is deterministic, so `is_prime` is a proof there. Above that bound it runs BPSW: one base 2 strong test plus a strong Lucas test with Selfridge parameters. The two tests fail on disjoint families of composites, and no number is known to fool both.

The tests demonstrate that directly: the strong pseudoprimes to base 2 (2047, 3277, ...) pass Miller Rabin and fail Lucas, the strong Lucas pseudoprimes (5459, 5777, ...) do the opposite, and an exhaustive scan confirms the exact list of strong Lucas pseudoprimes below 60 000 matches OEIS A217255.

### Pollard rho (`rho.py`)

Brent's cycle detection with products of |x − y| batched 128 at a time, so a single gcd is paid per batch. If a batch overshoots to gcd = n it is replayed step by step instead of giving up.

### Pollard p−1 (`pm1.py`)

Stage 1 raises 2 to every prime power up to B1. Stage 2 walks primes in (B1, B2] by multiplying with precomputed powers for the gaps between consecutive primes; those gaps are small and even, so a tiny table covers millions of primes.

### ECM (`ecm.py`)

Montgomery curves in projective (X : Z) form, so the group law needs no y coordinate and no modular inversions. Curves come from Suyama's parametrisation, which guarantees 12 divides the group order. A test counts points on Suyama curves over small prime fields by brute force and checks both that guarantee and that the group order annihilates the starting point.

Stage 2 uses the baby step giant step pairing: for q = mD ± j, the point dies modulo p exactly when x(mD·P) = x(j·P), so the code multiplies up the cross products X·Z′ − X′·Z over all pairs hitting a prime and takes one gcd.

### MPQS (`qs.py`)

For each prime q with (N/q) = 1, set a = q², lift b with b² ≡ N (mod a) by Hensel, and sieve

g(x) = a·x² + 2b·x + c over x in [−M, M], where (a·x + b)² − N = a·g(x).

Since a is a perfect square, Y = (a·x + b)·q⁻¹ satisfies Y² ≡ g(x) (mod N). Picking a near √(2N)/M keeps |g(x)| below about M·√(N/2), and a fresh q gives a fresh polynomial whenever more relations are needed.

Values whose cofactor after the factor base is a single prime below 64·pmax become partial relations; two partials sharing that prime merge into a full one with the prime squared on the square side.

The linear algebra (`linalg.py`) is Gaussian elimination over GF(2) with Python ints as bit vectors, carrying a history bitmask per row so every row that reduces to zero is a dependency. The tests check every returned dependency really XORs to zero and that their count equals rows minus rank, against an independent rank computation.

### The pipeline (`factor.py`)

Trial division to 10 000, perfect power detection, then for each composite: short rho, p−1, MPQS straight away if the number has 30 digits or fewer, otherwise three ECM tiers (B1 = 2 000, 11 000, 50 000) before falling back to MPQS. Everything recurses until every piece is prime.

## Testing

Every method is tested against an oracle rather than against its own output:

* `is_prime` equals a sieve for every n up to 200 000; known pseudoprime families, Carmichael numbers and the 3.3 × 10²⁴ boundary case are rejected; Mersenne exponents are classified correctly up to 2¹²⁷⁹ − 1.
* `factorint` equals brute force trial division for every n below 20 000, and reproduces F6, F7, Cole's 2⁶⁷ − 1, perfect powers of large primes and random mixed products.
* Each method is fed numbers constructed to have a known answer: primes with smooth p−1 (with and without one large prime for stage 2), medium primes for ECM, balanced semiprimes for MPQS.
* Every sieve relation is reverified as Y² ≡ value (mod N), and the large prime variation must actually contribute.
* The CLI expression parser walks an AST whitelist and never calls `eval`; a test feeds it `__import__('os')` to make sure.

## Layout

```
factorlab/
  arith.py       sieve, Jacobi symbol, Tonelli Shanks, integer roots, perfect powers
  primality.py   Miller Rabin, strong Lucas, BPSW, next_prime
  rho.py         Pollard rho with Brent cycle detection
  pm1.py         Pollard p−1, stages 1 and 2
  ecm.py         Montgomery curve ECM with Suyama curves
  linalg.py      GF(2) Gaussian elimination
  qs.py          MPQS with large prime variation
  factor.py      the method pipeline and trace
  __main__.py    CLI
tests/           135 tests
benchmarks/      reproducible timings
```

## Limits and next steps

Pure Python sieving tops out somewhere in the high 50s of digits. The obvious upgrades are self initialising polynomials (SIQS) to make polynomial switches nearly free, block Lanczos in place of dense elimination, a Knuth Schroeppel multiplier, and a stage 2 for ECM based on fast polynomial arithmetic.

MIT licensed.
