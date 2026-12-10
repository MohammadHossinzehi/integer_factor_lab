"""Time every method on reproducible random inputs.

    python benchmarks/bench.py            # quick run, about a minute
    python benchmarks/bench.py --big      # adds 50 and 56 digit MPQS runs
"""

import random
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from factorlab import ecm, factorint, next_prime, pollard_rho_brent, quadratic_sieve  # noqa: E402
from factorlab.qs import QSStats  # noqa: E402

rng = random.Random(2026)


def rand_prime(d):
    return next_prime(rng.randrange(10 ** (d - 1), 10**d))


def timed(fn):
    t = time.perf_counter()
    r = fn()
    return r, time.perf_counter() - t


def main():
    big = "--big" in sys.argv
    print(f"{'method':<8}{'input':<34}{'ok':<5}{'seconds':>9}  notes")
    for d in (6, 8, 10, 11):
        p, q = rand_prime(d), rand_prime(40)
        f, dt = timed(lambda: pollard_rho_brent(p * q))
        print(f"{'rho':<8}{f'{d} digit factor of {d + 40} digits':<34}{str(f == p):<5}{dt:>9.3f}")
    for d, B1 in ((10, 2000), (12, 11000), (15, 50000)):
        p, q = rand_prime(d), rand_prime(40)
        f, dt = timed(lambda: ecm(p * q, B1=B1, curves=500, rng=random.Random(d)))
        print(f"{'ecm':<8}{f'{d} digit factor, B1={B1}':<34}{str(f == p):<5}{dt:>9.3f}")
    sizes = (20, 30, 40, 44) + ((50, 56) if big else ())
    for digits in sizes:
        p, q = rand_prime(digits // 2), rand_prime(digits - digits // 2)
        st = QSStats()
        f, dt = timed(lambda: quadratic_sieve(p * q, stats=st))
        note = (f"base={st.base_size} polys={st.polynomials} "
                f"full={st.full} from_partials={st.combined}")
        print(f"{'mpqs':<8}{f'{digits} digit balanced semiprime':<34}{str(f in (p, q)):<5}{dt:>9.3f}  {note}")
    f, dt = timed(lambda: factorint(2**128 + 1))
    print(f"{'auto':<8}{'Fermat F7 = 2**128 + 1':<34}{str(len(f) == 2):<5}{dt:>9.3f}")


if __name__ == "__main__":
    main()
