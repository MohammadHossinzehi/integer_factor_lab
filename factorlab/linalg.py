"""Dense linear algebra over GF(2) with Python ints as bit vectors.

Each row is an int whose bit c is the parity of column c. Gaussian elimination
carries a companion "history" int per row recording which original rows were
XORed into it, so every row that reduces to zero yields a dependency for free.
"""

__all__ = ["left_nullspace", "rank"]


def left_nullspace(rows, ncols):
    """Return dependencies among ``rows``.

    Each dependency is a sorted list of row indices whose XOR is zero. The
    returned dependencies are linearly independent and span the full left
    nullspace, so there are exactly len(rows) - rank(rows) of them.
    """
    vecs = list(rows)
    hist = [1 << i for i in range(len(vecs))]
    used = [False] * len(vecs)
    for col in range(ncols):
        bit = 1 << col
        pivot = -1
        for i, v in enumerate(vecs):
            if not used[i] and v & bit:
                pivot = i
                break
        if pivot < 0:
            continue
        used[pivot] = True
        pv, ph = vecs[pivot], hist[pivot]
        for i, v in enumerate(vecs):
            if i != pivot and v & bit:
                vecs[i] = v ^ pv
                hist[i] ^= ph
    deps = []
    for v, h in zip(vecs, hist):
        if v == 0:
            deps.append([i for i in range(h.bit_length()) if h >> i & 1])
    return deps


def rank(rows, ncols):
    return len(rows) - len(left_nullspace(rows, ncols))
