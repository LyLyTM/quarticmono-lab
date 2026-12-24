"""Exact census for L_j*F_r + 2*s*F_j being a perfect square.

Motivated by the abstract of arXiv:2612.38379 (Junyu Lu, submitted
23/12/2026), which states there are exactly seventeen triples
(j, r, s) with j, r positive, r odd, s = +/-1 for which
L_j*F_r + 2*s*F_j is a square (L, F = Lucas, Fibonacci), and that a
conductor condition selects eleven of them.  This lab only read the
abstract: it does not reproduce the proof or the conductor condition.
It censuses the Diophantine condition exactly with big integers,
explains the r = 1 and r = 3 families through square Fibonacci
numbers, and probes relaxations (even r, other coefficients) and the
modular sieve behind Jacobi-symbol periodicity arguments.

Standard library only.  All census results are exact (math.isqrt on
arbitrary-precision integers); floats appear only in the heuristic
expected-count table.
"""

from math import isqrt, sqrt

PHI = (1.0 + sqrt(5.0)) / 2.0


def fib_lucas_tables(n):
    """Return (F, L) lists with F[0..n+1], L[0..n] exact."""
    F = [0] * (n + 2)
    if n + 1 >= 1:
        F[1] = 1
    for i in range(2, n + 2):
        F[i] = F[i - 1] + F[i - 2]
    L = [2] + [F[i - 1] + F[i + 1] for i in range(1, n + 1)]
    return F, L


def square_root_or_none(v):
    """Exact integer square root if v is a square >= 0, else None."""
    if v < 0:
        return None
    q = isqrt(v)
    return q if q * q == v else None


def census(jmax, rmax, r_odd=True, coefs=(2, -2)):
    """All (j, r, c, q) with 1<=j<=jmax, 1<=r<=rmax (r odd if asked),
    c in coefs, and L_j*F_r + c*F_j = q^2 exactly.

    The abstract's condition is coefs=(2, -2), r_odd=True (c = 2*s).
    """
    F, L = fib_lucas_tables(max(jmax, rmax) + 2)
    hits = []
    r_values = range(1, rmax + 1, 2) if r_odd else range(2, rmax + 1, 2)
    for j in range(1, jmax + 1):
        Lj, Fj = L[j], F[j]
        for r in r_values:
            base = Lj * F[r]
            for c in coefs:
                q = square_root_or_none(base + c * Fj)
                if q is not None:
                    hits.append((j, r, c, q))
    return hits


def square_fib_indices(n):
    """Indices i <= n with F_i a perfect square (exact)."""
    F, _ = fib_lucas_tables(n + 2)
    return [i for i in range(n + 1) if square_root_or_none(F[i]) is not None]


def square_lucas_indices(n):
    """Indices i <= n with L_i a perfect square (exact)."""
    _, L = fib_lucas_tables(n + 2)
    return [i for i in range(n + 1) if square_root_or_none(L[i]) is not None]


def predicted_r1_r3(square_indices):
    """Hits with r in {1, 3} predicted from square Fibonacci indices.

    Identities (verified in tests):
      r=1, s=-1: L_j - 2F_j = F_{j-3}        (j >= 3; j=2 gives 1)
      r=1, s=+1: L_j + 2F_j = F_{j+3}
      r=3, s=+1: 2L_j + 2F_j = 4F_{j+1}
      r=3, s=-1: 2L_j - 2F_j = 4F_{j-1}
    So each case is a square iff the named Fibonacci number is.
    Returns set of (j, r, c) with c = 2s, j >= 1.
    """
    out = set()
    for i in square_indices:
        # r=1, s=-1: j-3 = i, plus the boundary j=2 (value 1)
        if i + 3 >= 1:
            out.add((i + 3, 1, -2))
        out.add((2, 1, -2))
        # r=1, s=+1: j+3 = i
        if i - 3 >= 1:
            out.add((i - 3, 1, 2))
        # r=3, s=+1: j+1 = i
        if i - 1 >= 1:
            out.add((i - 1, 3, 2))
        # r=3, s=-1: j-1 = i
        if i + 1 >= 1:
            out.add((i + 1, 3, -2))
    return out


def pisano(m):
    """Pisano period of the Fibonacci sequence modulo m."""
    a, b = 0, 1 % m
    for i in range(1, 6 * m * m + 2):
        a, b = b, (a + b) % m
        if a == 0 and b == 1 % m:
            return i
    raise ValueError("period not found")


def sieve_survival(m):
    """Fraction of residue classes (j, r odd, s) mod Pisano(m) for which
    L_j*F_r + 2*s*F_j is a quadratic residue (or 0) modulo m.

    A square must survive every modulus; the survival fraction is the
    density a Jacobi-symbol periodicity argument can exploit.
    Returns (period, surviving, total).
    """
    P = pisano(m)
    Fm = [0] * (P + 2)
    Fm[1] = 1 % m
    for i in range(2, P + 2):
        Fm[i] = (Fm[i - 1] + Fm[i - 2]) % m
    squares = {(x * x) % m for x in range(m)}
    surviving = total = 0
    for j in range(P):
        Lj = (2 % m) if j == 0 else (Fm[j - 1] + Fm[j + 1]) % m
        for r in range(P):
            if r % 2 == 0:
                continue
            for s in (1, -1):
                total += 1
                if (Lj * Fm[r] + 2 * s * Fm[j]) % m in squares:
                    surviving += 1
    return P, surviving, total


def heuristic_expected(jmax, rmax):
    """Random-model expected number of hits (both signs) with
    1<=j<=jmax, r odd <=rmax: sum of 1/(2*sqrt(v)) with
    v ~ phi^(j+r)/sqrt(5), the local density of squares near v.
    Float heuristic only -- not a bound."""
    total = 0.0
    for j in range(1, jmax + 1):
        for r in range(1, rmax + 1, 2):
            v = PHI ** (j + r) / sqrt(5.0)
            total += 2.0 / (2.0 * sqrt(v))
    return total
