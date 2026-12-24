"""Benchmark tables for quarticmono-lab (exact unless labelled float).

Run: python3 -m benchmarks.bench
"""

import time
from collections import Counter

from quarticmonolab.core import (
    census,
    heuristic_expected,
    predicted_r1_r3,
    sieve_survival,
    square_fib_indices,
    square_lucas_indices,
)


def table(title):
    print(f"\n== {title} ==")


def main():
    t0 = time.time()

    table("1. Census bound growth (j, r <= bound, r odd, c = +/-2)")
    for bound in (20, 50, 100, 200, 400, 1000, 2000):
        t = time.time()
        hits = census(bound, bound)
        print(f"bound={bound:5d} hits={len(hits):3d} "
              f"max_j={max(j for j, _, _, _ in hits)} "
              f"max_r={max(r for _, r, _, _ in hits)} "
              f"({time.time() - t:.1f}s)")

    hits = census(400, 400)
    table("2. The 17 triples (j, r, s, q) with L_j*F_r + 2s*F_j = q^2")
    for j, r, c, q in sorted(hits, key=lambda h: (h[1], h[0], h[2])):
        print(f"j={j:2d} r={r:2d} s={c // 2:+d} q={q:3d} q^2={q * q}")

    table("3. r=1 and r=3 reduce to square Fibonacci numbers")
    sq = square_fib_indices(200)
    print(f"square Fibonacci indices <= 200: {sq}")
    predicted = predicted_r1_r3(sq)
    actual = {(j, r, c) for j, r, c, _ in hits if r in (1, 3)}
    print(f"predicted from identities: {len(predicted)}, "
          f"census r in {{1,3}}: {len(actual)}, equal: {predicted == actual}")

    table("4. Remaining hits with r >= 5, and counts by r (bound 400)")
    rest = [h for h in hits if h[1] >= 5]
    for j, r, c, q in sorted(rest):
        print(f"j={j:2d} r={r:2d} s={c // 2:+d} q={q}")
    print("counts by r:", dict(sorted(Counter(r for _, r, _, _ in hits).items())))

    table("5. Partitions of the 17 (three different 11/6 splits)")
    print("s = -1:", sum(1 for _, _, c, _ in hits if c < 0),
          " s = +1:", sum(1 for _, _, c, _ in hits if c > 0))
    print("r > 1:", sum(1 for _, r, _, _ in hits if r > 1),
          " r = 1:", sum(1 for _, r, _, _ in hits if r == 1))
    print("j odd:", sum(1 for j, _, _, _ in hits if j % 2),
          " j even:", sum(1 for j, _, _, _ in hits if not j % 2))
    print("(The abstract's conductor condition selects 11; which 11 is")
    print(" not stated in the abstract and is NOT identified here.)")

    table("6. Relaxation: r even (bound 200)")
    even = census(200, 200, r_odd=False)
    print(f"hits={len(even)}")
    for j, r, c, q in sorted(even):
        print(f"j={j:2d} r={r:2d} s={c // 2:+d} q={q}")

    table("7. Coefficient variants L_j*F_r + c*F_j, r odd (bound 200)")
    for c in range(-6, 7):
        h = census(200, 200, coefs=(c,))
        print(f"c={c:+d} hits={len(h):2d} "
              f"max_j={max((j for j, _, _, _ in h), default=0)} "
              f"max_r={max((r for _, r, _, _ in h), default=0)}")

    table("8. Modular sieve survival (residue classes mod Pisano period)")
    product = 1.0
    for m in (3, 4, 5, 7, 8, 11, 13, 16, 31, 61, 101):
        period, surviving, total = sieve_survival(m)
        frac = surviving / total
        product *= frac
        print(f"m={m:3d} period={period:3d} survival={surviving}/{total}"
              f" = {frac:.3f}")
    print(f"naive product of fractions (independence not claimed): "
          f"{product:.2e}")

    table("9. Heuristic expected hits vs actual, by bound (float)")
    for shell in (4, 8, 12, 16, 20, 30, 400):
        exp = heuristic_expected(shell, shell)
        act = sum(1 for j, r, _, _ in hits if j <= shell and r <= shell)
        print(f"j,r <= {shell:3d}: expected~{exp:6.2f} actual={act}")

    table("10. Square Fibonacci / Lucas indices (exact census)")
    print("F_i square, i <= 2000:", square_fib_indices(2000))
    print("L_i square, i <= 2000:", square_lucas_indices(2000))

    print(f"\ntotal benchmark time: {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
