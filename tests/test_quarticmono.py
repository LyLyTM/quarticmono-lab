import unittest

from quarticmonolab.core import (
    census,
    fib_lucas_tables,
    heuristic_expected,
    pisano,
    predicted_r1_r3,
    sieve_survival,
    square_fib_indices,
    square_lucas_indices,
    square_root_or_none,
)

# The 17 triples (j, r, c=2s, q) found by exact census; the abstract of
# arXiv:2612.38379 states there are exactly seventeen in total.
EXPECTED_17 = [
    (1, 3, 2, 2), (1, 3, -2, 0), (1, 9, 2, 6), (2, 1, -2, 1),
    (2, 3, -2, 2), (2, 9, -2, 10), (3, 1, -2, 0), (3, 3, -2, 2),
    (3, 5, -2, 4), (4, 1, -2, 1), (5, 1, -2, 1), (8, 11, 2, 65),
    (9, 1, 2, 12), (11, 3, 2, 24), (12, 9, 2, 106), (13, 3, -2, 24),
    (15, 1, -2, 12),
]


class TestTables(unittest.TestCase):
    def test_fib_lucas_values(self):
        F, L = fib_lucas_tables(15)
        self.assertEqual(F[:11], [0, 1, 1, 2, 3, 5, 8, 13, 21, 34, 55])
        self.assertEqual(L[:11], [2, 1, 3, 4, 7, 11, 18, 29, 47, 76, 123])

    def test_identities(self):
        F, L = fib_lucas_tables(60)
        for j in range(3, 50):
            self.assertEqual(L[j] - 2 * F[j], F[j - 3])
        for j in range(1, 50):
            self.assertEqual(L[j] + 2 * F[j], F[j + 3])
            self.assertEqual(L[j] + F[j], 2 * F[j + 1])
            self.assertEqual(L[j] - F[j], 2 * F[j - 1])

    def test_product_identity(self):
        F, L = fib_lucas_tables(70)
        for j in range(1, 30):
            for r in range(1, 30):
                frj = F[r - j] if r >= j else (-1) ** (j - r + 1) * F[j - r]
                self.assertEqual(L[j] * F[r], F[j + r] + (-1) ** j * frj)

    def test_square_root(self):
        self.assertEqual(square_root_or_none(0), 0)
        self.assertEqual(square_root_or_none(144), 12)
        self.assertIsNone(square_root_or_none(145))
        self.assertIsNone(square_root_or_none(-4))


class TestCensus(unittest.TestCase):
    def test_seventeen_at_bound_400(self):
        hits = census(400, 400)
        self.assertEqual(sorted(hits), sorted(EXPECTED_17))

    def test_no_hits_beyond_small_indices(self):
        hits = census(400, 400)
        self.assertEqual(max(j for j, _, _, _ in hits), 15)
        self.assertEqual(max(r for _, r, _, _ in hits), 11)

    def test_each_hit_verifies(self):
        F, L = fib_lucas_tables(30)
        for j, r, c, q in EXPECTED_17:
            self.assertEqual(L[j] * F[r] + c * F[j], q * q)

    def test_r1_r3_explained_by_square_fibonacci(self):
        self.assertEqual(square_fib_indices(60), [0, 1, 2, 12])
        predicted = predicted_r1_r3([0, 1, 2, 12])
        actual = {(j, r, c) for j, r, c, _ in census(200, 3)}
        self.assertEqual(predicted, actual)
        self.assertEqual(len(actual), 12)

    def test_remaining_five_have_r_at_least_5(self):
        rest = [(j, r, c, q) for j, r, c, q in census(200, 200) if r >= 5]
        self.assertEqual(
            sorted(rest),
            sorted([(1, 9, 2, 6), (2, 9, -2, 10), (3, 5, -2, 4),
                    (8, 11, 2, 65), (12, 9, 2, 106)]),
        )

    def test_even_r_relaxation(self):
        hits = census(200, 200, r_odd=False)
        self.assertEqual(len(hits), 11)
        # r=2 has F_2 = F_1, so it mirrors the six r=1 hits.
        self.assertEqual(len([h for h in hits if h[1] == 2]), 6)
        self.assertIn((12, 12, 2, 216), hits)

    def test_coefficient_variants(self):
        counts = {c: len(census(200, 200, coefs=(c,))) for c in range(-6, 7)}
        self.assertEqual(counts[-2], 11)
        self.assertEqual(counts[2], 6)
        self.assertEqual(counts[0], 3)
        self.assertEqual(counts[5], 1)


class TestSieveAndHeuristic(unittest.TestCase):
    def test_pisano(self):
        self.assertEqual(pisano(5), 20)
        self.assertEqual(pisano(11), 10)
        self.assertEqual(pisano(16), 24)

    def test_survival_below_one(self):
        for m in (3, 5, 11, 16, 31):
            period, surviving, total = sieve_survival(m)
            self.assertGreater(total, 0)
            self.assertLess(surviving, total)

    def test_square_lucas(self):
        self.assertEqual(square_lucas_indices(30), [1, 3])

    def test_heuristic_converges_below_actual(self):
        # Random model predicts ~11.3 hits in total; reality has 17,
        # an excess concentrated at tiny indices.
        self.assertGreater(heuristic_expected(200, 200), 10.0)
        self.assertLess(heuristic_expected(200, 200), 13.0)
        self.assertLess(
            heuristic_expected(400, 400) - heuristic_expected(200, 200), 0.01
        )


if __name__ == "__main__":
    unittest.main()
