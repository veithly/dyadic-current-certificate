from collections import Counter
from fractions import Fraction
from random import Random
from unittest import TestCase
from dyadic_current_certificate import link_certificate, symmetric_flow


class DyadicTest(TestCase):
    def test_single(self):
        self.assertEqual(link_certificate(6, [(39, 12)]), (1, 12))
        self.assertEqual(symmetric_flow(6, [7]), (12, (7,), (1,)))

    def test_full_tree(self):
        for d in range(8):
            r, x, w = symmetric_flow(d, range(1 << d))
            self.assertEqual(r, 2 * (1 - Fraction(1, 1 << d)))
            self.assertEqual(link_certificate(d, zip(x, x), w), (1, r))

    def test_asymmetric_clustering(self):
        self.assertEqual(symmetric_flow(3, [0, 4, 6]),
                         (Fraction(12, 5), (0, 4, 6),
                          (Fraction(2, 5), Fraction(3, 10), Fraction(3, 10))))

    def test_exact_differential(self):
        rng = Random(9047)
        for _ in range(900):
            d = rng.randrange(10)
            ps = rng.sample(range(1 << d), rng.randrange(1, min(45, 1 << d)+1))
            qs = list(ps)
            rng.shuffle(qs)
            weights = [rng.randrange(-3, 7) for _ in ps]
            expected = 0
            for side in (ps, qs):
                for shift in range(d):
                    counts = Counter()
                    for p, w in zip(side, weights):
                        counts[p >> shift] += w
                    expected += sum(w*w for w in counts.values())
            self.assertEqual(link_certificate(d, zip(ps, qs), weights),
                             (sum(weights), expected))
            r, p, w = symmetric_flow(d, ps)
            self.assertEqual(link_certificate(d, zip(p, p), w), (1, r))

    def test_input_rejection(self):
        for d, links in [(-1, []), (3, [(1, 8)]), (1, [(0, -1)])]:
            with self.assertRaises(ValueError):
                link_certificate(d, links)
        with self.assertRaises(TypeError):
            link_certificate(1, [(0, 1)], [0.5])
        with self.assertRaises(ValueError):
            symmetric_flow(2, [1, 1])
