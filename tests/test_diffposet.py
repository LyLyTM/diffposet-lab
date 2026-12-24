import math
import unittest
from fractions import Fraction

from diffposetlab.core import (
    backward_differences, bound_slack, chain_counts,
    complete_bipartite_layers, down_degree_profile, du_minus_ud, extensions,
    family_rank_sizes, fibonacci_layers, fibonacci_rank_sizes,
    is_r_differential, partition_numbers, product_layers, stated_bound,
    strict_partition_layers, truncation_tree, young_layers,
)


class RankSizes(unittest.TestCase):
    def test_partitions(self):
        self.assertEqual(partition_numbers(10),
                         [1, 1, 2, 3, 5, 7, 11, 15, 22, 30, 42])

    def test_fibonacci_sizes(self):
        self.assertEqual(fibonacci_rank_sizes(1, 8),
                         [1, 1, 2, 3, 5, 8, 13, 21, 34])
        self.assertEqual(fibonacci_rank_sizes(2, 6),
                         [1, 2, 5, 12, 29, 70, 169])
        self.assertEqual(fibonacci_rank_sizes(3, 5),
                         [1, 3, 10, 33, 109, 360])

    def test_product_sizes(self):
        yy, r = family_rank_sizes(('Y', 'Y'), 6)
        self.assertEqual((yy, r), ([1, 2, 5, 10, 20, 36, 65], 2))
        yz, r = family_rank_sizes(('Y', ('Z', 1)), 6)
        self.assertEqual((yz, r), ([1, 2, 5, 10, 20, 37, 68], 2))

    def test_backward_differences(self):
        p = partition_numbers(8)
        self.assertEqual(backward_differences(p, 1),
                         [1, 0, 1, 1, 2, 2, 4, 4, 7])
        # Delta^k of Z(1) rank sizes is F_{n-2k+1} for n >= 2k
        z = fibonacci_rank_sizes(1, 30)
        d2 = backward_differences(z, 2)
        for n in range(4, 31):
            self.assertEqual(d2[n], z[n - 4] if n >= 4 else None)


class OperatorIdentity(unittest.TestCase):
    def test_young_is_1_differential(self):
        self.assertTrue(is_r_differential(young_layers(8), 1))

    def test_fibonacci_is_r_differential(self):
        for r in (1, 2, 3):
            self.assertTrue(is_r_differential(fibonacci_layers(r, 7), r))

    def test_products_add_r(self):
        yy = product_layers(young_layers(6), young_layers(6))
        self.assertTrue(is_r_differential(yy, 2))
        yz2 = product_layers(young_layers(5), fibonacci_layers(2, 5))
        self.assertTrue(is_r_differential(yz2, 3))

    def test_chain_square_identity(self):
        # sum_{x in rank n} e(x)^2 = r^n n!
        for layers, r in [(young_layers(8), 1),
                          (fibonacci_layers(2, 7), 2),
                          (product_layers(young_layers(6),
                                          fibonacci_layers(1, 6)), 2)]:
            e = chain_counts(layers)
            for n in range(len(layers) - 1):
                self.assertEqual(sum(x * x for x in e[n]),
                                 r ** n * math.factorial(n))

    def test_down_degree_profiles_diverge_at_rank_5(self):
        y = young_layers(6)
        z = fibonacci_layers(1, 6)
        for n in range(5):
            self.assertEqual(down_degree_profile(y, n),
                             down_degree_profile(z, n))
        self.assertNotEqual(down_degree_profile(y, 5),
                            down_degree_profile(z, 5))


class StatedBound(unittest.TestCase):
    def test_bound_values(self):
        self.assertEqual(stated_bound(1, 1, 2), Fraction(1, 2))
        self.assertEqual(stated_bound(2, 2, 5), Fraction(1, 1))
        self.assertEqual(stated_bound(1, 3, 11), Fraction(7, 16))

    def test_no_violations_on_classical_examples(self):
        for name in ['Y', ('Z', 1), ('Z', 2), ('Z', 3), ('Y', 'Y'),
                     ('Y', ('Z', 1)), (('Z', 1), ('Z', 1)),
                     ('Y', 'Y', 'Y')]:
            p, r = family_rank_sizes(name, 200)
            for k in range(r + 1):
                for d in (1, 2, 3, 5, 8):
                    best, _, violations = bound_slack(p, r, k, d, 200)
                    self.assertEqual(violations, 0, (name, k, d))
                    self.assertGreater(best, 1, (name, k, d))

    def test_slack_grows_with_d_for_young(self):
        p, r = family_rank_sizes('Y', 200)
        ratios = [bound_slack(p, r, 1, d, 200)[0] for d in (1, 2, 3, 5, 8)]
        self.assertEqual(ratios, sorted(ratios))
        self.assertEqual(ratios[0], 2)   # attained at n=2
        self.assertEqual(ratios[1], 8)   # attained at n=5

    def test_k_above_r_fails_for_young(self):
        p = partition_numbers(300)
        d3 = backward_differences(p, 3)
        negatives = [n for n in range(301) if d3[n] < 0]
        self.assertEqual(negatives[-1], 25)
        self.assertTrue(all(n % 2 == 1 for n in negatives))

    def test_k_above_r_holds_for_fibonacci(self):
        z = fibonacci_rank_sizes(1, 60)
        for k in (2, 3, 4):
            d = backward_differences(z, k)
            self.assertTrue(all(d[n] > 0 for n in range(2 * k, 61)))


class WeakenedHypotheses(unittest.TestCase):
    def test_diagonal_only_linear_growth(self):
        sizes = [1, 1]
        for _ in range(12):
            sizes.append(sizes[-2] + 1)
        layers = complete_bipartite_layers(sizes)
        mat = du_minus_ud(layers, 5)
        self.assertEqual(mat[(0, 0)], 1)   # diagonal condition holds
        self.assertEqual(mat[(0, 1)], 1)   # off-diagonal does not vanish
        d2 = backward_differences(sizes, 2)
        self.assertTrue(any(v < 0 for v in d2[4:]))  # bound would fail

    def test_strict_partitions_off_diagonal_only(self):
        sp = strict_partition_layers(9)
        self.assertEqual([len(l) for l in sp[:8]],
                         [1, 1, 1, 2, 2, 3, 4, 5])
        for n in range(1, 7):
            mat = du_minus_ud(sp, n)
            off = [v for (x, y), v in mat.items() if x != y]
            self.assertTrue(all(v == 0 for v in off))
            diag = {mat[(x, x)] for x in range(len(sp[n]))}
            self.assertEqual(diag, {0, 1} if n >= 3 else diag)


class Extensions(unittest.TestCase):
    def test_unique_until_rank_4(self):
        for n in (1, 2, 3):
            sols = extensions(young_layers(n), 1)
            self.assertEqual(len(sols), 1)
            self.assertEqual(len(sols[0]), [2, 3, 5][n - 1])

    def test_two_extensions_at_rank_5(self):
        sols = extensions(young_layers(4), 1)
        self.assertEqual(sorted(len(s) for s in sols), [7, 8])

    def test_truncation_tree_to_rank_5(self):
        levels = truncation_tree(1, 5)
        counts = [len(frontier) for frontier in levels]
        self.assertEqual(counts, [1, 1, 1, 1, 1, 2])
        size_seqs = sorted(tuple(len(l) for l in layers)
                           for layers in levels[5])
        self.assertEqual(size_seqs,
                         [(1, 1, 2, 3, 5, 7), (1, 1, 2, 3, 5, 8)])


if __name__ == '__main__':
    unittest.main()
