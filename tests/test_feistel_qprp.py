import random
import unittest
from fractions import Fraction
from itertools import permutations, product

from feistel_qprp_lab import (
    adaptive_two_query_advantage,
    all_round_functions,
    collision_probability,
    derivative_collision_analytic,
    derivative_collision_probability,
    derivative_values,
    feistel,
    feistel_inverse,
    min_half_bits_for_bound,
    nonadaptive_advantage,
    paper_bound_qprp,
    paper_bound_qsprp,
    permutation_distribution_b1,
    random_function_simon_expected,
    random_perm_derivative_collision,
    random_perm_distribution,
    random_perm_simon_expected,
    simon_expected_probabilities,
    simon_sample_distribution,
    transcript_distribution,
    tv_distance,
)


def brute_transcript(b, r, queries):
    """Transcript distribution by enumerating all round-function tuples."""
    counts = {}
    funcs = all_round_functions(b)
    for tup in product(funcs, repeat=r):
        answers = []
        for direction, block in queries:
            if direction == "F":
                answers.append(feistel(block, tup))
            else:
                answers.append(feistel_inverse(block, tup))
        key = tuple(answers)
        counts[key] = counts.get(key, 0) + 1
    total = sum(counts.values())
    return {k: Fraction(v, total) for k, v in counts.items()}


class TestFeistelBasics(unittest.TestCase):
    def test_inverse_roundtrip(self):
        rng = random.Random(42)
        for b in (1, 2, 3, 4):
            n = 1 << b
            for r in range(1, 8):
                fs = [tuple(rng.randrange(n) for _ in range(n))
                      for _ in range(r)]
                for L in range(n):
                    for R in range(n):
                        self.assertEqual(
                            feistel_inverse(feistel((L, R), fs), fs), (L, R))

    def test_one_round_formula(self):
        f = (2, 0, 3, 1)
        self.assertEqual(feistel((1, 2), [f]), (2, 1 ^ 3))

    def test_permutation_b1_support_and_tv(self):
        uniform = {tuple((x // 2, x % 2) for x in perm): Fraction(1, 24)
                   for perm in permutations(range(4))}
        expected = {1: (4, Fraction(5, 6)), 2: (16, Fraction(1, 3)),
                    3: (24, Fraction(1, 6)), 4: (24, Fraction(1, 12)),
                    5: (24, Fraction(1, 24)), 6: (24, Fraction(1, 48))}
        for r, (support, tv) in expected.items():
            dist = permutation_distribution_b1(r)
            self.assertEqual(len(dist), support)
            self.assertEqual(tv_distance(dist, uniform), tv)
            self.assertEqual(sum(dist.values()), 1)


class TestTranscriptDP(unittest.TestCase):
    def test_forward_matches_brute_b2(self):
        queries = [("F", (0, 0)), ("F", (1, 0))]
        for r in (1, 2, 3):
            self.assertEqual(transcript_distribution(2, r, queries),
                             brute_transcript(2, r, queries))

    def test_mixed_matches_brute_b2(self):
        queries = [("F", (0, 0)), ("I", (0, 0))]
        for r in (1, 2):
            self.assertEqual(transcript_distribution(2, r, queries),
                             brute_transcript(2, r, queries))

    def test_mixed_matches_brute_b1(self):
        queries = [("F", (0, 0)), ("F", (1, 0)), ("I", (0, 1))]
        for r in (2, 3, 4):
            self.assertEqual(transcript_distribution(1, r, queries),
                             brute_transcript(1, r, queries))

    def test_inverse_only_matches_brute_b1(self):
        queries = [("I", (0, 0)), ("I", (1, 0))]
        for r in (1, 2, 3):
            self.assertEqual(transcript_distribution(1, r, queries),
                             brute_transcript(1, r, queries))

    def test_repeated_query_forced(self):
        dist = transcript_distribution(2, 3, [("F", (1, 2)), ("F", (1, 2))])
        for answers in dist:
            self.assertEqual(answers[0], answers[1])

    def test_single_query_uniform_from_r2(self):
        for r in (2, 3, 4, 5):
            dist = transcript_distribution(2, r, [("F", (0, 0))])
            self.assertEqual(len(dist), 16)
            self.assertTrue(all(p == Fraction(1, 16)
                                for p in dist.values()))


class TestRandomPermutation(unittest.TestCase):
    def test_forward_distinct_uniform_injective(self):
        dist = random_perm_distribution(2, [("F", (0, 0)), ("F", (1, 0))])
        self.assertEqual(len(dist), 16 * 15)
        self.assertTrue(all(p == Fraction(1, 240) for p in dist.values()))

    def test_mixed_explicit_probabilities(self):
        # p(x0)=y, p^-1(u)=z: if z=x0 then y=u with prob 1/M;
        # else y != u with prob 1/(M(M-1))
        dist = random_perm_distribution(2, [("F", (0, 0)), ("I", (1, 1))])
        self.assertEqual(dist[((1, 1), (0, 0))], Fraction(1, 16))
        self.assertEqual(dist[((0, 0), (1, 0))], Fraction(1, 240))
        self.assertNotIn(((0, 0), (0, 0)), dist)
        self.assertEqual(sum(dist.values()), 1)


class TestAdvantages(unittest.TestCase):
    def test_q2_tv_values_b2(self):
        queries = [("F", (0, 0)), ("F", (1, 0))]
        expected = [Fraction(59, 60), Fraction(11, 15), Fraction(11, 60),
                    Fraction(41, 240), Fraction(41, 960), Fraction(161, 3840)]
        for r, want in enumerate(expected, start=1):
            self.assertEqual(nonadaptive_advantage(2, r, queries), want)

    def test_q2_tv_values_b3(self):
        queries = [("F", (0, 0)), ("F", (1, 0))]
        self.assertEqual(nonadaptive_advantage(3, 3, queries),
                         Fraction(55, 504))
        self.assertEqual(nonadaptive_advantage(3, 4, queries),
                         Fraction(433, 4032))
        self.assertEqual(nonadaptive_advantage(3, 5, queries),
                         Fraction(433, 32256))

    def test_mixed_tv_values_b2(self):
        mixed2 = [("F", (0, 0)), ("I", (0, 0))]
        self.assertEqual(nonadaptive_advantage(2, 3, mixed2),
                         Fraction(13, 80))
        self.assertEqual(nonadaptive_advantage(2, 4, mixed2),
                         Fraction(41, 640))
        mixed3 = [("F", (0, 0)), ("F", (1, 0)), ("I", (0, 0))]
        self.assertEqual(nonadaptive_advantage(2, 4, mixed3),
                         Fraction(1839, 8960))

    def test_adaptive_two_query_equals_nonadaptive_b2(self):
        queries = [("F", (0, 0)), ("F", (1, 0))]
        for r in (2, 3, 4, 5):
            want = nonadaptive_advantage(2, r, queries)
            self.assertEqual(adaptive_two_query_advantage(2, r), want)
            self.assertEqual(
                adaptive_two_query_advantage(2, r, second_direction="I"),
                want)

    def test_left_half_collision(self):
        queries = [("F", (0, 0)), ("F", (1, 0))]
        dist = transcript_distribution(2, 3, queries)
        rp = random_perm_distribution(2, queries)
        # random permutation: left halves collide with prob (N-1)/(M-1)
        self.assertEqual(collision_probability(rp, 0, 1), Fraction(3, 15))
        self.assertGreater(collision_probability(dist, 0, 1),
                           collision_probability(rp, 0, 1))


class TestDerivativeSimon(unittest.TestCase):
    def test_three_round_period_identity(self):
        rng = random.Random(7)
        for b in (2, 3, 4):
            n = 1 << b
            for _ in range(50):
                fs = [tuple(rng.randrange(n) for _ in range(n))
                      for _ in range(3)]
                g = derivative_values(b, 3, fs)
                s1 = fs[0][0] ^ fs[0][1]
                for x in range(n):
                    self.assertEqual(g[x], g[x ^ s1])

    def test_derivative_collision_analytic_vs_dp(self):
        for r in (1, 2, 3, 4):
            self.assertEqual(derivative_collision_analytic(2, r, 1),
                             derivative_collision_probability(2, r, 1))
        self.assertEqual(derivative_collision_analytic(3, 3, 1),
                         Fraction(11, 32))
        self.assertEqual(derivative_collision_analytic(3, 4, 1),
                         Fraction(1703, 8192))
        self.assertEqual(derivative_collision_analytic(4, 3, 1),
                         Fraction(23, 128))

    def test_derivative_collision_dp_r5_r6(self):
        self.assertEqual(derivative_collision_probability(2, 5, 1),
                         Fraction(3245, 8192))
        self.assertEqual(derivative_collision_probability(2, 6, 1),
                         Fraction(89815, 262144))

    def test_simon_distribution_periodic_g(self):
        # g with exact period s=1, two-to-one: samples uniform on s-perp
        g = (0, 0, 1, 1)
        dist = simon_sample_distribution(g, 2)
        self.assertEqual(dist[0], Fraction(1, 2))
        self.assertEqual(dist[2], Fraction(1, 2))
        self.assertEqual(dist[1], 0)
        self.assertEqual(dist[3], 0)

    def test_simon_expected_vs_representative_enumeration(self):
        for b in (2, 3):
            n = 1 << b
            avg = {}
            for s1 in range(n):
                sub = {}
                if s1 == 0:
                    sub = simon_sample_distribution(tuple([1] * n), b)
                else:
                    reps, seen = [], set()
                    for x in range(n):
                        if x not in seen:
                            reps.append(x)
                            seen.add(x)
                            seen.add(x ^ s1)
                    count = 0
                    for vals in product(range(n), repeat=len(reps)):
                        g = [0] * n
                        for rep, v in zip(reps, vals):
                            g[rep] = v
                            g[rep ^ s1] = v
                        for y, p in simon_sample_distribution(
                                tuple(g), b).items():
                            sub[y] = sub.get(y, Fraction(0)) + p
                        count += 1
                    sub = {y: p / count for y, p in sub.items()}
                for y, p in sub.items():
                    avg[y] = avg.get(y, Fraction(0)) + p / n
            p0, p_nonzero = simon_expected_probabilities(b)
            self.assertEqual(avg[0], p0)
            self.assertEqual(avg[1], p_nonzero)

    def test_simon_baselines(self):
        self.assertEqual(simon_expected_probabilities(3),
                         (Fraction(109, 256), Fraction(21, 256)))
        self.assertEqual(random_function_simon_expected(3),
                         (Fraction(15, 64), Fraction(7, 64)))
        self.assertEqual(random_perm_simon_expected(3),
                         (Fraction(43, 183), Fraction(20, 183)))
        # Feistel derivative gives y=0 far more often than baselines
        self.assertGreater(simon_expected_probabilities(3)[0],
                           random_perm_simon_expected(3)[0])

    def test_random_perm_derivative_collision_b1_brute(self):
        # enumerate all perms of 4 blocks, g(x)=L(x,0)^L(x,1), s=1
        blocks = [(0, 0), (0, 1), (1, 0), (1, 1)]
        favourable = total = 0
        for perm in permutations(blocks):
            p = dict(zip(blocks, perm))
            g = [p[(x, 0)][0] ^ p[(x, 1)][0] for x in range(2)]
            total += 1
            if g[0] == g[1]:
                favourable += 1
        self.assertEqual(Fraction(favourable, total),
                         random_perm_derivative_collision(1))
        self.assertEqual(random_perm_derivative_collision(2),
                         Fraction(17, 65))
        self.assertEqual(random_perm_derivative_collision(3),
                         Fraction(23, 183))


class TestPaperBounds(unittest.TestCase):
    def test_bound_values(self):
        self.assertAlmostEqual(paper_bound_qprp(64, 1), 8000 / 2 ** 32)
        self.assertAlmostEqual(paper_bound_qsprp(64, 10), 10400 / 2 ** 32)

    def test_min_half_bits(self):
        self.assertEqual(min_half_bits_for_bound(1, 1.0), 26)
        self.assertEqual(min_half_bits_for_bound(1, 0.5), 28)
        self.assertEqual(min_half_bits_for_bound(1, 1.0, strong=True), 14)
        self.assertEqual(min_half_bits_for_bound(1000, 0.5), 82)
        self.assertEqual(min_half_bits_for_bound(1000, 0.5, strong=True), 56)

    def test_bounds_vacuous_at_lab_sizes(self):
        for b in (1, 2, 3):
            self.assertGreater(paper_bound_qprp(b, 1), 1)
            self.assertGreater(paper_bound_qsprp(b, 1), 1)


if __name__ == "__main__":
    unittest.main()
