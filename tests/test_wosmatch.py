import itertools
import random
import unittest
from fractions import Fraction as F

from wosmatch.core import (
    FINAL,
    FREE,
    Instance,
    balance_policy,
    bound_fluid_lp,
    bound_per_arrival_max,
    bound_per_offline_max,
    evaluate_policy,
    greedy_gain_policy,
    independent_scenarios,
    max_weight_matching,
    offline_expected,
    offline_expected_scenarios,
    online_optimal,
    online_optimal_scenarios,
    optimal_policy,
    random_policy,
    repeated,
    threshold_policy,
)


def random_instances(count=120, seed=3):
    rng = random.Random(seed)
    out = []
    for _ in range(count):
        n = rng.choice([1, 2, 3])
        T = rng.choice([1, 2, 3, 4, 5])
        arr = [(F(rng.randint(0, 4), 4),
                tuple(rng.choice([0, 1, 2, 3, 5]) for _ in range(n)))
               for _ in range(T)]
        out.append(Instance(n, arr))
    return out


class TestMatching(unittest.TestCase):
    def test_max_weight_matching(self):
        self.assertEqual(max_weight_matching(2, [(5, 5), (5, 0)]), F(10))
        self.assertEqual(max_weight_matching(2, [(1, 100), (100, 1)]), F(200))
        self.assertEqual(max_weight_matching(3, [(0, 0, 0)]), F(0))
        self.assertEqual(max_weight_matching(1, [(3,), (7,), (5,)]), F(7))

    def test_offline_expected_simple(self):
        inst = Instance(1, [(1, (1,)), (F(1, 2), (4,))])
        self.assertEqual(offline_expected(inst), F(5, 2))


class TestOnlineOptimal(unittest.TestCase):
    def test_light_then_heavy_frontier(self):
        for W in (2, 4, 10, 100):
            inst = Instance(1, [(1, (1,)), (F(1, W), (W,))])
            self.assertEqual(online_optimal(inst, FREE), offline_expected(inst))
            self.assertEqual(online_optimal(inst, FINAL), F(1))

    def test_free_dominates_final_and_bounded_by_offline(self):
        for inst in random_instances():
            off = offline_expected(inst)
            self.assertGreaterEqual(online_optimal(inst, FREE),
                                    online_optimal(inst, FINAL))
            self.assertLessEqual(online_optimal(inst, FREE), off)

    def test_unit_weights_disposal_useless(self):
        # replacement requires strictly heavier, so unit weights: free==final
        rng = random.Random(11)
        for _ in range(60):
            n = rng.choice([2, 3])
            arr = [(F(rng.randint(1, 4), 4),
                    tuple(rng.choice([0, 1]) for _ in range(n)))
                   for _ in range(5)]
            inst = Instance(n, arr)
            self.assertEqual(online_optimal(inst, FREE),
                             online_optimal(inst, FINAL))

    def test_optimal_policy_achieves_optimal(self):
        for inst in random_instances(40):
            for mode in (FREE, FINAL):
                self.assertEqual(
                    evaluate_policy(inst, mode, optimal_policy(inst, mode)),
                    online_optimal(inst, mode))

    def test_policies_never_beat_optimal(self):
        for inst in random_instances(60):
            for mode in (FREE, FINAL):
                opt = online_optimal(inst, mode)
                for pol in (greedy_gain_policy, balance_policy, random_policy,
                            threshold_policy(F(1, 2))):
                    self.assertLessEqual(evaluate_policy(inst, mode, pol), opt)


class TestBounds(unittest.TestCase):
    def test_bounds_are_valid(self):
        for inst in random_instances():
            off = offline_expected(inst)
            self.assertGreaterEqual(bound_fluid_lp(inst), off)
            self.assertGreaterEqual(bound_per_offline_max(inst), off)
            self.assertGreaterEqual(bound_per_arrival_max(inst), off)

    def test_fluid_lp_tight_single_offline(self):
        inst = Instance(1, [(1, (1,)), (F(1, 4), (4,))])
        self.assertEqual(bound_fluid_lp(inst), offline_expected(inst))

    def test_per_offline_max_exact_value(self):
        inst = Instance(1, [(1, (1,)), (F(1, 2), (4,))])
        self.assertEqual(bound_per_offline_max(inst), F(5, 2))


class TestScenarios(unittest.TestCase):
    def test_independent_scenarios_match(self):
        for inst in random_instances(30):
            scen = independent_scenarios(inst)
            self.assertEqual(offline_expected_scenarios(inst, scen),
                             offline_expected(inst))
            for mode in (FREE, FINAL):
                self.assertEqual(online_optimal_scenarios(inst, mode, scen),
                                 online_optimal(inst, mode))

    def test_correlation_same_marginals(self):
        inst = Instance(2, [(F(1, 2), (1, 1)), (F(1, 2), (4, 0)),
                            (F(1, 2), (0, 4))])
        aon = [(F(1, 2), frozenset({0, 1, 2})), (F(1, 2), frozenset())]
        off = offline_expected_scenarios(inst, aon)
        self.assertEqual(off, F(4))
        self.assertEqual(online_optimal_scenarios(inst, FINAL, aon), off)


class TestPolicies(unittest.TestCase):
    def test_greedy_trap_balance_wins(self):
        trap = Instance(2, [(1, (5, 5)), (1, (5, 0))])
        self.assertEqual(evaluate_policy(trap, FINAL, greedy_gain_policy), F(5))
        self.assertEqual(evaluate_policy(trap, FINAL, balance_policy), F(10))
        self.assertEqual(online_optimal(trap, FINAL), F(10))

    def test_threshold_optimal_final_harmful_free(self):
        types = [(F(1, 2), (1, 1)), (F(1, 4), (4, 0)), (F(1, 4), (0, 4))]
        inst = repeated(types, 3)
        pol = threshold_policy(F(1, 2))
        self.assertEqual(evaluate_policy(inst, FINAL, pol),
                         online_optimal(inst, FINAL))
        self.assertLess(evaluate_policy(inst, FREE, pol),
                        online_optimal(inst, FREE))

    def test_misestimate_free_robust_final_fragile(self):
        true = Instance(1, [(1, (1,)), (F(1, 2), (4,))])
        believed = Instance(1, [(1, (1,)), (F(1, 20), (4,))])
        self.assertEqual(
            evaluate_policy(true, FREE, optimal_policy(believed, FREE)),
            online_optimal(true, FREE))
        self.assertLess(
            evaluate_policy(true, FINAL, optimal_policy(believed, FINAL)),
            online_optimal(true, FINAL))

    def test_order_matters_final_not_free_here(self):
        base = [(F(1, 2), (4, 0)), (F(1, 2), (0, 4)), (1, (1, 1)), (1, (1, 1))]
        heavy_first = Instance(2, base)
        light_first = Instance(2, [base[2], base[3], base[0], base[1]])
        self.assertEqual(offline_expected(heavy_first),
                         offline_expected(light_first))
        self.assertGreater(online_optimal(heavy_first, FINAL),
                           online_optimal(light_first, FINAL))
        self.assertEqual(online_optimal(heavy_first, FREE),
                         online_optimal(light_first, FREE))


if __name__ == "__main__":
    unittest.main()
