"""Benchmarks for wosmatch-lab: 8 exact tables (Fraction arithmetic)."""

import itertools
import random
import statistics
import time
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
    greedy_weight_policy,
    independent_scenarios,
    offline_expected,
    offline_expected_scenarios,
    online_optimal,
    online_optimal_scenarios,
    optimal_policy,
    random_policy,
    repeated,
    threshold_policy,
)


def r(inst, value):
    return float(value / offline_expected(inst))


def table1_light_then_heavy():
    print("== 1. Light-then-heavy frontier (1 offline, q*W = 1) ==")
    print("   light w=1 certain, then heavy w=W with prob 1/W")
    for W in (2, 4, 10, 100):
        inst = Instance(1, [(1, (1,)), (F(1, W), (W,))])
        print(f"   W={W:4d} offline={float(offline_expected(inst)):.4f} "
              f"free ratio={r(inst, online_optimal(inst, FREE)):.4f} "
              f"final ratio={r(inst, online_optimal(inst, FINAL)):.4f}")
    print("   phase version: n light certain (all-connect), then n heavy")
    print("   targeted W=4 q=1/4")
    for n in (1, 2, 3, 4):
        arr = [(1, tuple([1] * n))] * n
        for u in range(n):
            w = [0] * n
            w[u] = 4
            arr.append((F(1, 4), tuple(w)))
        inst = Instance(n, arr)
        print(f"   n={n} offline={float(offline_expected(inst)):.4f} "
              f"free ratio={r(inst, online_optimal(inst, FREE)):.4f} "
              f"final ratio={r(inst, online_optimal(inst, FINAL)):.4f} "
              f"greedy-final={r(inst, evaluate_policy(inst, FINAL, greedy_gain_policy)):.4f}")


def census_instances(count=600, seed=7):
    rng = random.Random(seed)
    out = []
    for _ in range(count):
        n = rng.choice([2, 3])
        T = rng.choice([4, 5, 6])
        arr = [(F(rng.randint(1, 4), 4),
                tuple(rng.choice([0, 1, 1, 2, 3, 5]) for _ in range(n)))
               for _ in range(T)]
        inst = Instance(n, arr)
        if offline_expected(inst) > 0:
            out.append(inst)
    return out


def table2_census():
    print("== 2. Random census (600 instances, n=2-3, T=4-6, seed 7) ==")
    print("   ratios to E[offline optimum]; bounds are upper bounds (>=1)")
    rows = []
    for inst in census_instances():
        off = offline_expected(inst)
        d = {}
        for mode in (FREE, FINAL):
            d[mode] = online_optimal(inst, mode) / off
            d["greedy_" + mode] = evaluate_policy(inst, mode, greedy_gain_policy) / off
            d["bal_" + mode] = evaluate_policy(inst, mode, balance_policy) / off
            d["rand_" + mode] = evaluate_policy(inst, mode, random_policy) / off
        d["lp"] = bound_fluid_lp(inst) / off
        d["bmax"] = bound_per_offline_max(inst) / off
        d["barr"] = bound_per_arrival_max(inst) / off
        rows.append(d)
    for k in rows[0]:
        vals = sorted(float(x[k]) for x in rows)
        print(f"   {k:12s} min={vals[0]:.4f} p10={vals[len(vals)//10]:.4f} "
              f"median={vals[len(vals)//2]:.4f} mean={statistics.mean(vals):.4f}")
    for mode in (FREE, FINAL):
        eq = sum(x["greedy_" + mode] == x[mode] for x in rows) / len(rows)
        print(f"   greedy == optimal ({mode}): {eq:.3f} of instances")
    better = sum(x["bal_" + FINAL] > x["greedy_" + FINAL] for x in rows) / len(rows)
    worse = sum(x["bal_" + FINAL] < x["greedy_" + FINAL] for x in rows) / len(rows)
    print(f"   balance vs greedy (final): better {better:.3f}, worse {worse:.3f}")
    gap = sorted(float(x[FREE] - x[FINAL]) for x in rows)
    print(f"   free-final optimal gap: median={gap[len(gap)//2]:.4f} "
          f"max={gap[-1]:.4f} positive in "
          f"{sum(g > 0 for g in gap) / len(gap):.3f} of instances")


def table3_repeated():
    print("== 3. Repeated i.i.d.-style types, ratio vs rounds ==")
    unit = [(F(1, 2), (1, 0)), (F(1, 2), (0, 1)), (F(1, 2), (1, 1))]
    weighted = [(F(1, 2), (1, 1)), (F(1, 4), (4, 0)), (F(1, 4), (0, 4))]
    for name, types in (("unit", unit), ("weighted", weighted)):
        for rounds in (1, 2, 3, 4):
            inst = repeated(types, rounds)
            print(f"   {name:8s} rounds={rounds} offline="
                  f"{float(offline_expected(inst)):.4f} "
                  f"free={r(inst, online_optimal(inst, FREE)):.4f} "
                  f"final={r(inst, online_optimal(inst, FINAL)):.4f} "
                  f"greedy-final={r(inst, evaluate_policy(inst, FINAL, greedy_gain_policy)):.4f}")


def table4_threshold_and_greedy_trap():
    print("== 4. Threshold policy and the greedy trap ==")
    types = [(F(1, 2), (1, 1)), (F(1, 4), (4, 0)), (F(1, 4), (0, 4))]
    inst = repeated(types, 3)
    for tau in (F(0), F(1, 4), F(1, 2), F(3, 4), F(1)):
        print(f"   tau={float(tau):.2f} final={r(inst, evaluate_policy(inst, FINAL, threshold_policy(tau))):.4f} "
              f"free={r(inst, evaluate_policy(inst, FREE, threshold_policy(tau))):.4f}")
    print(f"   optimal: final={r(inst, online_optimal(inst, FINAL)):.4f} "
          f"free={r(inst, online_optimal(inst, FREE)):.4f} "
          f"greedy-weight-final={r(inst, evaluate_policy(inst, FINAL, greedy_weight_policy)):.4f}")
    trap = Instance(2, [(1, (5, 5)), (1, (5, 0))])
    print(f"   trap (5,5) then (5,0): offline={offline_expected(trap)} "
          f"greedy={evaluate_policy(trap, FINAL, greedy_gain_policy)} "
          f"balance={evaluate_policy(trap, FINAL, balance_policy)} "
          f"optimal={online_optimal(trap, FINAL)}")


def table5_order():
    print("== 5. Arrival order, same slot multiset ==")
    base = [(F(1, 2), (4, 0)), (F(1, 2), (0, 4)), (1, (1, 1)), (1, (1, 1))]
    names = ["heavyA", "heavyB", "light", "light"]
    for perm in [(0, 1, 2, 3), (2, 3, 0, 1), (2, 0, 3, 1), (0, 2, 1, 3)]:
        inst = Instance(2, [base[i] for i in perm])
        print(f"   {'->'.join(names[i] for i in perm):28s} "
              f"offline={float(offline_expected(inst)):.4f} "
              f"free={r(inst, online_optimal(inst, FREE)):.4f} "
              f"final={r(inst, online_optimal(inst, FINAL)):.4f}")


def table6_correlation():
    print("== 6. Correlation with identical marginals p=1/2 ==")
    print("   slots: light (1,1), heavyA (4,0), heavyB (0,4)")
    inst = Instance(2, [(F(1, 2), (1, 1)), (F(1, 2), (4, 0)), (F(1, 2), (0, 4))])
    scenarios = {
        "independent": independent_scenarios(inst),
        "negative": [(F(1, 4), frozenset(s))
                     for s in [(0, 1), (0, 2), (1, 2), ()]],
        "all-or-nothing": [(F(1, 2), frozenset({0, 1, 2})),
                           (F(1, 2), frozenset())],
        "paired": [(F(1, 2), frozenset({0, 1})), (F(1, 2), frozenset({2}))],
    }
    for name, scen in scenarios.items():
        off = offline_expected_scenarios(inst, scen)
        free = online_optimal_scenarios(inst, FREE, scen)
        final = online_optimal_scenarios(inst, FINAL, scen)
        print(f"   {name:15s} offline={float(off):.4f} "
              f"free={float(free):.4f} ({float(free / off):.4f}) "
              f"final={float(final):.4f} ({float(final / off):.4f})")


def table7_misestimate():
    print("== 7. Misestimated arrival probability ==")
    print("   true: light 1 certain, heavy 4 with p=1/2 (offline 2.5)")
    true = Instance(1, [(1, (1,)), (F(1, 2), (4,))])
    for phat in (F(1, 20), F(1, 10), F(1, 5), F(1, 4), F(1, 2), F(9, 10)):
        believed = Instance(1, [(1, (1,)), (phat, (4,))])
        print(f"   p_hat={float(phat):.2f} "
              f"final value={float(evaluate_policy(true, FINAL, optimal_policy(believed, FINAL))):.4f} "
              f"free value={float(evaluate_policy(true, FREE, optimal_policy(believed, FREE))):.4f}")
    print(f"   optimal: final={float(online_optimal(true, FINAL)):.4f} "
          f"free={float(online_optimal(true, FREE)):.4f}")


def table8_spread():
    print("== 8. Weight spread: light (1,1) certain, heavy targeted W ==")
    for W in (1, 2, 3, 4, 8):
        for p in (F(1, 4), F(1, 2)):
            inst = Instance(2, [(1, (1, 1)), (p, (W, 0)), (p, (0, W))])
            print(f"   W={W} p={float(p):.2f} offline="
                  f"{float(offline_expected(inst)):.4f} "
                  f"free={r(inst, online_optimal(inst, FREE)):.4f} "
                  f"final={r(inst, online_optimal(inst, FINAL)):.4f} "
                  f"greedy-final={r(inst, evaluate_policy(inst, FINAL, greedy_gain_policy)):.4f}")


def main():
    start = time.time()
    table1_light_then_heavy()
    table2_census()
    table3_repeated()
    table4_threshold_and_greedy_trap()
    table5_order()
    table6_correlation()
    table7_misestimate()
    table8_spread()
    print(f"total {time.time() - start:.1f}s")


if __name__ == "__main__":
    main()
