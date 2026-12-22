"""Weighted online stochastic matching: exact small-scale simulation.

Explicit reconstruction of the mechanism in "(Almost) Tight Bounds for
Weighted Online Stochastic Matching" (arXiv:2612.35387, abstract only).
Offline vertices are known in advance; online vertices arrive one slot at
a time, each slot i independently producing an arrival with rational
probability p_i and a known weight vector w_i over the offline vertices.
An arrival must be matched immediately or discarded.  With *free
disposal* an offline vertex may later replace its match by a heavier
online vertex; without disposal every match is final.  Policies are
compared with the expected offline optimum (maximum-weight matching of
the realised arrivals).

Everything is exact: probabilities and weights are ``Fraction`` objects,
the optimal online policy is computed by dynamic programming over the
matching state, and the offline optimum by enumerating arrival subsets.
Standard library only.
"""

from fractions import Fraction
from functools import lru_cache
from itertools import combinations

F = Fraction

FREE = "free"      # free disposal: replace a match by a heavier one
FINAL = "final"    # no disposal: every match is final


class Instance:
    """n offline vertices; arrivals = tuple of (p, weights tuple)."""

    def __init__(self, n, arrivals):
        self.n = n
        self.arrivals = tuple(
            (F(p), tuple(F(w) for w in weights)) for p, weights in arrivals
        )
        for p, weights in self.arrivals:
            assert 0 <= p <= 1 and len(weights) == n
            assert all(w >= 0 for w in weights)

    @property
    def T(self):
        return len(self.arrivals)


# ---------------------------------------------------------------- matching

def max_weight_matching(n, weight_rows):
    """Max total weight matching online rows to distinct offline vertices.

    Brute force over assignments of rows (small scale).  Rows may be left
    unmatched; zero-weight edges are never useful.
    """
    rows = [tuple(F(w) for w in r) for r in weight_rows]
    best = F(0)

    def rec(i, used_mask, total):
        nonlocal best
        if i == len(rows):
            if total > best:
                best = total
            return
        rec(i + 1, used_mask, total)  # leave row i unmatched
        for u in range(n):
            if not (used_mask >> u) & 1 and rows[i][u] > 0:
                rec(i + 1, used_mask | (1 << u), total + rows[i][u])

    rec(0, 0, F(0))
    return best


def offline_expected(inst):
    """E[offline optimum] enumerating independent arrival subsets."""
    total = F(0)
    T = inst.T
    for mask in range(1 << T):
        prob = F(1)
        rows = []
        for i in range(T):
            p, w = inst.arrivals[i]
            if (mask >> i) & 1:
                prob *= p
                rows.append(w)
            else:
                prob *= 1 - p
        if prob:
            total += prob * max_weight_matching(inst.n, rows)
    return total


def offline_expected_scenarios(inst, scenarios):
    """E[offline optimum] under an arbitrary joint law.

    scenarios: iterable of (probability, frozenset of arrived slot indices).
    """
    total = F(0)
    for prob, arrived in scenarios:
        rows = [inst.arrivals[i][1] for i in sorted(arrived)]
        total += F(prob) * max_weight_matching(inst.n, rows)
    return total


# ------------------------------------------------------------------- bounds

def bound_per_offline_max(inst):
    """Sum over offline u of E[max arrived weight at u] (valid upper bound)."""
    total = F(0)
    for u in range(inst.n):
        # distribution of the max: sort distinct positive weights
        weights = sorted({w[u] for _, w in inst.arrivals if w[u] > 0})
        prev = F(0)
        for x in weights:
            # P(max <= prev) - P(max <= x) is mass exactly at x... use CDF
            cdf_prev = F(1)
            cdf_x = F(1)
            for p, w in inst.arrivals:
                if w[u] > prev:
                    cdf_prev *= 1 - p
                if w[u] > x:
                    cdf_x *= 1 - p
            total += x * (cdf_x - cdf_prev)
            prev = x
    return total


def bound_per_arrival_max(inst):
    """Sum over slots of p_i * max_u w_i[u] (valid upper bound)."""
    return sum((p * max(w) for p, w in inst.arrivals), F(0))


def _lp_max(c, A, b):
    """max c.x subject to A x <= b, x >= 0, exact Fraction simplex (Bland).

    Assumes b >= 0 so the slack basis is feasible.
    """
    m = len(A)
    n = len(c)
    # tableau rows: [A | I | b], objective row [-c | 0 | 0]
    tab = []
    for i in range(m):
        row = list(A[i]) + [F(1) if j == i else F(0) for j in range(m)]
        row.append(F(b[i]))
        tab.append(row)
    obj = [-F(x) for x in c] + [F(0)] * (m + 1)
    basis = [n + i for i in range(m)]
    width = n + m + 1
    while True:
        # Bland: smallest index with negative reduced cost enters
        enter = None
        for j in range(n + m):
            if obj[j] < 0:
                enter = j
                break
        if enter is None:
            return obj[-1]
        # ratio test, Bland tie-break on basis index
        leave = None
        best_ratio = None
        for i in range(m):
            a = tab[i][enter]
            if a > 0:
                ratio = tab[i][-1] / a
                if (best_ratio is None or ratio < best_ratio
                        or (ratio == best_ratio and basis[i] < basis[leave])):
                    best_ratio = ratio
                    leave = i
        assert leave is not None, "LP unbounded"
        piv = tab[leave][enter]
        tab[leave] = [x / piv for x in tab[leave]]
        for i in range(m):
            if i != leave and tab[i][enter] != 0:
                factor = tab[i][enter]
                tab[i] = [x - factor * y for x, y in zip(tab[i], tab[leave])]
        if obj[enter] != 0:
            factor = obj[enter]
            obj = [x - factor * y for x, y in zip(obj, tab[leave])]
        basis[leave] = enter
        assert len(obj) == width


def bound_fluid_lp(inst):
    """Fluid LP relaxation upper bound on E[offline optimum].

    Variables x[i][u] = probability slot i is matched to u in some
    (possibly fractional, clairvoyant) scheme: sum_u x[i][u] <= p_i,
    sum_i x[i][u] <= 1, x >= 0.  Every online policy and the offline
    optimum are feasible in expectation, so this bounds both.
    """
    T, n = inst.T, inst.n
    c = []
    for i in range(T):
        c.extend(inst.arrivals[i][1])
    A, b = [], []
    for i in range(T):  # slot capacity
        row = [F(0)] * (T * n)
        for u in range(n):
            row[i * n + u] = F(1)
        A.append(row)
        b.append(inst.arrivals[i][0])
    for u in range(n):  # offline capacity
        row = [F(0)] * (T * n)
        for i in range(T):
            row[i * n + u] = F(1)
        A.append(row)
        b.append(F(1))
    return _lp_max(c, A, b)


# ------------------------------------------------------------- online DP

def _feasible_actions(inst, mode, state, weights):
    """Actions: -1 = discard, u = match to offline u (only useful ones)."""
    acts = [-1]
    for u in range(inst.n):
        if weights[u] <= 0:
            continue
        if mode == FINAL and (state >> u) & 1:
            continue
        if mode == FREE and weights[u] <= state[u]:
            continue
        acts.append(u)
    return acts


def _next_state(mode, state, weights, action):
    if action < 0:
        return state
    if mode == FINAL:
        return state | (1 << action)
    return state[:action] + (weights[action],) + state[action + 1:]


def _gain(mode, state, weights, action):
    """Immediate gain credited when the action is taken.

    FINAL: the matched weight.  FREE: credited at the end instead, so the
    DP value of a state is the expected final total given current matches.
    """
    if action < 0 or mode == FREE:
        return F(0)
    return weights[action]


def _initial_state(inst, mode):
    return 0 if mode == FINAL else tuple(F(0) for _ in range(inst.n))


def _terminal_value(mode, state):
    return F(0) if mode == FINAL else sum(state, F(0))


def online_value_function(inst, mode):
    """Return V(t, state) = optimal expected remaining total from slot t."""
    arrivals = inst.arrivals
    T = inst.T

    @lru_cache(maxsize=None)
    def V(t, state):
        if t == T:
            return _terminal_value(mode, state)
        p, w = arrivals[t]
        # no arrival
        total = (1 - p) * V(t + 1, state)
        # arrival: best action
        best = None
        for a in _feasible_actions(inst, mode, state, w):
            val = _gain(mode, state, w, a) + V(
                t + 1, _next_state(mode, state, w, a))
            if best is None or val > best:
                best = val
        return total + p * best

    return V


def online_optimal(inst, mode):
    V = online_value_function(inst, mode)
    return V(0, _initial_state(inst, mode))


def optimal_policy(believed_inst, mode):
    """Policy that acts optimally for believed_inst (may differ from truth)."""
    V = online_value_function(believed_inst, mode)

    def policy(t, state, weights, inst):
        best_a, best_val = -1, None
        for a in _feasible_actions(inst, mode, state, weights):
            val = _gain(mode, state, weights, a) + V(
                t + 1, _next_state(mode, state, weights, a))
            if best_val is None or val > best_val:
                best_a, best_val = a, val
        return best_a

    return policy


def evaluate_policy(inst, mode, policy):
    """Exact expected total of a policy under the true instance.

    policy(t, state, weights, inst) returns an action (-1 or u) or a list
    of (probability, action) for a randomised policy.
    """
    arrivals = inst.arrivals
    T = inst.T

    @lru_cache(maxsize=None)
    def V(t, state):
        if t == T:
            return _terminal_value(mode, state)
        p, w = arrivals[t]
        total = (1 - p) * V(t + 1, state)
        choice = policy(t, state, w, inst)
        if isinstance(choice, list):
            arrived_val = F(0)
            for prob, a in choice:
                arrived_val += F(prob) * (
                    _gain(mode, state, w, a)
                    + V(t + 1, _next_state(mode, state, w, a)))
        else:
            a = choice
            arrived_val = _gain(mode, state, w, a) + V(
                t + 1, _next_state(mode, state, w, a))
        return total + p * arrived_val

    return V(0, _initial_state(inst, mode))


# ----------------------------------------------------------------- policies

def _future_potential(inst, t, u):
    """Largest weight any later slot could offer offline u."""
    best = F(0)
    for i in range(t + 1, inst.T):
        if inst.arrivals[i][1][u] > best:
            best = inst.arrivals[i][1][u]
    return best


def greedy_gain_policy(t, state, weights, inst):
    """Match to the feasible offline vertex with largest immediate gain.

    FINAL gain = weight; FREE gain = weight - current match.  Discard if
    no positive gain.  (Mode is inferred from the state type.)
    """
    mode = FINAL if isinstance(state, int) else FREE
    best_a, best_gain = -1, F(0)
    for a in _feasible_actions(inst, mode, state, weights):
        if a < 0:
            continue
        gain = weights[a] if mode == FINAL else weights[a] - state[a]
        if gain > best_gain:
            best_a, best_gain = a, gain
    return best_a


def greedy_weight_policy(t, state, weights, inst):
    """Match to the feasible offline vertex with largest raw weight."""
    mode = FINAL if isinstance(state, int) else FREE
    best_a, best_w = -1, F(0)
    for a in _feasible_actions(inst, mode, state, weights):
        if a >= 0 and weights[a] > best_w:
            best_a, best_w = a, weights[a]
    return best_a


def balance_policy(t, state, weights, inst):
    """Among positive-gain feasible vertices pick the one whose future
    potential is smallest (save versatile offline vertices for later);
    ties broken by larger immediate gain.  Ranking-style heuristic."""
    mode = FINAL if isinstance(state, int) else FREE
    best_a, best_key = -1, None
    for a in _feasible_actions(inst, mode, state, weights):
        if a < 0:
            continue
        gain = weights[a] if mode == FINAL else weights[a] - state[a]
        if gain <= 0:
            continue
        key = (_future_potential(inst, t, a), -gain)
        if best_key is None or key < best_key:
            best_a, best_key = a, key
    return best_a


def threshold_policy(tau):
    """Accept only if the weight is at least tau * (best future weight
    anywhere); among acceptable vertices use greedy gain.  tau in [0, 1]."""
    tau = F(tau)

    def policy(t, state, weights, inst):
        mode = FINAL if isinstance(state, int) else FREE
        future_best = F(0)
        for i in range(t + 1, inst.T):
            future_best = max(future_best, max(inst.arrivals[i][1]))
        bar = tau * future_best
        best_a, best_gain = -1, F(0)
        for a in _feasible_actions(inst, mode, state, weights):
            if a < 0 or weights[a] < bar:
                continue
            gain = weights[a] if mode == FINAL else weights[a] - state[a]
            if gain > best_gain:
                best_a, best_gain = a, gain
        return best_a

    return policy


def random_policy(t, state, weights, inst):
    """Uniform over discard + feasible matches (randomised baseline)."""
    mode = FINAL if isinstance(state, int) else FREE
    acts = _feasible_actions(inst, mode, state, weights)
    return [(F(1, len(acts)), a) for a in acts]


# ------------------------------------------- correlated arrivals (joint law)

def online_optimal_scenarios(inst, mode, scenarios):
    """Optimal online expected total when arrivals follow a joint law.

    scenarios: list of (probability, frozenset of arrived slots).  The
    policy observes arrivals so far, so the DP state includes the history
    of arrived slots; conditional probabilities come from the scenarios.
    """
    T = inst.T
    scen = [(F(p), frozenset(s)) for p, s in scenarios]

    @lru_cache(maxsize=None)
    def V(t, state, history):
        # history: frozenset of slots < t that arrived
        if t == T:
            return _terminal_value(mode, state)
        consistent = [(p, s) for p, s in scen
                      if all((i in s) == (i in history) for i in range(t))]
        total_mass = sum((p for p, _ in consistent), F(0))
        if total_mass == 0:
            return _terminal_value(mode, state)
        p_arrive = sum((p for p, s in consistent if t in s), F(0)) / total_mass
        w = inst.arrivals[t][1]
        total = (1 - p_arrive) * V(t + 1, state, history)
        if p_arrive > 0:
            best = None
            for a in _feasible_actions(inst, mode, state, w):
                val = _gain(mode, state, w, a) + V(
                    t + 1, _next_state(mode, state, w, a), history | {t})
                if best is None or val > best:
                    best = val
            total += p_arrive * best
        return total

    return V(0, _initial_state(inst, mode), frozenset())


def independent_scenarios(inst):
    """Scenario list equivalent to independent arrivals."""
    out = []
    for mask in range(1 << inst.T):
        prob = F(1)
        arrived = set()
        for i in range(inst.T):
            p = inst.arrivals[i][0]
            if (mask >> i) & 1:
                prob *= p
                arrived.add(i)
            else:
                prob *= 1 - p
        if prob:
            out.append((prob, frozenset(arrived)))
    return out


# ------------------------------------------------------------------ helpers

def ratio(numerator, denominator):
    return numerator / denominator if denominator else None


def repeated(types, rounds):
    """Instance from a list of (p, weights) types repeated `rounds` times,
    interleaved round-robin (i.i.d.-style arrival stream)."""
    arrivals = []
    for _ in range(rounds):
        arrivals.extend(types)
    n = len(types[0][1])
    return Instance(n, arrivals)


def all_subsets(items):
    items = list(items)
    for r in range(len(items) + 1):
        for combo in combinations(items, r):
            yield combo
