#!/usr/bin/env python3
"""Exact rational checks for the game G_w of the section on the weighted graph of the players' own min-max payoffs.

Run: python3 -I check_weighted_condition_example.py

G_w has live states s = 0 and t = 1, players 0, 1, 2 (players 1, 2, 3 of the paper) and labels
W = 0, Q = 1; a row is a bit mask with bit i set when player i plays Q.  At s: all-W stays at s;
one Q is absorbed with (16, 16, 16); the pair {i, i+1} is absorbed with 17 to i, 14 to i+1 and
16 to i+2; three Q's move to t with probability 1/2 and are absorbed with (15, 14, 13) with
probability 1/2.  At t every row moves to s with probability 1/2 and is absorbed with
(14, 16, 18) with probability 1/2.

The min-max payoffs (the natives of the paper) m(s) = L = (16, 16, 16) and
m(t) = M = (15, 16, 17) are INPUTS of this program.  It does not compute them; that they are
the natives is proved in the appendix on the weighted condition (lemma on the natives of G_w).

The program computes, in exact rational arithmetic:
  * the sixteen rows: probabilities sum to one, terminal payoffs lie in [13, 18];
  * for every row a and player i, g_i(u,a) + sum_v P(v|u,a) m_i(v) with the input natives:
    at s it is 16 on all-W and on one Q, the pair payoff on a pair and 15 on three Q's; at t it
    is m(t); hence the weighted native condition holds with all weights 1,
    with deficits 0, 0, 1, 3 at s (by number of Q's) and 0 at t, and W scores exactly m_i(s)
    against every row of the peers;
  * the graph of states with equal natives: its only edge is s -> s, so its strongly connected
    components have one state each (Upsilon = 1); every row at t moves to s and three Q's at s
    move to t;
  * the identity 16 + x - 2y for the expected value to player i of Q at s, with the natives
    credited at live states, when player i+1 plays Q with probability x and player i-1 with
    probability y, on a grid of (x, y) (both sides are affine in x and in y);
  * for the stationary profile of the proof (player 0 plays Q at s with probability p, all
    other labels W) and p = 1/9, 1/31, 1/100: the honest ordinary payoffs equal the input
    natives; the best ordinary payoffs of each player against the other two are
    m(s) + (0, 0, p) and m(t) + (0, 0, p/2) (they satisfy the optimality equation, and a
    stationary deviation that is absorbed with positive probability at each state attains
    them, so they are the values of the player's one-player problem); E[tau] = 1/p from s and
    1 + 1/(2p) from t; and, by exact backward induction over the horizon, the honest and the
    best horizon-n payoffs (in sums over the n rounds) for n = 1, 2, 7, 22, 64, with
    0 <= honest <= best, n m_i(u) - honest <= 18 E[tau], and (best - honest)/n <= p + 18 E[tau]/n.
It does not establish: that the inputs are the natives; the lower bound of order eps^-2
for this game, which concerns all profiles and is proved in the paper; the general theorem of the
section or
any statement about other games; anything about horizons other than those listed. The
deviations it optimizes over are those against the stationary profile, which by the
one-player problem include all history-dependent deviations.
"""

from fractions import Fraction as F
from itertools import product

S, T = 0, 1
L = (F(16),) * 3
M = tuple(map(F, (15, 16, 17)))
NATIVE = (L, M)
ABSORB_S3 = tuple(map(F, (15, 14, 13)))
ABSORB_T = tuple(map(F, (14, 16, 18)))
MASKS = tuple(range(8))
Z = (F(0),) * 3


def score_s(mask):
    """Expected terminal payoff now plus the native of the live state reached, at s."""
    if mask.bit_count() <= 1:
        return L
    if mask == 7:
        return tuple(z - 1 for z in L)
    i = next(i for i in range(3)
             if mask == (1 << i) | (1 << ((i + 1) % 3)))
    r = list(L)
    r[i] += 1
    r[(i + 1) % 3] -= 2
    return tuple(r)


def row(state, mask):
    """Outcomes (probability, live state or None, terminal payoff or None)."""
    if state == T:
        return ((F(1, 2), S, None), (F(1, 2), None, ABSORB_T))
    if mask == 0:
        return ((F(1), S, None),)
    if mask == 7:
        return ((F(1, 2), T, None), (F(1, 2), None, ABSORB_S3))
    return ((F(1), None, score_s(mask)),)


def row_value(state, mask, child_values, i, payoff_scale=1):
    """Terminal payoff (times payoff_scale) plus the value given to the live state reached."""
    return sum(prob * (payoff_scale * payoff[i] if v is None else child_values[v])
               for prob, v, payoff in row(state, mask))


def support(probabilities):
    for mask in MASKS:
        prob = F(1)
        for i, q in enumerate(probabilities):
            prob *= q if (mask >> i) & 1 else 1 - q
        if prob:
            yield prob, mask


def prescribed(state, p, focal=None, action=None):
    qs = [p if state == S else F(0), F(0), F(0)]
    if focal is not None:
        qs[focal] = F(action)
    return qs


def average_local(state, i, costs, p, payoff_scale, action=None):
    probs = prescribed(state, p, i, action) if action is not None else prescribed(state, p)
    return sum(prob * row_value(state, mask, costs, i, payoff_scale)
               for prob, mask in support(probs))


def sum_vector(a, b):
    return tuple(x + y for x, y in zip(a, b))


def check_table():
    adj = {S: set(), T: set()}
    for u, mask in product((S, T), MASKS):
        outcomes = row(u, mask)
        assert sum(prob for prob, v, payoff in outcomes) == 1
        assert all(prob > 0 and (payoff is None) == (v is not None)
                   for prob, v, payoff in outcomes)
        assert all(13 <= g <= 18 for _, v, payoff in outcomes if v is None for g in payoff)
        w = tuple(row_value(u, mask, (L[i], M[i]), i) for i in range(3))
        assert w == (score_s(mask) if u == S else M)
        deficit = sum(NATIVE[u]) - sum(w)
        expected_deficit = 0 if u == T else {0: 0, 1: 0, 2: 1, 3: 3}[mask.bit_count()]
        assert deficit == expected_deficit >= 0
        if all(v is not None for _, v, _ in outcomes):
            adj[u].update(v for _, v, _ in outcomes if NATIVE[u] == NATIVE[v])
        if mask.bit_count() <= 1:
            # Against peers who both play W, either label of a player gives its native.
            assert w == NATIVE[u]
        if u == T:
            assert sum(prob for prob, v, _ in outcomes if v == S) == F(1, 2)

    def reachable(root):
        seen, todo = {root}, [root]
        while todo:
            for v in adj[todo.pop()]:
                if v not in seen:
                    seen.add(v)
                    todo.append(v)
        return seen

    sizes = [sum(v in reachable(u) and u in reachable(v) for v in (S, T))
             for u in (S, T)]
    assert max(sizes) == 1 and adj == {S: {S}, T: set()}
    assert any(v == T for _, v, _ in row(S, 7))
    assert all(any(v == S for _, v, _ in row(T, mask)) for mask in MASKS)

    for i in range(3):
        for win, loss in product((F(0), F(1, 7), F(1, 2), F(1)), repeat=2):
            qs = [None] * 3
            qs[i], qs[(i + 1) % 3], qs[(i - 1) % 3] = F(1), win, loss
            v = sum(prob * row_value(S, mask, (L[i], M[i]), i)
                    for prob, mask in support(qs))
            assert v == L[i] + win - 2 * loss


def check_profile(p, horizons=(1, 2, 7, 22, 64)):
    honest = NATIVE
    # Player 2 (player 3 of the paper) gains from a pair with player 0, who plays Q with probability p.
    gain_s = (F(0), F(0), p)
    gain_t = (F(0), F(0), p / 2)
    best = (sum_vector(L, gain_s), sum_vector(M, gain_t))
    assert max(best[S][i] - L[i] for i in range(3)) == p
    assert max(best[T][i] - M[i] for i in range(3)) == p / 2

    for i, u in product(range(3), (S, T)):
        child_honest = tuple(honest[v][i] for v in (S, T))
        child_best = tuple(best[v][i] for v in (S, T))
        assert average_local(u, i, child_honest, p, 1) == honest[u][i]
        qvalues = tuple(average_local(u, i, child_best, p, 1, action) for action in (0, 1))
        assert max(qvalues) == best[u][i]
        # A maximizing stationary deviation that is absorbed with positive probability:
        # players 0 and 2 play Q at s, player 1 plays W.
        action = int(i in (0, 2)) if u == S else 0
        assert qvalues[action] == best[u][i]
        assert any(v is None for prob, mask in support(prescribed(u, p, i, action))
                   for chance, v, _ in row(u, mask) if prob * chance > 0)

    tau = (1 / p, 1 + 1 / (2 * p))
    for u in (S, T):
        continuation = sum(prob * chance * tau[v]
                           for prob, mask in support(prescribed(u, p))
                           for chance, v, _ in row(u, mask) if v is not None)
        assert tau[u] == 1 + continuation

    # Sums of the payoffs of the first n rounds; the round in which play is absorbed is unpaid.
    h = [[F(0)] * 3 for _ in (S, T)]
    b = [[F(0)] * 3 for _ in (S, T)]
    checked = set()
    for n in range(1, max(horizons) + 1):
        hh = [[F(0)] * 3 for _ in (S, T)]
        bb = [[F(0)] * 3 for _ in (S, T)]
        for u, i in product((S, T), range(3)):
            hchild = tuple(h[v][i] for v in (S, T))
            bchild = tuple(b[v][i] for v in (S, T))
            hh[u][i] = average_local(u, i, hchild, p, n - 1)
            bb[u][i] = max(average_local(u, i, bchild, p, n - 1, a) for a in (0, 1))
        h, b = hh, bb
        if n in horizons:
            for u, i in product((S, T), range(3)):
                assert 0 <= h[u][i] <= b[u][i] <= n * best[u][i]
                assert 0 <= n * honest[u][i] - h[u][i] <= 18 * tau[u]
                assert F(b[u][i] - h[u][i], n) <= p + 18 * tau[u] / n
            checked.add(n)
    assert checked == set(horizons)


if __name__ == "__main__":
    check_table()
    for mesh in (F(1, 9), F(1, 31), F(1, 100)):
        check_profile(mesh)
    print("PASS: rows, weighted condition with weights 1, components of the graph, the identity "
          "for Q, and exact payoffs of the profile from both live states.")
