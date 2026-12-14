#!/usr/bin/env python3
"""Exact check of the one-bit construction for reset-DAG games on one explicit game (exact rationals).

Game: live states 0 (the reset root), 1, 2 with ranks 0 < 1 < 2; payoffs as in G_k
(L = 16). Singleton successors: at 0, players 1 and 2 (indices 0, 1) move to state 1 and
player 3 (index 2) moves to state 2; at 1, players 1 and 2 move to 2 and player 3 stops;
at 2 every singleton stops with (L, L, L). The shortest singleton route is
0 -(player 3)-> 2 -(any)-> stop, so d = 2; the longest is 0 -> 1 -> 2 -> stop (three moves).
Profile: the nominees of this route (player 3 at state 0, player 1 at state 2) play Q with
probability p = eps/4 while the public bit is 0, all others W; an unauthorized singleton
that leaves play live sets the bit; then all play W.

Checks, for eps in {1/2, 2/5, 1/4}:
  * d computed by breadth-first search equals 2;
  * E[tau] = (1 + p)/p^2 <= (d + 1) p^-d (exact);
  * exact horizon-n best replies of each player (backward induction over date, state and
    bit; the peers' play depends only on state and bit, so this is the best reply over
    all deviations) at n = 5, 20, 60, 150: regret <= p + L E[tau]/n;
  * at n = 400 every deviating average is at most L + p (eps = 1/2).
With --long it also computes the exact regret at n = 3100 for eps = 1/2 (below eps).
It does not check the lower bounds or any other reset-DAG game.

Usage: python3 check_reset_dag_example.py [--long]
Run time about 10 s (--long: about 45 s).
"""
import sys
from collections import deque
from fractions import Fraction as F
from itertools import product

L = 16
STOP = "stop"
SUCC = {0: {0: 1, 1: 1, 2: 2}, 1: {0: 2, 1: 2, 2: STOP}, 2: {0: STOP, 1: STOP, 2: STOP}}
NOMINEE = {0: 2, 2: 0}


def shortest_route():
    dist, q = {0: 0}, deque([0])
    while q:
        s = q.popleft()
        for i in range(3):
            t = SUCC[s][i]
            if t == STOP:
                return dist[s] + 1
            if t not in dist:
                dist[t] = dist[s] + 1
                q.append(t)


def joint_payoff(qs):
    if len(qs) == 3:
        return (L - 1,) * 3
    a, b = sorted(qs)
    i = a if (a + 1) % 3 == b else b
    pay = [L, L, L]
    pay[i], pay[(i + 1) % 3] = L + 1, L - 2
    return tuple(pay)


def q_prob(s, f, i, p):
    return p if (f == 0 and NOMINEE.get(s) == i) else F(0)


def outcomes(s, f, probs):
    for acts in product((0, 1), repeat=3):
        pr = F(1)
        for i in range(3):
            pr *= probs[i] if acts[i] else 1 - probs[i]
        if pr == 0:
            continue
        qs = {i for i in range(3) if acts[i]}
        if not qs:
            yield pr, None, 0, f
        elif len(qs) == 1:
            (i,) = qs
            t = SUCC[s][i]
            if t == STOP:
                yield pr, (L, L, L), None, f
            else:
                yield pr, None, t, (1 if (f == 1 or NOMINEE.get(s) != i) else 0)
        else:
            yield pr, joint_payoff(qs), None, f


def horizon_totals(n, p, player, deviate):
    """Total payoff of `player` over n rounds from (root, bit 0): honest, or best reply."""
    V = {(s, f): F(0) for s in range(3) for f in (0, 1)}
    for t in range(n, 0, -1):
        new = {}
        for s in range(3):
            for f in (0, 1):
                base = [q_prob(s, f, i, p) for i in range(3)]
                best = None
                for c in ((F(0), F(1)) if deviate else (None,)):
                    probs = list(base)
                    if deviate:
                        probs[player] = c
                    val = F(0)
                    for pr, pay, nxt, nf in outcomes(s, f, probs):
                        val += pr * (pay[player] * (n - t) if pay else V[nxt, nf])
                    best = val if best is None or val > best else best
                new[s, f] = best
        V = new
    return V[0, 0]


def main():
    d = shortest_route()
    assert d == 2
    print("shortest singleton route d = %d (three live states, longest route 3)" % d)
    for eps in (F(1, 2), F(2, 5), F(1, 4)):
        p = eps / 4
        et = (1 + p) / (1 - p * (1 - p) - (1 - p))
        assert et == (1 + p) / p ** 2 and et <= (d + 1) * p ** -d
        out = []
        for n in (5, 20, 60, 150):
            worst = F(0)
            for i in range(3):
                reg = (horizon_totals(n, p, i, True) - horizon_totals(n, p, i, False)) / n
                assert 0 <= reg <= p + L * et / n
                worst = max(worst, reg)
            out.append("n=%d: %.4f (bound %.4f)" % (n, float(worst), float(p + L * et / n)))
        print("eps=%s p=%s: E[tau] = %s <= (d+1) p^-d = %s; largest exact regret %s"
              % (eps, p, et, (d + 1) * p ** -d, "; ".join(out)))
    p = F(1, 8)
    for i in range(3):
        assert horizon_totals(400, p, i, True) / 400 <= L + p
    print("eps=1/2, n=400: every deviating average <= L + p")
    if "--long" in sys.argv:
        for i in range(3):
            reg = (horizon_totals(3100, p, i, True) - horizon_totals(3100, p, i, False)) / 3100
            print("eps=1/2, n=3100, player %d: exact regret %.6f (<= eps: %s)" % (i + 1, float(reg), reg <= F(1, 2)))
    print("PASS: reset-DAG one-bit construction on the example")


if __name__ == "__main__":
    main()
