#!/usr/bin/env python3
"""Exact rational computations for examples of Section "Quadratic horizons from the
transition graph" and its appendix.

What it computes, in exact rational arithmetic (fractions.Fraction):
  1. For small games given by the collapsed kernels of their rows (absorption
     probability and live successor probabilities), the numbers phi_j(u) of
     the recursion of the section on quadratic horizons, the largest
     probability of at least j crosses from u, and the sets K_j of part (b)
     of the proposition on crosses between live states up to the point
     where they stop changing; for a game with three live states in which
     every departure from state 0 goes with
     probability 1/3 to a state 2 that is left only by absorption, it checks
     that no set is closed and the values phi_2, phi_3, phi_4 and phi_10;
     adding one row that is never absorbed makes {0, 1} closed and phi_25 = 1
     on it. For a game with two live states in which the only row at state 1
     is absorbed with probability 1/5, it checks that no set is closed and the
     values phi_5.
  2. For one example of the cyclic case (shares 1/400, 1/600, 1/800 and
     p = 1/50), the rescaled shares, the modified prizes of the lemma on
     cyclic witnesses with rescaled shares, the equations of the shares before and after rescaling,
     the inequality V_i >= own prize at the start of each phase, and that the
     modified prizes differ from the original ones by less than p.
  3. For one product near the dry edge of a game with a mixing player K, the
     identity of Step 2 in the proof of the lemma on dilation of a slow product: after the rates
     of the two other players, both equal to r, are multiplied by p/r, the expected gain of a
     label of K equals the old linear term times p/r plus a new term of
     second order, and the absorption probability is at least p/3.

What it does not establish: it does not decide whether a game has an
approximate equilibrium, it does not check the structure theorem of Solan
(1999) or any other step of a proof, and it proves no theorem. It checks the
stated identities on the listed examples only.

Standard library only; no files are read or written; no network use.
"""
from fractions import Fraction as F
from itertools import product

# Each row is (absorption probability, vector of live successor probabilities).
def cross_reach(game, depth):
    """phi_depth(u) for every live state u (the recursion of the section on quadratic horizons)."""
    b = tuple(F(1) for _ in game)
    for _ in range(depth):
        nxt = []
        for u, rows in enumerate(game):
            values = []
            for e, live in rows:
                assert e >= 0 and all(x >= 0 for x in live)
                assert len(live) == len(game) and e + sum(live) == 1
                d = 1 - live[u]
                if d:
                    values.append(sum(live[v] * b[v]
                                      for v in range(len(game)) if v != u) / d)
            nxt.append(max(values, default=F(0)))
        b = tuple(nxt)
    return b

def closed_set(game):
    """The limit of the sets K_j of the proposition on crosses between live states, part (b)."""
    k = set(range(len(game)))
    while True:
        nxt = {u for u in k
               if any(e == 0 and live[u] < 1
                      and all(v in k or live[v] == 0 for v in range(len(game)))
                      for e, live in game[u])}
        if nxt == k:
            return nxt
        k = nxt

# Rows that are never absorbed cross from 0 to 1 and from 1 to 0. At each
# departure from 0 there is probability 1/3 of going to state 2 instead.
# At state 2 the only row that leaves is absorbed (it may also hold).
leaky = [
    [(F(0), (F(1, 4), F(1, 2), F(1, 4)))],
    [(F(0), (F(1, 4), F(3, 4), F(0)))],
    [(F(1, 4), (F(0), F(0), F(3, 4)))],
]
assert closed_set(leaky) == set()
assert cross_reach(leaky, 2) == (F(2, 3), F(1), F(0))
assert cross_reach(leaky, 3) == (F(2, 3), F(2, 3), F(0))
assert cross_reach(leaky, 4) == (F(4, 9), F(2, 3), F(0))
assert cross_reach(leaky, 10)[0] == F(2, 3)**5
closed = [row[:] for row in leaky]
closed[0].append((F(0), (F(3, 4), F(1, 4), F(0))))
assert closed_set(closed) == {0, 1}
assert cross_reach(closed, 25) == (F(1), F(1), F(0))

# One absorbing direction: the ratio uses departures, not dates.
two = [
    [(F(0), (F(9, 10), F(1, 10)))],
    [(F(1, 5), (F(3, 10), F(1, 2)))],
]
assert closed_set(two) == set()
assert cross_reach(two, 5) == (F(3, 5)**2, F(3, 5)**3)

# Cyclic rescaling: coordinate i has prize 1 in its own phase, loses in the
# next phase's prize and gains in the preceding phase's prize.
h = [F(1, 400), F(1, 600), F(1, 800)]
rp = F(1, 50)
hp = [q * rp / max(h) for q in h]
loss = [F(1, 5), F(1, 6), F(1, 8)]
gain = [h[(i+1)%3] * loss[i] /
        ((1-h[(i+1)%3]) * h[(i+2)%3]) for i in range(3)]
gainp = [gain[i] * (1-h[(i+1)%3]) / (1-hp[(i+1)%3])
         for i in range(3)]
def check_cycle(h, gain):
    prizes = [[F(1)]*3 for _ in range(3)]
    values = [[F(1)]*3 for _ in range(3)]
    for i in range(3):
        prizes[(i+1)%3][i] -= loss[i]
        prizes[(i+2)%3][i] += gain[i]
        values[(i+2)%3][i] += h[(i+2)%3]*gain[i]
    assert all(values[j][i] >= 1 for i, j in product(range(3), repeat=2))
    for i, j in product(range(3), repeat=2):
        assert values[j][i] == h[j]*prizes[j][i] + (1-h[j])*values[(j+1)%3][i]
    return prizes
m = check_cycle(h, gain)
mp = check_cycle(hp, gainp)
assert max(hp) == rp
assert max(abs(m[j][i]-mp[j][i]) for i, j in product(range(3), repeat=2)) < rp

# A stationary product with positive absorption close to the dry edge A=B=0.
# K's two labels give different absorption probabilities to the single
# changes of label of A and B; at each label of K the linear term is exactly
# cancelled by the joint change of A and B, and after the new rates the
# remainder is of second order. Each prize of A and B is one.
r = F(1, 100)
p = F(1, 20)
hazards = [(F(1, 2), F(3, 4), F(4, 5)),
           (F(2, 3), F(1, 3), F(5, 6))]
prize_shift = [r/5, -r/4]
def context(k, x):
    a, b, c = hazards[k]
    d = prize_shift[k]
    law = [a*x*(1-x), b*x*(1-x), c*x*x]
    deviations = [d, F(0), -a*d*(1-r)/(c*r)]
    assert all(0 <= 1 + z <= 2 for z in deviations)
    return sum(law), sum(z*q for z, q in zip(law, deviations))
for k in range(2):
    hazard0, raw0 = context(k, r)
    hazard, raw = context(k, p)
    assert hazard0 > 0 and raw0 == 0
    assert raw == hazards[k][0] * prize_shift[k] * p * (1-p/r)
    assert hazard >= F(1, 3) * p
    # The remainder is the old linear term times p/r plus the new term of
    # second order, with no division by the probability of K's label.
    multiplier = p/r
    a = hazards[k][0]
    linear_old = a*prize_shift[k]*r
    assert raw == multiplier*linear_old - a*prize_shift[k]*p*p/r
print("graph condition examples: crosses, closed sets, cyclic rescaling and dilation PASS")
