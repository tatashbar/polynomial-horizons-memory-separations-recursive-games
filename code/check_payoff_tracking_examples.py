#!/usr/bin/env python3
"""Exact check of the two examples of the payoff-tracking section (exact rationals).

(a) No choices; play is absorbed after two unpaid rounds with payoff (0, 1/2, 0).
    Claim: N_own(eps) = N_v(eps) = ceil(1/eps).
(b) At the first round player 1 chooses a fast option (absorbed after one unpaid round,
    payoff (0, 1, 0)) or a slow option (after two unpaid rounds, payoff (1/10, 1/2, 0));
    player 1 takes the fast option with probability x. v = (1/10, 1/2, 0).
    Claims: for n >= 2 the averages are 1/2 + x/2 - 1/n (player 2) and
    (1/10)(1-x)(1-2/n) (player 1); with x = 2 eps all requirements of N_v hold at every
    n >= ceil(1/(2 eps)), and N_v(eps) = ceil(1/(2 eps)) for eps in (0, 1/2];
    N_own(eps) = ceil(1/eps).

For a given x the program finds the least N such that the requirements hold at every
n >= N: it checks every n from 1 to 6*ceil(1/eps) exactly, and the limit n -> infinity.
This covers all n: player 1's regret (x/10)(1 - 2/n) increases in n, and every tracking
error has the form |c - a/n| with a, c >= 0, whose largest value on [n0, infinity) is
attained at n0 or in the limit. For the minimum over profiles it scans x on the grid
{j*eps/20 : 0 <= j <= 240} intersected with [0, 1] (x is the only choice in the game).
The identity n(U_i - A_i(n)) = E[X_i min(n, tau)] is checked on 200 random finite laws
(fixed seed).

Usage: python3 check_payoff_tracking_examples.py      Run time about 1 minute.
"""
import random
from fractions import Fraction as F
from math import ceil

FAST = (F(0), F(1), F(0))
SLOW = (F(1, 10), F(1, 2), F(0))


def avg(law, i, n):
    """horizon-n average of player i for a law [(prob, unpaid rounds, payoff)]."""
    return sum(p * x[i] * max(F(0), 1 - F(t, n)) for p, t, x in law)


def least_N(ok_at, ok_limit, nmax):
    if not ok_limit or not ok_at(nmax):
        return None
    N = nmax
    while N > 1 and ok_at(N - 1):
        N -= 1
    return N


def example_b(eps, x, target):
    law = [(x, 1, FAST), (1 - x, 2, SLOW)]
    U = [sum(p * X[i] for p, t, X in law) for i in range(3)]
    goal = SLOW if target == "v" else U

    def regret(n):
        best = max(avg([(F(1), 1, FAST)], 0, n), avg([(F(1), 2, SLOW)], 0, n))
        return best - avg(law, 0, n)

    def ok(n):
        return regret(n) <= eps and all(abs(avg(law, i, n) - goal[i]) <= eps for i in range(3))
    lim = x / 10 <= eps and all(abs(U[i] - goal[i]) <= eps for i in range(3))
    return least_N(ok, lim, 6 * ceil(1 / eps)), law


def main():
    rng = random.Random(7)
    for _ in range(200):
        k = rng.randint(1, 5)
        ws = [F(rng.randint(1, 9)) for _ in range(k)]
        s = sum(ws) + rng.randint(0, 3)
        law = [(w / s, rng.randint(1, 12), (F(rng.randint(0, 9), 7),)) for w in ws]
        U = sum(p * x[0] for p, t, x in law)
        for n in range(1, 20):
            assert n * (U - avg(law, 0, n)) == sum(p * x[0] * min(n, t) for p, t, x in law)
    print("identity n(U - A(n)) = E[X min(n, tau)]: holds on 200 random laws, n = 1..19")

    for eps in (F(1, 2), F(1, 3), F(1, 10), F(1, 37), F(1, 100), F(1, 1000)):
        forced = [(F(1), 2, (F(0), F(1, 2), F(0)))]
        N = least_N(lambda n: all(abs(avg(forced, i, n) - forced[0][2][i]) <= eps for i in range(3)),
                    True, 20 * ceil(1 / eps))
        if eps < F(1, 2):
            assert N == ceil(1 / eps)
            print("(a) eps=%s: N_own = N_v = %d = ceil(1/eps)" % (eps, N))
        else:
            print("(a) eps=%s: N_own = N_v = %d; ceil(1/eps) = %d (at n = 1 the deficit is 1/2, "
                  "so the formula ceil(1/eps) holds for eps < 1/2)" % (eps, N, ceil(1 / eps)))

    for eps in (F(1, 2), F(1, 3), F(1, 4), F(1, 10), F(1, 37), F(1, 100)):
        x = 2 * eps
        Nv, law = example_b(eps, x, "v")
        for n in range(2, 6 * ceil(1 / eps)):
            assert avg(law, 1, n) == F(1, 2) + x / 2 - F(1, n)
            assert avg(law, 0, n) == F(1, 10) * (1 - x) * (1 - F(2, n))
            assert F(1, 10) * (1 - F(2, n)) - avg(law, 0, n) == x / 10 * (1 - F(2, n))
        grid = sorted({min(F(1), eps * j / 20) for j in range(0, 241)})
        bestv, own = None, {}
        for y in grid:
            n_v, _ = example_b(eps, y, "v")
            if n_v is not None and (bestv is None or n_v < bestv[0]):
                bestv = (n_v, y)
            n_o, _ = example_b(eps, y, "own")
            own[y] = n_o
        feasible = {y: n for y, n in own.items() if n is not None}
        assert Nv == ceil(1 / (2 * eps)) and bestv[0] == ceil(1 / (2 * eps))
        if eps < F(1, 2):
            assert min(feasible.values()) == ceil(1 / eps) == max(feasible.values())
        print("(b) eps=%s: N_v with x = 2 eps: %d; least N_v over the grid of x: %d; ceil(1/(2 eps)) = %d | "
              "N_own over the grid: least %d, largest %d, ceil(1/eps) = %d; grid values of x with no N "
              "(x > 10 eps): %d of %d"
              % (eps, Nv, bestv[0], ceil(1 / (2 * eps)), min(feasible.values()), max(feasible.values()),
                 ceil(1 / eps), len(grid) - len(feasible), len(grid)))
    print("PASS: payoff-tracking examples")


if __name__ == "__main__":
    main()
