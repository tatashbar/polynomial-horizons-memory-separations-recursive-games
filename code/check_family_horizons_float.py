#!/usr/bin/env python3
"""Least horizons of two parametrized profile families in G_2, at eps = 1/8, 1/12, 1/16.
FLOATING POINT in the horizon scan (see below); the parameters and cutoffs are exact.

Families:
  * one-bit profile with issue probability p = eps*j/12, j = 1..11;
  * stationary date-and-state profiles, all three players Q with r2 = eps*a at level 2
    and r1 = eps^2*b at level 1, a in {2/8, 3/8, ..., 24/8}, b in {1/4, 2/4, ..., 40/4}.
For each family the parameter with the smallest certified cutoff (computed exactly, as in
check_fixed_game_least_horizons.py: ordinary best reply certified by v >= T v, cutoff from
the moment bound) is selected. Then the regret of that profile from level 1 is computed at
every horizon n up to its cutoff by backward induction in double-precision floating point,
and the least N with regret <= eps at every n >= N is reported. Floating-point rounding
could move N near a horizon where the regret is within about 1e-9 of eps; the values are
labelled approximate for that reason.

The program also prints N*eps^3 (one-bit) and N*eps^4 (stationary), and the tolerance at
which c_bit*eps^-3 = c_st*eps^-4 for the constants found at the smallest eps (the estimate
of the crossover; it assumes that these constants persist, which is not proved).
The numbers concern two parametrized families only.

Usage: python3 check_family_horizons_float.py [path/to/two_state_game.json]
Run time about 2 minutes.
"""
import os
import sys
from fractions import Fraction as F

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import check_fixed_game_least_horizons as G  # noqa: E402


def cutoff_level1(table, prof, eps):
    res = G.analyse(table, prof, eps)
    if res is None:
        return None
    return res[4][prof.roots[0]], res[0]


def float_least_N(table, prof, states, eps, nmax):
    hon = {s: [(float(w), x, d) for w, x, d in G.moves(table, prof, s)] for s in states}
    dev = {(i, s, a): [(float(w), x, d) for w, x, d in G.moves(table, prof, s, i, a)]
           for i in range(3) for s in states for a in (0, 1)}
    H = {(i, s): 0.0 for i in range(3) for s in states}
    B = dict(H)
    r = prof.roots[0]
    e = float(eps)
    last = 0
    for m in range(1, nmax + 1):
        H1, B1 = {}, {}
        for i in range(3):
            for s in states:
                H1[i, s] = sum(w * ((m - 1) * x[i] if x is not None else H[i, d]) for w, x, d in hon[s])
                B1[i, s] = max(sum(w * ((m - 1) * x[i] if x is not None else B[i, d])
                                   for w, x, d in dev[i, s, a]) for a in (0, 1))
        H, B = H1, B1
        if max(B[i, r] - H[i, r] for i in range(3)) > e * m:
            last = m
    return last + 1


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    table = G.load_table(args[0] if args else "two_state_game.json")
    consts = None
    for den in (8, 12, 16):
        eps = F(1, den)
        bb = None
        for j in range(1, 12):
            p = eps * F(j, 12)
            c = cutoff_level1(table, G.one_bit(p), eps)
            if c and (bb is None or c[0] < bb[0]):
                bb = (c[0], p, c[1])
        cb = None
        for a in [F(x, 8) for x in range(2, 25)]:
            for b in [F(x, 4) for x in range(1, 41)]:
                r2, r1 = eps * a, eps * eps * b
                if r2 >= 1 or r1 >= 1:
                    continue
                c = cutoff_level1(table, G.stationary(r1, r2), eps)
                if c and (cb is None or c[0] < cb[0]):
                    cb = (c[0], r1, r2, c[1])
        Nb = float_least_N(table, G.one_bit(bb[1]), bb[2], eps, bb[0])
        Nc = float_least_N(table, G.stationary(cb[1], cb[2]), cb[3], eps, cb[0])
        e = float(eps)
        consts = (Nb * e ** 3, Nc * e ** 4)
        print("eps=1/%d: one-bit p=%s, cutoff %d, least N about %d, N*eps^3 = %.1f | "
              "stationary r1=%s r2=%s, cutoff %d, least N about %d, N*eps^4 = %.2f"
              % (den, bb[1], bb[0], Nb, consts[0], cb[1], cb[2], cb[0], Nc, consts[1]))
    cross = consts[1] / consts[0]
    print("crossover estimate from the constants at eps=1/16: eps = %.3g/%.1f = 1/%.0f; "
          "divided by 17: %.2e" % (consts[1], consts[0], 1 / cross, cross / 17))
    print("with the constants rounded to 0.30 and 112: eps = 1/%.0f; divided by 17: %.2e"
          % (112 / 0.30, 0.30 / 112 / 17))
    print("DONE: floating-point least horizons of the two families")


if __name__ == "__main__":
    main()
