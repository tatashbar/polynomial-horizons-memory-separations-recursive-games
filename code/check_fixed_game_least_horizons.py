#!/usr/bin/env python3
"""Exact least horizons of explicit profiles in the two-level game G_2.

For a profile sigma and a tolerance eps, N(sigma, eps) is the least N such that the
horizon-n regret of sigma is at most eps at every n >= N, from a given initial level.
This program computes N(sigma, eps) exactly for

  * the one-bit profile (player 1 plays Q with probability p = eps/4 while the public
    bit is 0; the bit is set by a singleton advance of player 2 or 3; then all play W),
    at eps = 1/2, 1/3, 1/4, 1/5;
  * stationary date-and-state profiles in which all three players play Q with
    probability r1 at level 1 and r2 at level 2, at eps = 1/2, 1/3, 1/4: the three
    profiles (r1, r2) = (1/3, 1/3), (1/4, 1/4), (1/7, 1/4), and the best few profiles
    of the grid r2 = 1/a, r1 = 1/b ranked by their certified cutoff.

Method (all arithmetic exact: fractions and integers).
  1. Ordinary (eventual) payoffs: the honest values E[X_i], E[tau], E[X_i tau] solve
     linear systems on the controller states. The ordinary best-reply value of each
     player is the largest value over its deterministic stationary policies on the
     controller states, and it is certified by the inequality v >= T v (one step of
     the Bellman operator), which in a model with nonnegative payoffs shows that no
     strategy, whatever history it uses, does better.
  2. Certified cutoff: regret_n <= max_i [(B_i - E X_i) + E[X_i tau]/n], where B_i is
     the ordinary best-reply value; the least n at which the right side is <= eps is
     the cutoff n*. Beyond n* the regret is at most eps.
  3. Below n*: exact horizon-n best replies by backward induction over (controller
     state, rounds left), in integers scaled by a power of the common denominator.
     The peers' play depends only on the controller state, so this is the best reply
     over all deviations. N is one more than the last n <= n* with regret > eps.
The numbers concern the listed profiles only; they say nothing about the least horizon
over all profiles, and no lower bound is computed.

Usage: python3 check_fixed_game_least_horizons.py [path/to/two_state_game.json]
Run time about 2.5 minutes.
"""
import json
import sys
from fractions import Fraction as F
from itertools import product
from math import ceil, lcm

L = 16
ACTS = tuple(product((0, 1), repeat=3))


def load_table(path):
    with open(path, encoding="utf-8") as fh:
        rows = json.load(fh)
    table = {}
    for r in rows:
        pay = None if r["payoff"] is None else tuple(r["payoff"])
        table[r["level"], tuple(r["actions"])] = (r["next_level"], pay)
    assert len(table) == 16
    return table


class Profile:
    def __init__(self, name, roots, probs, update):
        self.name, self.roots, self.probs, self.update = name, roots, probs, update


def one_bit(p):
    def probs(s):
        return (F(0),) * 3 if s[1] else (p, F(0), F(0))

    def update(s, a, nl):
        return (nl, s[1] or (sum(a) == 1 and a[0] == 0))
    return Profile("one-bit p=%s" % p, [(1, False), (2, False)], probs, update)


def stationary(r1, r2):
    def probs(s):
        r = r1 if s[0] == 1 else r2
        return (r, r, r)
    return Profile("stationary r1=%s r2=%s" % (r1, r2), [(1, None), (2, None)], probs,
                   lambda s, a, nl: (nl, None))


def moves(table, prof, s, focal=None, act=None):
    """List of (probability, terminal vector or None, next controller state or None)."""
    pr = prof.probs(s)
    out = []
    for a in ACTS:
        if focal is not None and a[focal] != act:
            continue
        w = F(1)
        for i in range(3):
            if i != focal:
                w *= pr[i] if a[i] else 1 - pr[i]
        if w == 0:
            continue
        nl, pay = table[s[0], a]
        out.append((w, pay, None) if pay is not None else (w, None, prof.update(s, a, nl)))
    return out


def states_of(table, prof):
    seen, todo = set(prof.roots), list(prof.roots)
    while todo:
        s = todo.pop()
        for a in ACTS:
            nl, pay = table[s[0], a]
            if pay is None:
                t = prof.update(s, a, nl)
                if t not in seen:
                    seen.add(t)
                    todo.append(t)
    return sorted(seen, key=repr)


def gauss(mat, rhs):
    n = len(mat)
    a = [list(mat[i]) + [rhs[i]] for i in range(n)]
    for j in range(n):
        piv = next(i for i in range(j, n) if a[i][j] != 0)
        a[j], a[piv] = a[piv], a[j]
        x = a[j][j]
        a[j] = [y / x for y in a[j]]
        for i in range(n):
            if i != j and a[i][j] != 0:
                x = a[i][j]
                a[i] = [y - x * z for y, z in zip(a[i], a[j])]
    return [r[-1] for r in a]


def chain(states, trans):
    """Eventual payoffs (3 players), E[tau] and E[X_i tau] of a Markov chain on states;
    states that cannot reach absorption have value 0 and are left out of E[tau]."""
    tr = {s: trans(s) for s in states}
    can = {s for s in states if any(x is not None for _, x, _ in tr[s])}
    grow = True
    while grow:
        grow = False
        for s in states:
            if s not in can and any(x is None and d in can for _, x, d in tr[s]):
                can.add(s)
                grow = True
    live = [s for s in states if s in can]
    ix = {s: n for n, s in enumerate(live)}
    m = len(live)
    mat = [[F(int(r == c)) for c in range(m)] for r in range(m)]
    rhs = [[F(0)] * m for _ in range(3)]
    for s in live:
        for w, x, d in tr[s]:
            if x is None:
                if d in ix:
                    mat[ix[s]][ix[d]] -= w
            else:
                for i in range(3):
                    rhs[i][ix[s]] += w * x[i]
    ex = [gauss(mat, rhs[i]) if m else [] for i in range(3)]
    val = [{s: (ex[i][ix[s]] if s in ix else F(0)) for s in states} for i in range(3)]
    return val, tr, can


def honest_moments(table, prof, all_states):
    """Moments on the states that honest play reaches from the roots (there play is
    absorbed with probability one; the fault states of the one-bit profile are not
    reached by honest play)."""
    states, todo = set(prof.roots), list(prof.roots)
    while todo:
        s = todo.pop()
        for w, x, d in moves(table, prof, s):
            if x is None and d not in states:
                states.add(d)
                todo.append(d)
    states = sorted(states, key=repr)
    val, tr, can = chain(states, lambda s: moves(table, prof, s))
    ix = {s: n for n, s in enumerate(states)}
    m = len(states)
    assert can == set(states)
    mat = [[F(int(r == c)) for c in range(m)] for r in range(m)]
    for s in states:
        for w, x, d in tr[s]:
            if x is None:
                mat[ix[s]][ix[d]] -= w
    et = gauss(mat, [F(1)] * m)
    ext = [gauss(mat, [val[i][s] for s in states]) for i in range(3)]
    return (val, {s: et[ix[s]] for s in states},
            [{s: ext[i][ix[s]] for s in states} for i in range(3)])


def ordinary_best(table, prof, states, i):
    best = {s: F(0) for s in states}
    for pol in product((0, 1), repeat=len(states)):
        act = dict(zip(states, pol))
        val, _, _ = chain(states, lambda s: moves(table, prof, s, i, act[s]))
        for s in states:
            best[s] = max(best[s], val[i][s])
    for s in states:
        for a in (0, 1):
            step = sum(w * (x[i] if x is not None else best[d])
                       for w, x, d in moves(table, prof, s, i, a))
            assert step <= best[s], "certificate v >= T v fails"
    return best


def analyse(table, prof, eps):
    states = states_of(table, prof)
    val, et, ext = honest_moments(table, prof, states)
    best = [ordinary_best(table, prof, states, i) for i in range(3)]
    cut = {}
    for r in prof.roots:
        gaps = [eps - (best[i][r] - val[i][r]) for i in range(3)]
        if min(gaps) <= 0:
            return None
        cut[r] = max(1, max(ceil(ext[i][r] / gaps[i]) for i in range(3)))
    return states, val, et, best, cut


def least_horizons(table, prof, states, eps, nmax):
    """Exact least N per root, scanning every n <= nmax (integer arithmetic)."""
    hon = {s: moves(table, prof, s) for s in states}
    dev = {(i, s, a): moves(table, prof, s, i, a) for i in range(3) for s in states for a in (0, 1)}
    S = 1
    for lst in list(hon.values()) + list(dev.values()):
        for w, _, _ in lst:
            S = lcm(S, w.denominator)

    def ints(lst):
        return [(int(w * S), x, d) for w, x, d in lst]
    honI = {s: ints(v) for s, v in hon.items()}
    devI = {k: ints(v) for k, v in dev.items()}
    H = {(i, s): 0 for i in range(3) for s in states}
    B = dict(H)
    scale = 1
    last_bad = {r: 0 for r in prof.roots}
    en, ed = eps.numerator, eps.denominator
    for m in range(1, nmax + 1):
        H1, B1 = {}, {}
        for i in range(3):
            for s in states:
                H1[i, s] = sum(w * ((m - 1) * x[i] * scale if x is not None else H[i, d])
                               for w, x, d in honI[s])
                B1[i, s] = max(sum(w * ((m - 1) * x[i] * scale if x is not None else B[i, d])
                                   for w, x, d in devI[i, s, a]) for a in (0, 1))
        H, B = H1, B1
        scale *= S
        for r in prof.roots:
            if max(B[i, r] - H[i, r] for i in range(3)) * ed > en * m * scale:
                last_bad[r] = m
    return {r: last_bad[r] + 1 for r in prof.roots}


def report(table, prof, eps):
    res = analyse(table, prof, eps)
    assert res is not None, "ordinary regret not below eps"
    states, val, et, best, cut = res
    N = least_horizons(table, prof, states, eps, max(cut.values()))
    r1, r2 = prof.roots
    print("eps=%s %s: E[tau] = %s, %s; ordinary regret = %s; certified cutoff = %s, %s; "
          "least N = %d (level 1), %d (level 2); N*eps^3 = %.1f, %.1f"
          % (eps, prof.name, et[r1], et[r2], max(best[i][r1] - val[i][r1] for i in range(3)),
             cut[r1], cut[r2], N[r1], N[r2], float(N[r1] * eps ** 3), float(N[r2] * eps ** 3)))
    return N[r1], N[r2]


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    table = load_table(args[0] if args else "two_state_game.json")
    print("One-bit profile, p = eps/4:")
    bit = {}
    for den in (2, 3, 4, 5):
        eps = F(1, den)
        bit[eps] = report(table, one_bit(eps / 4), eps)
    lo = min(min(F(n) * e ** 3 for n in v) for e, v in bit.items())
    hi = max(max(F(n) * e ** 3 for n in v) for e, v in bit.items())
    print("range of N*eps^3 over these values: %.2f to %.2f" % (float(lo), float(hi)))

    print("Stationary profiles, all three players Q with r1 at level 1 and r2 at level 2:")
    named = {F(1, 2): (F(1, 3), F(1, 3)), F(1, 3): (F(1, 4), F(1, 4)), F(1, 4): (F(1, 7), F(1, 4))}
    st = {}
    for eps, (r1, r2) in named.items():
        st[eps] = report(table, stationary(r1, r2), eps)
    print("Grid r2 = 1/a, r1 = 1/b (a <= 400, b <= 10^6, geometric grid); the four profiles "
          "with the smallest certified cutoff:")
    avals = sorted({int(round(2 * 1.15 ** j)) for j in range(40)} - {0})
    avals = [a for a in avals if a <= 400]
    bvals = sorted({int(round(2 * 1.2 ** j)) for j in range(70)})
    bvals = [b for b in bvals if b <= 10 ** 6]
    for eps in named:
        cands = []
        for a in avals:
            for b in bvals:
                res = analyse(table, stationary(F(1, b), F(1, a)), eps)
                if res:
                    cands.append((max(res[4].values()), a, b))
        cands.sort()
        found = []
        for _, a, b in cands[:4]:
            prof = stationary(F(1, b), F(1, a))
            states, *_rest, cut = analyse(table, prof, eps)
            N = least_horizons(table, prof, states, eps, max(cut.values()))
            found.append("(1/%d, 1/%d): cutoff %d, least N %d" % (b, a, max(cut.values()), N[prof.roots[0]]))
        print("  eps=%s, %d feasible grid points; (r1, r2) = %s" % (eps, len(cands), "; ".join(found)))
    print("Ratio of least N from level 1, one-bit profile / stationary profile above:")
    for eps in named:
        print("  eps=%s: %d / %d = %.1f" % (eps, bit[eps][0], st[eps][0], bit[eps][0] / st[eps][0]))
    print("PASS: exact least horizons of the listed profiles computed")


if __name__ == "__main__":
    main()
