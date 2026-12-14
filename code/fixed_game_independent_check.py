#!/usr/bin/env python3
"""A separately written exact check of the fixed two-live-state game.

Standard library only; exact rational arithmetic (fractions.Fraction) throughout.
Usage:  python3 -I fixed_game_independent_check.py path/to/two_state_game.json [--long]

What it does
 1. Reads the table from the json and checks it row by row against the rules of
    Section 3.1 of the paper, coded here from the verbal description
    (all W: back to level 1; one Q: up one level, or stop with (L,L,L) at the top
    level; two Q's by the cyclic pair {i,i+1}: L+1 to i, L-2 to i+1, L to the
    third player; three Q's: L-1 to all; L = 16).
 2. Builds two explicit profiles for given eps:
      BIT:   issuer = player 1 (index 0) plays Q with prob. p = eps/4 at both
             levels, others W; a fault bit is set when a live round is a solo Q of
             a non-issuer; after a fault all play W.
      CLOCK: all three play Q with rate r_j at level j, r_2 = d, r_1 = d*r_2,
             d = eps/(64*2)  (stationary in date, depends on level only).
 3. Honest eventual payoff E[X], expected unpaid rounds E[tau] and E[X tau]
    from each live root, by Cramer's rule on the 2x2 (or 4x4 reduced) system.
 4. Honest finite-horizon payoffs two ways (backward recursion; forward
    distribution of the absorption round) and exact best-reply payoffs by
    backward induction over (controller state, rounds left).  Payoff convention:
    the round in which play absorbs pays 0; the terminal vector is paid in each
    later round; horizon-n payoff = total / n; never absorbing pays 0.
 5. Compares: best-reply average <= cap (L+p for BIT, L for CLOCK);
    regret_n <= cap - E[X] + E[X tau]/n (moment bound); for BIT also
    regret_n <= p + L E[tau]/n (Proposition 5.7); recomputes the
    "exact upper cutoff" numbers printed by fixed_game_horizons.py for k=2; for small eps finds, by exact
    recursion up to a horizon beyond the certified cutoff, the least N such that
    the BIT profile has regret <= eps at every n >= N.
Any disagreement is printed with the word DISAGREE and the program exits 1.
"""
import json
import sys
from fractions import Fraction as F
from math import ceil

L = 16
FAIL = []


def disagree(msg):
    FAIL.append(msg)
    print("DISAGREE:", msg)


# ---------------------------------------------------------------- 1. the table
def rule(level, a, k=2):
    """Rules of Section 3.1, coded from the words of the text."""
    nq = sum(a)
    if nq == 0:
        return 1, None
    if nq == 1:
        if level < k:
            return level + 1, None
        return None, (L, L, L)
    if nq == 3:
        return None, (L - 1, L - 1, L - 1)
    # two Q's: find i with {i, i+1 mod 3} the quitting pair
    for i in range(3):
        if a[i] == 1 and a[(i + 1) % 3] == 1:
            pay = [L, L, L]
            pay[i] = L + 1
            pay[(i + 1) % 3] = L - 2
            return None, tuple(pay)
    raise AssertionError


def load(path):
    with open(path, encoding="utf-8") as fh:
        rows = json.load(fh)
    table = {}
    for r in rows:
        key = (r["level"], tuple(r["actions"]))
        if key in table:
            disagree(f"duplicate row {key}")
        nl = r["next_level"]
        pay = None if r["payoff"] is None else tuple(r["payoff"])
        table[key] = (nl, pay)
    return table


def check_table(table):
    keys = {(j, (a, b, c)) for j in (1, 2) for a in (0, 1) for b in (0, 1) for c in (0, 1)}
    if set(table) != keys:
        disagree("json rows are not exactly levels 1,2 x {0,1}^3")
    lines = []
    for key in sorted(keys):
        j, a = key
        got = table.get(key)
        want = rule(j, a)
        ok = got == want
        if not ok:
            disagree(f"row {key}: json {got}, text rule {want}")
        nl, pay = got
        acts = "".join("Q" if x else "W" for x in a)
        res = f"live, to level {nl}" if pay is None else f"stop, pays {pay}"
        lines.append(f"  level {j}  {acts}  {res}  {'agrees' if ok else 'DIFFERS'}")
        if pay is not None and not (14 <= min(pay) and max(pay) <= 17):
            disagree(f"row {key}: payoff outside [14,17]")
    print("Table rows (players 1,2,3; W = action 0, Q = action 1):")
    print("\n".join(lines))


# ---------------------------------------------------------------- 2. profiles
ACTS = [(a, b, c) for a in (0, 1) for b in (0, 1) for c in (0, 1)]


class Profile:
    def __init__(self, kind, eps):
        self.kind = kind
        self.eps = eps
        if kind == "bit":
            self.p = eps / 4
            self.states = [(1, 0), (2, 0), (1, 1), (2, 1)]
            self.cap = L + self.p
        else:
            d = eps / 128
            r2 = d
            r1 = d * r2
            self.rates = {1: r1, 2: r2}
            self.states = [1, 2]
            self.cap = F(L)
        self.roots = [(1, 0), (2, 0)] if kind == "bit" else [1, 2]

    def qprob(self, s, i):
        """prescribed probability that player i plays Q at controller state s"""
        if self.kind == "bit":
            lvl, fault = s
            if fault:
                return F(0)
            return self.p if i == 0 else F(0)
        return self.rates[s]

    def level(self, s):
        return s[0] if self.kind == "bit" else s

    def nxt(self, s, a, new_level):
        if self.kind == "bit":
            lvl, fault = s
            solo_nonissuer = sum(a) == 1 and a[0] == 0
            return (new_level, 1 if (fault or solo_nonissuer) else 0)
        return new_level

    def outcomes(self, table, s, dev=None, dev_act=None):
        """list of (prob, next state or None, payoff or None)"""
        out = []
        for a in ACTS:
            w = F(1)
            for i in range(3):
                if i == dev:
                    if a[i] != dev_act:
                        w = F(0)
                    continue
                q = self.qprob(s, i)
                w *= q if a[i] else 1 - q
            if w == 0:
                continue
            nl, pay = table[(self.level(s), a)]
            out.append((w, None if pay is not None else self.nxt(s, a, nl), pay))
        tot = sum(o[0] for o in out)
        if tot != 1:
            disagree(f"probabilities at {s} sum to {tot}")
        return out


# ---------------------------------------------------------------- 3. moments
def det(m):
    n = len(m)
    if n == 1:
        return m[0][0]
    return sum((-1) ** c * m[0][c] * det([row[:c] + row[c + 1:] for row in m[1:]]) for c in range(n))


def cramer(m, b):
    d = det(m)
    if d == 0:
        raise ZeroDivisionError("singular")
    sol = []
    for c in range(len(m)):
        mc = [row[:c] + [b[r]] + row[c + 1:] for r, row in enumerate(m)]
        sol.append(det(mc) / d)
    return sol


def moments(prof, table):
    """E[X_i], E[tau], E[X_i tau] from the honest (fault-free) roots."""
    st = prof.roots  # honest play never sets the fault bit (checked below)
    idx = {s: n for n, s in enumerate(st)}
    m = [[F(int(r == c)) for c in range(len(st))] for r in range(len(st))]
    term = [[F(0)] * len(st) for _ in range(3)]
    for s in st:
        for w, t, pay in prof.outcomes(table, s):
            if pay is None:
                if t not in idx:
                    disagree(f"honest play leaves the fault-free states: {s}->{t}")
                    continue
                m[idx[s]][idx[t]] -= w
            else:
                for i in range(3):
                    term[i][idx[s]] += w * pay[i]
    ex = [cramer(m, term[i]) for i in range(3)]
    et = cramer(m, [F(1)] * len(st))
    ext = [cramer(m, ex[i]) for i in range(3)]
    return st, ex, et, ext


# ---------------------------------------------------------------- 4. horizons
def backward(prof, table, nmax, keep):
    """honest and best totals for horizons 1..nmax, stored for n in keep."""
    hon = {(i, s): F(0) for i in range(3) for s in prof.states}
    best = dict(hon)
    out = {}
    pre_h = {s: prof.outcomes(table, s) for s in prof.states}
    pre_d = {(i, s, a): prof.outcomes(table, s, i, a)
             for i in range(3) for s in prof.states for a in (0, 1)}
    for m in range(1, nmax + 1):
        nh, nb = {}, {}
        for i in range(3):
            for s in prof.states:
                nh[i, s] = sum(w * ((m - 1) * pay[i] if pay is not None else hon[i, t])
                               for w, t, pay in pre_h[s])
                nb[i, s] = max(sum(w * ((m - 1) * pay[i] if pay is not None else best[i, t])
                                   for w, t, pay in pre_d[i, s, a]) for a in (0, 1))
        hon, best = nh, nb
        if m in keep:
            out[m] = (dict(hon), dict(best))
    return out


def forward_honest(prof, table, root, n):
    """horizon-n honest total from the distribution of the absorption round."""
    dist = {root: F(1)}
    total = [F(0)] * 3
    for t in range(1, n + 1):
        nd = {}
        for s, ps in dist.items():
            for w, nx, pay in prof.outcomes(table, s):
                if pay is None:
                    nd[nx] = nd.get(nx, F(0)) + ps * w
                else:
                    for i in range(3):
                        total[i] += ps * w * pay[i] * (n - t)
        dist = nd
    return total


def check_profile(prof, table, horizons, label):
    st, ex, et, ext = moments(prof, table)
    for i in range(3):
        for r, s in enumerate(st):
            if prof.kind == "bit" and ex[i][r] != L:
                disagree(f"{label}: honest eventual payoff {ex[i][r]} != L")
    slack = min(prof.eps - (prof.cap - ex[i][r]) for i in range(3) for r in range(len(st)))
    big = max(ext[i][r] for i in range(3) for r in range(len(st)))
    cutoff = max(1, ceil(big / slack)) if slack > 0 else None
    print(f"{label}: E[X] = {[str(ex[i][0]) for i in range(3)]} (root 1), "
          f"E[tau] = {[str(x) for x in et]}, certified cutoff = {cutoff}")
    if prof.kind == "bit" and max(et) > 2 * prof.p ** -2:
        disagree(f"{label}: E[tau] above k p^-k")
    res = backward(prof, table, max(horizons), set(horizons))
    worst = F(0)
    for n in horizons:
        hon, best = res[n]
        for r, s in enumerate(st):
            fw = forward_honest(prof, table, s, n)
            for i in range(3):
                if fw[i] != hon[i, s]:
                    disagree(f"{label} n={n} root {s} player {i+1}: forward {fw[i]} backward {hon[i, s]}")
                reg = (best[i, s] - hon[i, s]) / n
                worst = max(worst, reg)
                if best[i, s] / n > prof.cap:
                    disagree(f"{label} n={n}: best average above cap")
                if reg > prof.cap - ex[i][r] + ext[i][r] / n:
                    disagree(f"{label} n={n}: regret above moment bound")
                if prof.kind == "bit" and reg > prof.p + L * et[r] / n:
                    disagree(f"{label} n={n}: regret above p + L E[tau]/n")
                if reg < 0:
                    disagree(f"{label} n={n}: negative regret")
    print(f"  exact best replies at n = {horizons}: largest regret "
          f"{float(worst):.6g}; all bounds hold" if not FAIL else "")
    return cutoff, st, ex, et, ext


def least_uniform_N(eps, table):
    """BIT profile: exact regret at every n up to the certified cutoff."""
    prof = Profile("bit", eps)
    st, ex, et, ext = moments(prof, table)
    slack = eps - prof.p
    big = max(ext[i][r] for i in range(3) for r in range(2))
    cutoff = ceil(big / slack)
    hon = {(i, s): F(0) for i in range(3) for s in prof.states}
    best = dict(hon)
    pre_h = {s: prof.outcomes(table, s) for s in prof.states}
    pre_d = {(i, s, a): prof.outcomes(table, s, i, a)
             for i in range(3) for s in prof.states for a in (0, 1)}
    last_bad = {s: 0 for s in st}
    for m in range(1, cutoff + 1):
        nh, nb = {}, {}
        for i in range(3):
            for s in prof.states:
                nh[i, s] = sum(w * ((m - 1) * pay[i] if pay is not None else hon[i, t])
                               for w, t, pay in pre_h[s])
                nb[i, s] = max(sum(w * ((m - 1) * pay[i] if pay is not None else best[i, t])
                                   for w, t, pay in pre_d[i, s, a]) for a in (0, 1))
        hon, best = nh, nb
        for s in st:
            if max(best[i, s] - hon[i, s] for i in range(3)) > eps * m:
                last_bad[s] = m
    print(f"BIT eps={eps}: certified cutoff {cutoff}; exact recursion to n={cutoff}: "
          f"least uniform N for this profile = {[last_bad[s] + 1 for s in st]} (roots 1, 2)")


def main():
    args = [x for x in sys.argv[1:] if not x.startswith("--")]
    path = args[0] if args else "two_state_game.json"
    table = load(path)
    check_table(table)
    horizons = [1, 2, 3, 5, 8, 11, 20, 40, 80]
    printed_cutoffs = {("bit", F(1, 10)): 349867, ("clock", F(1, 10)): 37431464825,
                   ("bit", F(1, 100)): 342186667, ("clock", F(1, 100)): 374144824397305}
    for eps in (F(1, 2), F(1, 10), F(1, 100)):
        for kind in ("bit", "clock"):
            prof = Profile(kind, eps)
            cut, *_ = check_profile(prof, table, horizons, f"{kind.upper()} eps={eps}")
            if (kind, eps) in printed_cutoffs and printed_cutoffs[kind, eps] != cut:
                disagree(f"cutoff {kind} {eps}: fixed_game_horizons.py {printed_cutoffs[kind, eps]}, here {cut}")
            elif (kind, eps) in printed_cutoffs:
                print(f"  cutoff agrees with fixed_game_horizons.py ({cut})")
    least_uniform_N(F(1, 2), table)
    if "--long" in sys.argv:
        least_uniform_N(F(1, 3), table)
    if FAIL:
        print(f"{len(FAIL)} DISAGREEMENTS")
        sys.exit(1)
    print("PASS: table matches the text rules; moments, finite-horizon best replies and cutoffs agree")


if __name__ == "__main__":
    main()
