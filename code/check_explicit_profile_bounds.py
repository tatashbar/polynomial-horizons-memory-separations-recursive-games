#!/usr/bin/env python3
"""Exact check of the explicit bounds stated for the two explicit profiles of G_k, k = 1..4.

One-bit profile (p = eps/4), eps in {1, 1/2, 1/10}:
  * honest eventual payoff L = 16 for every player, from every level;
  * E[tau] <= k p^-k from every level;
  * ordinary best-reply value of every player <= L + p (computed exactly: largest value over
    deterministic stationary policies on the 2k controller states, certified by v >= T v,
    which bounds every history-dependent deviation in this model with nonnegative payoffs);
  * at n = (64/3) k 4^k eps^-(k+1) the bound p + L E[tau]/n is at most eps.
Stationary profile with delta = eps/(8k), r_k = delta, r_j = delta * prod_{a>j} r_a,
eps in {1, 1/2, 1/10}, and also with delta = eps/(64k):
  * r_j = delta^(2^(k-j)) and every singleton probability G_j = 3 r_j (1-r_j)^2 >= 2 r_j;
  * every ordinary best-reply value <= L (certified as above);
  * honest eventual payoff >= L - 2k delta (= L - eps/4 for delta = eps/(8k));
  * E[tau] <= k (1 + 2^-k delta^-(2^k - 1)) from every level.
The program checks these numbers for the listed eps and k only.

Usage: python3 check_explicit_profile_bounds.py      Run time about 5 s.
"""
from fractions import Fraction as F
from itertools import product

L = 16
ACTS = tuple(product((0, 1), repeat=3))


def row(k, j, a):
    q = [i for i in range(3) if a[i]]
    if not q:
        return 1, None
    if len(q) == 1:
        return (j + 1, None) if j < k else (None, (L,) * 3)
    if len(q) == 3:
        return None, (L - 1,) * 3
    i = next(i for i in q if (i + 1) % 3 in q)
    x = [L] * 3
    x[i], x[(i + 1) % 3] = L + 1, L - 2
    return None, tuple(x)


def moves(k, probs, update, s, focal=None, act=None):
    pr = probs(s)
    out = []
    for a in ACTS:
        if focal is not None and a[focal] != act:
            continue
        w = F(1)
        for i in range(3):
            if i != focal:
                w *= pr[i] if a[i] else 1 - pr[i]
        if w:
            nl, pay = row(k, s[0], a)
            out.append((w, pay, None) if pay else (w, None, update(s, a, nl)))
    return out


def solve(mat, rhs):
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


def values(states, trans, i):
    """Eventual payoff of player i (0 where absorption is impossible) and E[tau]
    (None unless absorption is certain from every state that can reach it)."""
    tr = {s: trans(s) for s in states}
    can = {s for s in states if any(x for _, x, _ in tr[s])}
    grow = True
    while grow:
        grow = False
        for s in states:
            if s not in can and any(x is None and d in can for _, x, d in tr[s]):
                can.add(s)
                grow = True
    live = [s for s in states if s in can]
    ix = {s: n for n, s in enumerate(live)}
    mat = [[F(int(r == c)) for c in range(len(live))] for r in range(len(live))]
    rhs = [F(0)] * len(live)
    for s in live:
        for w, x, d in tr[s]:
            if x is None:
                if d in ix:
                    mat[ix[s]][ix[d]] -= w
            else:
                rhs[ix[s]] += w * x[i]
    v = solve(mat, rhs) if live else []
    return {s: (v[ix[s]] if s in ix else F(0)) for s in states}


def expected_tau(states, trans):
    ix = {s: n for n, s in enumerate(states)}
    mat = [[F(int(r == c)) for c in range(len(states))] for r in range(len(states))]
    for s in states:
        for w, x, d in trans(s):
            if x is None:
                mat[ix[s]][ix[d]] -= w
    t = solve(mat, [F(1)] * len(states))
    return {s: t[ix[s]] for s in states}


def best_value(k, probs, update, states, i):
    best = {s: F(0) for s in states}
    for pol in product((0, 1), repeat=len(states)):
        act = dict(zip(states, pol))
        v = values(states, lambda s: moves(k, probs, update, s, i, act[s]), i)
        for s in states:
            best[s] = max(best[s], v[s])
    for s in states:
        for a in (0, 1):
            assert sum(w * (x[i] if x else best[d]) for w, x, d in
                       moves(k, probs, update, s, i, a)) <= best[s]
    return best


def one_bit(k, eps):
    p = eps / 4

    def probs(s):
        return (F(0),) * 3 if s[1] else (p, F(0), F(0))

    def update(s, a, nl):
        return (nl, s[1] or (sum(a) == 1 and a[0] == 0))
    honest = [(j, False) for j in range(1, k + 1)]
    allst = honest + [(j, True) for j in range(1, k + 1)]
    tr = lambda s: moves(k, probs, update, s)
    et = expected_tau(honest, tr)
    for i in range(3):
        v = values(honest, tr, i)
        assert all(v[s] == L for s in honest)
        b = best_value(k, probs, update, allst, i)
        assert all(b[s] <= L + p for s in honest)
    assert all(et[s] <= k * p ** -k for s in honest)
    n = F(64, 3) * k * 4 ** k * eps ** -(k + 1)
    assert p + L * max(et.values()) / n <= eps
    print("one-bit k=%d eps=%s: E[tau] from levels 1..k = %s <= k p^-k = %s; honest payoff 16; "
          "ordinary best <= L + p; p + L max E[tau]/n <= eps at n = (64/3) k 4^k eps^-(k+1) = %.6g"
          % (k, eps, [str(et[s]) for s in honest], k * p ** -k, float(n)))


def stationary(k, eps, factor):
    delta = eps / (factor * k)
    r = {k: delta}
    for j in range(k - 1, 0, -1):
        prod_ = F(1)
        for a in range(j + 1, k + 1):
            prod_ *= r[a]
        r[j] = delta * prod_
    for j in range(1, k + 1):
        assert r[j] == delta ** (2 ** (k - j))
        assert 3 * r[j] * (1 - r[j]) ** 2 >= 2 * r[j]
    probs = lambda s: (r[s[0]],) * 3
    update = lambda s, a, nl: (nl, None)
    st = [(j, None) for j in range(1, k + 1)]
    tr = lambda s: moves(k, probs, update, s)
    et = expected_tau(st, tr)
    bound_tau = k * (1 + F(1, 2 ** k) * delta ** -(2 ** k - 1))
    assert all(et[s] <= bound_tau for s in st)
    low = []
    for i in range(3):
        v = values(st, tr, i)
        assert all(v[s] >= L - 2 * k * delta for s in st)
        low.append(min(v.values()))
        b = best_value(k, probs, update, st, i)
        assert all(b[s] <= L for s in st)
    print("stationary k=%d eps=%s delta=eps/(%dk): honest payoff >= L - %.3g (bound L - 2k delta = L - %.3g); "
          "ordinary best <= L; E[tau] <= k(1 + 2^-k delta^-(2^k-1)) (largest E[tau] %.4g, bound %.4g)"
          % (k, eps, factor, float(L - min(low)), float(2 * k * delta), float(max(et.values())), float(bound_tau)))


def main():
    for k in (1, 2, 3, 4):
        for eps in (F(1), F(1, 2), F(1, 10)):
            one_bit(k, eps)
    for k in (1, 2, 3, 4):
        for eps in (F(1), F(1, 2), F(1, 10)):
            stationary(k, eps, 8)
        stationary(k, F(1, 10), 64)
    print("PASS: explicit bounds of the one-bit and stationary profiles, k = 1..4")


if __name__ == "__main__":
    main()
