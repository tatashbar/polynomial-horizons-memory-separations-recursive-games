#!/usr/bin/env python3
"""Exact tables, constructive bounds, and finite best replies. No floats in checks."""
import argparse
from fractions import Fraction as F
from itertools import product
from math import ceil, prod
import json

L = 16
ACTIONS = tuple(product((0, 1), repeat=3))


def row(k, j, a):
    """j starts at 1. (next level or None, terminal vector or None)."""
    q = [i for i, act in enumerate(a) if act]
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


def rare_rates(k, delta):
    rates = [F(0)] * k
    suffix = F(1)
    for j in reversed(range(k)):
        rates[j] = delta * suffix
        suffix *= rates[j]
    assert all(rates[j] == delta ** (2 ** (k-j-1)) for j in range(k))
    return rates


def events(k, state, profile, focal=None, act=None):
    j, fault = state
    if profile["kind"] == "bit":
        p = (F(0),)*3 if fault else (profile["p"], F(0), F(0))
    else:
        p = (profile["rates"][j-1],)*3
    for a in ACTIONS:
        if focal is not None and a[focal] != act:
            continue
        w = prod(p[i] if a[i] else 1-p[i] for i in range(3) if i != focal)
        if not w:
            continue
        dest, x = row(k, j, a)
        new_fault = bool(fault or (profile["kind"] == "bit" and (a[1] or a[2])))
        yield w, (dest, new_fault) if dest is not None else None, x


def solve(mat, rhs):
    """Rational Gaussian elimination."""
    n = len(mat)
    a = [list(map(F, mat[i])) + [F(rhs[i])] for i in range(n)]
    for j in range(n):
        pivot = next(i for i in range(j,n) if a[i][j])
        a[j], a[pivot] = a[pivot], a[j]
        x = a[j][j]
        a[j] = [y/x for y in a[j]]
        for i in range(n):
            if i != j and a[i][j]:
                x = a[i][j]
                a[i] = [y-x*z for y,z in zip(a[i], a[j])]
    return [r[-1] for r in a]


def moments(k, profile):
    """Honesty never enters a fault state. Solve its absorbing chain exactly."""
    states = [(j, False) for j in range(1,k+1)]
    chain = [list(events(k, s, profile)) for s in states]
    mat = [[F(i == j) for j in range(k)] for i in range(k)]
    term = [[F(0)]*k for _ in range(3)]
    for i, transitions in enumerate(chain):
        assert sum(w for w, _, _ in transitions) == 1
        for w, dest, x in transitions:
            if x is None:
                assert dest in states
                mat[i][states.index(dest)] -= w
            else:
                for j in range(3):
                    term[j][i] += w*x[j]
    delay = solve(mat, [1]*k)
    values = [solve(mat,t) for t in term]
    weighted = [solve(mat,v) for v in values]
    assert all(t >= 1 for t in delay)
    assert all(0 <= weighted[i][s] <= 17*delay[s] for i in range(3) for s in range(k))
    return delay, values, weighted


def dp(k, profile, n):
    """Total payoff; each live round is unpaid. Max over both focal actions."""
    states = [(j, b) for j in range(1,k+1)
              for b in ((False, True) if profile["kind"] == "bit" else (False,))]
    honest = {(i,s): F(0) for i in range(3) for s in states}
    best = honest.copy()
    for m in range(1,n+1):
        h1, b1 = {}, {}
        for i,s in honest:
            def step(trans, continuation):
                return sum(w*((m-1)*x[i] if x is not None else continuation[i,d])
                           for w,d,x in trans)
            h1[i,s] = step(events(k,s,profile), honest)
            b1[i,s] = max(step(events(k,s,profile,i,a),best) for a in (0,1))
            assert b1[i,s] >= h1[i,s]
        honest, best = h1, b1
    return honest, best


def verify(k, epsilon):
    for j in range(1,k+1):
        for a in ACTIONS:
            d,x = row(k,j,a)
            if d is not None:
                assert x is None and (d == 1 if sum(a)==0 else d==j+1)
            else:
                assert min(x)>=L-2 and max(x)<=L+1
                assert sum(x)==3*L-{1:0,2:1,3:3}[sum(a)]
    p = epsilon/4
    for profile in ({"kind":"bit","p":p},
                    {"kind":"clock","rates":rare_rates(k,epsilon/(64*k))}):
        delay, values, weighted = moments(k,profile)
        cap = L+p if profile["kind"]=="bit" else F(L)
        states = [(j,b) for j in range(1,k+1)
                  for b in ((False,True) if profile["kind"]=="bit" else (False,))]
        def bound(s):
            return L if s[1] else cap
        for s in states:
            for i in range(3):
                for act in (0,1):
                    trans = list(events(k,s,profile,i,act))
                    assert sum(w for w,_,_ in trans)==1
                    assert sum(w*(x[i] if x is not None else bound(d))
                               for w,d,x in trans)<=bound(s)
            if profile["kind"]=="clock":
                r = profile["rates"][s[0]-1]
                for i in range(3):
                    for act in (0,1):
                        centered = sum(w*(x[i]-L) for w,_,x in events(k,s,profile,i,act)
                                       if x is not None)
                        assert centered == -r*act
                    assert sum(w*(x[i]-L) for w,_,x in events(k,s,profile)
                               if x is not None)==-r*r
        if profile["kind"]=="bit":
            assert all(v == [F(L)]*k for v in values)
            assert max(delay) <= k*p**(-k)
        slack = min(epsilon-(cap-v) for vals in values for v in vals)
        assert slack > 0
        cutoff = max(1,ceil(max(max(vals) for vals in weighted)/slack))
        assert all(cap-values[i][s]+weighted[i][s]/cutoff <= epsilon
                   for i in range(3) for s in range(k))
        # The pointwise upper bound above is all-horizon. DP separately tests
        # specific small horizons with no restriction on the deviator.
        for n in (1,2,5,11):
            h,b = dp(k,profile,n)
            for i in range(3):
                for j in range(1,k+1):
                    s=(j,False)
                    assert b[i,s]/n <= cap
                    assert h[i,s]/n >= values[i][j-1]-weighted[i][j-1]/n
        print(f"k={k}; eps={epsilon}; {profile['kind']}; "
              f"exact upper cutoff={cutoff}; best replies checked at n=1,2,5,11")


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--export",type=int,metavar="K")
    args=parser.parse_args()
    if args.export is not None:
        k=args.export
        if k<1:
            parser.error("K must be positive")
        print(json.dumps([
            dict(level=j, actions=a, next_level=row(k,j,a)[0], payoff=row(k,j,a)[1])
            for j in range(1,k+1) for a in ACTIONS], indent=2))
    else:
        for k in (1,2,3,4):
            for e in (F(1,10),F(1,100)):
                verify(k,e)
        print("PASS: literal rows, constructions, certified cutoffs, and exact best replies")
