#!/usr/bin/env python3
"""Exact checks for the example of the appendix on discounted branches (game H, exact rationals).

Game H: three players (indices 0, 1, 2 for players 1, 2, 3), live states s and t, labels W = 0 and
Q = 1; the 16 rows are in discounted_branch_game.json.  The program

  1. reads the data file and checks each row against the rules of the table stated in words;
  2. checks membership in the class: collapsed kernels, kappa = 1/1000, terminal payoffs in
     [1/10, 4]; every row with a Q of player i never stays, is absorbed with probability >= 1/2 and
     pays i at least 1; against peers who always play W, the best stationary deterministic reply of
     each player (four policies) gets exactly 1, so the natives are 1;
  3. checks that the profile in which all players play Q at both states has regret 0 (every
     unilateral deviation at date 0 leads to a row that is absorbed at date 0 and pays the deviator
     the same), and that in the variant H^delta every such deviation loses exactly delta;
  4. evaluates the eleven equations of the discounted branch (Q-equations of the five quitting
     pairs, W-equations divided by d of all six pairs) at d = 0 and the base point, checks that all
     residuals vanish, computes the 11 x 11 Jacobian exactly (forward-mode dual numbers over
     Fractions), checks its block lower triangular form and its determinant -7997/8000000, and
     computes the first-order coefficients V'(0), z'(0) exactly;
  5. derives from the table the surplus vectors used in the occupation lemma and the weighted
     surpluses used at state t, and checks every numerical constant of the proof of part (b), and
     of the corollary and of part (d);
  6. checks the occupation identity and the three inequalities of the occupation lemma exactly on
     the 694 of the 729 stationary profiles with quit probabilities in {0, 1/3, 1} at both states
     under which play is absorbed with probability 1;
  7. lists the pure stationary discounted equilibria for beta = 99/100, 999/1000, 9999/10000
     (one-shot deviation check with exact values) and checks that there are exactly three.

Not checked: the branch at any d > 0 (no equation is solved; the existence of the branch for small
d > 0 is the implicit function argument of the paper); mixed stationary discounted equilibria other
than the branch; any statement about all profiles, which is proved in the paper.  No floating
point is used; decimal numbers are printed from exact fractions.

Usage: python3 check_discounted_branch_example.py      Run time about 3 s.
"""
import json
import sys
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path

K = F(1, 1000)
DSTAR = 1 - K / 2
STATES = ("s", "t")
OTHER = {"s": "t", "t": "s"}


def dec(x, n=7):
    """Decimal string of a Fraction, rounded to n places (exact integer arithmetic)."""
    x = F(x)
    sign = "-" if x < 0 else ""
    x = abs(x)
    q = (x * 10 ** n + F(1, 2)).__floor__()
    s = str(q).rjust(n + 1, "0")
    return sign + s[:-n] + "." + s[-n:]


def rule(u, S):
    """The row at state u when exactly the players in S play Q, from the rules in words:
    (stay, cross, absorb, terminal payoff vector or None)."""
    S = frozenset(S)
    if not S:
        return (F(1), F(0), F(0), None)
    if len(S) >= 2:
        if u == "t" and {0, 1} <= S:
            return (F(0), F(0), F(1), (F(1), F(1), F(4)))
        return (F(0), F(0), F(1), (F(1), F(1), F(1)))
    j = next(iter(S))
    if u == "s":
        if j == 2:   # crosses with probability 1/2; on absorption R = 1 + 2(1/5, -2/5, 0)
            return (F(0), F(1, 2), F(1, 2), (F(7, 5), F(1, 5), F(1)))
        b = ((0, F(3, 20), -F(1, 20)), (-F(1, 20), 0, F(1, 20)))[j]
        return (F(0), F(0), F(1), tuple(1 + F(x) for x in b))
    if j == 2:
        return (F(0), F(0), F(1), (F(1, 10), F(1, 10), F(1)))
    b = ((0, F(1, 2), F(1, 3)), (1, 0, F(1, 3)))[j]   # crosses with probability kappa
    return (F(0), K, 1 - K, tuple(1 + F(x) / (1 - K) for x in b))


def load():
    data = json.loads(Path(__file__).with_name("discounted_branch_game.json").read_text())
    tab = {}
    for r in data:
        u, a = r["state"], tuple(r["actions"])
        tab[(u, a)] = (F(r["stay"]), F(r["cross"]), F(r["absorb"]),
                       None if r["payoff"] is None else tuple(F(x) for x in r["payoff"]))
    return tab


TAB = load()


def row(u, S):
    return TAB[(u, tuple(1 if i in S else 0 for i in range(3)))]


def check_table():
    assert len(TAB) == 16
    for u in STATES:
        for a in product((0, 1), repeat=3):
            S = {i for i in range(3) if a[i]}
            assert TAB[(u, a)] == rule(u, S), (u, a)
            st, cr, ab, R = TAB[(u, a)]
            assert st + cr + ab == 1 and (R is None) == (ab == 0)
    print("1. table: the 16 rows of the data file follow the rules of the table")
    for u in STATES:
        for a in product((0, 1), repeat=3):
            st, cr, ab, R = TAB[(u, a)]
            lab = "".join("WQ"[x] for x in a)
            print(f"   {u} {lab}: stay {st}, cross {cr}, absorb {ab}, payoff "
                  + ("-" if R is None else "(" + ", ".join(map(str, R)) + ")"))


def check_class():
    ent = [x for v in TAB.values() for x in v[:3] if x > 0]
    pay = [x for v in TAB.values() if v[3] for x in v[3]]
    assert min(ent) == K and min(pay) == F(1, 10) and max(pay) == 4
    for i in range(3):
        for u in STATES:
            for n in range(3):
                for S in combinations([j for j in range(3) if j != i], n):
                    st, cr, ab, R = row(u, set(S) | {i})
                    assert st == 0 and ab >= F(1, 2) and R[i] >= 1
        best = None
        for pol in product((0, 1), repeat=2):   # peers always W; i's stationary deterministic policy
            r = {}
            for ui, u in enumerate(STATES):
                r[u] = row(u, {i} if pol[ui] else set())
            # values: x_u = absorb_u R_i + stay_u x_u + cross_u x_other; a state that always stays pays 0
            xs = xt = None
            if r["s"][0] == 1:
                xs = F(0)
            if r["t"][0] == 1:
                xt = F(0)
            if xs is None and xt is None:
                a11, a12, a21, a22 = 1 - r["s"][0], -r["s"][1], -r["t"][1], 1 - r["t"][0]
                bs = r["s"][2] * r["s"][3][i]
                bt = r["t"][2] * r["t"][3][i]
                de = a11 * a22 - a12 * a21
                xs, xt = (bs * a22 - a12 * bt) / de, (a11 * bt - a21 * bs) / de
            elif xs is None:
                xs = (r["s"][2] * r["s"][3][i] + r["s"][1] * xt) / (1 - r["s"][0])
            elif xt is None:
                xt = (r["t"][2] * r["t"][3][i] + r["t"][1] * xs) / (1 - r["t"][0])
            best = max(xs, xt) if best is None else max(best, xs, xt)
        assert best == 1
    print("2. class: kappa = 1/1000; terminal payoffs in [1/10, 4] (divide by 4 for [0,1]);"
          " every row with a Q of i is absorbed w.p. >= 1/2 and pays i >= 1; natives = 1")


def check_all_quit():
    for u in STATES:
        st, cr, ab, Rall = row(u, {0, 1, 2})
        assert ab == 1
        for i in range(3):
            st2, cr2, ab2, R2 = row(u, {0, 1, 2} - {i})
            assert ab2 == 1 and R2[i] == Rall[i]
    delta = F(1, 10**10)
    for u in STATES:   # variant: QQQ raised by delta for everybody
        Rall = tuple(x + delta for x in row(u, {0, 1, 2})[3])
        for i in range(3):
            assert Rall[i] - row(u, {0, 1, 2} - {i})[3][i] == delta
    print("3. all-Q: every unilateral deviation at date 0 is absorbed at date 0 with the same payoff"
          " (regret 0 at every horizon, weak); in H^delta each deviation loses delta")


# ---------------- the eleven equations of the branch ----------------
class Dual:
    def __init__(self, v, g):
        self.v, self.g = v, g

    def _c(self, o):
        return o if isinstance(o, Dual) else Dual(F(o), [F(0)] * len(self.g))

    def __add__(self, o):
        o = self._c(o)
        return Dual(self.v + o.v, [a + b for a, b in zip(self.g, o.g)])
    __radd__ = __add__

    def __sub__(self, o):
        o = self._c(o)
        return Dual(self.v - o.v, [a - b for a, b in zip(self.g, o.g)])

    def __rsub__(self, o):
        return self._c(o) - self

    def __mul__(self, o):
        o = self._c(o)
        return Dual(self.v * o.v, [self.v * b + o.v * a for a, b in zip(self.g, o.g)])
    __rmul__ = __mul__


# unknowns in the order of the paper: V_s1, V_s2, V_t1, V_t2, z_t2, z_t1, V_s3, V_t3, z_s1, z_s2, z_s3
NAMES = ["V_s1", "V_s2", "V_t1", "V_t2", "z_t2", "z_t1", "V_s3", "V_t3", "z_s1", "z_s2", "z_s3"]
EQS = ["Q_s1", "Q_s2", "Q_t1", "Q_t2", "G_t1", "G_t2", "Q_s3", "G_t3", "G_s1", "G_s2", "G_s3"]


def outcome(u, S, i, V):
    st, cr, ab, R = row(u, S)
    out = F(0)
    if st:
        out = st * V[u][i] + out
    if cr:
        out = cr * V[OTHER[u]][i] + out
    if ab:
        out = out + ab * R[i]
    return out


def equations(y, d):
    V = {"s": [y[0], y[1], y[6]], "t": [y[2], y[3], y[7]]}
    z = {"s": [y[8], y[9], y[10]], "t": [y[5], y[4], F(0)]}
    p = {u: [d * z[u][j] for j in range(3)] for u in STATES}
    res = {}
    for (u, i) in (("s", 0), ("s", 1), ("s", 2), ("t", 0), ("t", 1)):
        others = [j for j in range(3) if j != i]
        e = F(0)
        for n in range(3):
            for S in combinations(others, n):
                pr = F(1)
                for j in others:
                    pr = (p[u][j] if j in S else 1 - p[u][j]) * pr
                e = pr * outcome(u, set(S) | {i}, i, V) + e
        res[f"Q_{u}{i+1}"] = (1 + d) * V[u][i] - e
    for (u, i) in product(STATES, range(3)):
        others = [j for j in range(3) if j != i]
        e = F(0)
        for n in (1, 2):
            for S in combinations(others, n):
                S = list(S)
                pr = z[u][S[0]] * 1
                for j in S[1:]:
                    pr = p[u][j] * pr
                for j in others:
                    if j not in S:
                        pr = (1 - p[u][j]) * pr
                e = pr * (outcome(u, set(S), i, V) - V[u][i]) + e
        res[f"G_{u}{i+1}"] = V[u][i] - e
    return [res[nm] for nm in EQS]


def det(M):
    M = [list(r) for r in M]
    n, s = len(M), F(1)
    for c in range(n):
        piv = next((r for r in range(c, n) if M[r][c] != 0), None)
        if piv is None:
            return F(0)
        if piv != c:
            M[c], M[piv] = M[piv], M[c]
            s = -s
        s *= M[c][c]
        for r in range(c + 1, n):
            f = M[r][c] / M[c][c]
            M[r] = [a - f * b for a, b in zip(M[r], M[c])]
    return s


def solve(M, b):
    n = len(b)
    A = [list(M[i]) + [b[i]] for i in range(n)]
    for c in range(n):
        piv = next(r for r in range(c, n) if A[r][c] != 0)
        A[c], A[piv] = A[piv], A[c]
        for r in range(n):
            if r != c and A[r][c] != 0:
                f = A[r][c] / A[c][c]
                A[r] = [a - f * bb for a, bb in zip(A[r], A[c])]
    return [A[i][n] / A[i][i] for i in range(n)]


def check_branch():
    y0 = [F(1)] * 4 + [F(1), F(2), F(1), F(1), F(100), F(120), F(35)]
    n = 12
    Y = [Dual(y0[i], [F(1 if j == i else 0) for j in range(n)]) for i in range(11)]
    D = Dual(F(0), [F(1 if j == 11 else 0) for j in range(n)])
    Fs = equations(Y, D)
    assert all(f.v == 0 for f in Fs)
    J = [f.g[:11] for f in Fs]
    Jd = [f.g[11] for f in Fs]
    blocks = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 8), (8, 11)]
    for (a, b) in blocks:   # nothing to the right of each diagonal block
        for r in range(a, b):
            assert all(J[r][c] == 0 for c in range(b, 11)), (EQS[r])
    diag = [J[0][0], J[1][1], J[2][2], J[3][3], J[4][4], J[5][5]]
    assert diag == [1, 1, 1, 1, -1, -F(1, 2)]
    B2 = [r[6:8] for r in J[6:8]]
    assert B2 == [[1, -F(1, 2)], [-3 * K, 4]]
    B3 = [r[8:11] for r in J[8:11]]
    assert B3 == [[0, F(1, 20), -F(1, 5)], [-F(3, 20), 0, F(2, 5)], [F(1, 20), -F(1, 20), 0]]
    assert det(B2) == 4 - 3 * K / 2 and det(B3) == -F(1, 2000)
    dt = det(J)
    assert dt == -(4 - 3 * K / 2) / 4000 == -F(7997, 8000000)
    y1 = solve(J, [-a for a in Jd])
    first = dict(zip(NAMES, y1))
    Z3 = (2 - 4 * K) / (4 - 3 * K / 2)
    assert first["V_s1"] == first["V_s2"] == -1
    assert first["V_t1"] == first["V_t2"] == -1 - K
    assert first["z_t2"] == -2 - K and first["z_t1"] == -6 - 2 * K
    assert first["V_t3"] == Z3 == F(3992, 7997) and first["V_s3"] == Z3 / 2 - 1
    # player 3's Q at t: beta(1 + 3 p_t1 p_t2) has derivative -1 at d = 0
    assert first["V_t3"] + 1 > 0
    print("4. branch at d = 0: all eleven residuals vanish; Jacobian block lower triangular with diagonal"
          " blocks 1,1,1,1,-1,-1/2, det 4-3k/2, det -1/2000; det J =", dt)
    for nm in NAMES:
        print(f"   d/dd {nm} at 0 = {first[nm]}  ({dec(first[nm], 6)})")
    print("   margin of player 3 at t, first order: V_t3'(0) + 1 =", first["V_t3"] + 1)


def surplus(u, S, i):
    st, cr, ab, R = row(u, S)
    return ab * (R[i] - 1) if ab else F(0)


def check_margins():
    # surpluses of the occupation lemma
    sv = {(u, "".join("WQ"[int(i in S)] for i in range(3))): tuple(surplus(u, S, i) for i in range(3))
          for u in STATES for n in range(1, 4) for S in map(set, combinations(range(3), n))}
    expect = {("s", "QWW"): (0, F(3, 20), -F(1, 20)), ("s", "WQW"): (-F(1, 20), 0, F(1, 20)),
              ("s", "WWQ"): (F(1, 5), -F(2, 5), 0), ("t", "QWW"): (0, F(1, 2), F(1, 3)),
              ("t", "WQW"): (1, 0, F(1, 3)), ("t", "WWQ"): (-F(9, 10), -F(9, 10), 0),
              ("t", "QQW"): (0, 0, 3), ("t", "QQQ"): (0, 0, 3)}
    for key, v in sv.items():
        assert v == tuple(F(x) for x in expect.get(key, (0, 0, 0))), key
    mx = [max(v[3][i] for v in TAB.values() if v[3]) for i in range(3)]
    assert mx[0] == 1 + 1 / (1 - K) and mx[1] == 1 + F(1, 2) / (1 - K)

    def w12(u, S):   # weighted payoff of players 1 and 2 (weights 1, 2) minus 3, cross valued at maxima
        st, cr, ab, R = row(u, S)
        return ab * (R[0] + 2 * R[1] - 3) + cr * (mx[0] + 2 * mx[1] - 3)
    assert w12("t", {0}) == w12("t", {1}) == 1 + 2 * K / (1 - K)
    assert w12("t", {2}) == -F(27, 10)
    assert all(w12("t", set(S)) == 0 for n in (2, 3) for S in combinations(range(3), n))
    print("5. surpluses of the table as used in the occupation lemma and at state t: as stated")
    eps, b, eta, c, theta = F(1, 10**9), F(1, 10**5), F(1, 10**4), F(3, 1000), F(1, 10**4)
    L0 = 1 - eps - b - K
    wstar = (L0 / 20 - 3 * eps - 3 * b) / (F(7, 5) / DSTAR + F(1, 20) + 1 / (6 * DSTAR))
    qbad = 3 * eps / eta + b / c
    wbar = (F(3, 20) + eta) / (F(3, 20) + F(3, 20) / DSTAR)
    U3 = 1 + F(1, 20) + (1 / (6 * DSTAR) - F(1, 20)) * wbar + 3 * c
    Mstar = (F(27, 10) * (1 - c) - 3 * eta) / (F(37, 10) + 2 * K / (1 - K))
    Kcount = wstar - 4 * qbad - 100 * b
    Psup = Kcount / 2
    D3 = 1 + F(99, 100) * Mstar / 6 - theta / 2
    gain = Psup * (D3 - U3)
    for nm, v in (("w_*", wstar), ("q_bad", qbad), ("w_bar", wbar), ("U_3", U3), ("M_*", Mstar),
                  ("K lower bound", Kcount), ("P(T_sup finite) lower bound", Psup), ("D_3", D3),
                  ("D_3 - U_3", D3 - U3), ("gain lower bound", gain)):
        print(f"   {nm:30s} = {dec(v, 9)}")
    assert wstar > F(308, 10000) and qbad < F(3364, 10**6) and wbar < F(5003, 10000)
    assert U3 < F(11175, 10000) and Mstar > F(727, 1000) and Kcount > F(164, 10000)
    assert Psup > F(82, 10000) and D3 > F(11199, 10000) and D3 - U3 > F(24, 10000)
    assert gain > F(19, 10**6) and gain > eps
    # constants of the corollary and of part (d)
    assert F(1, 10**5) - 6 * F(1, 10**6) == F(4, 10**6)
    assert F(5, 10**10) + 2 * (F(1, 10**10) + F(1, 10**10)) <= F(1, 10**9)
    print("   corollary: 1e-5 - 6e-6 = 4e-6; part (d): 5e-10 + 2(1e-10 + 1e-10) <= 1e-9")


def check_identity():
    subsets = [set(S) for n in range(4) for S in combinations(range(3), n)]
    grid = (F(0), F(1, 3), F(1))
    count = 0
    for ps in product(grid, repeat=6):
        p = {"s": ps[:3], "t": ps[3:]}

        def P(u, S):
            r = F(1)
            for j in range(3):
                r *= p[u][j] if j in S else 1 - p[u][j]
            return r
        stay = {u: P(u, set()) for u in STATES}
        cross = {u: sum(P(u, S) * row(u, S)[1] for S in subsets) for u in STATES}
        if stay["s"] == 1 or (stay["t"] == 1 and cross["s"] > 0):
            continue   # play is never absorbed from s with positive probability; excluded
        xs = 1 / ((1 - stay["s"]) - cross["t"] * cross["s"] / (1 - stay["t"])) if stay["t"] < 1 else 1 / (1 - stay["s"])
        xt = cross["s"] * xs / (1 - stay["t"]) if stay["t"] < 1 else F(0)
        N = [xs * P("s", {j}) for j in range(3)]
        w = [N[0], N[1], DSTAR * N[2]]
        lsco = xs * sum(P("s", S) for S in subsets if len(S) >= 2)
        ltco = xt * sum(P("t", S) for S in subsets if len(S) >= 2)
        ltab = xt * sum(P("t", S) for S in subsets if {0, 1} <= S)
        ltC = xt * P("t", {2})
        m1, m2 = xt * P("t", {0}), xt * P("t", {1})
        Fv = [sum(xx * sum(P(u, S) * row(u, S)[2] * row(u, S)[3][i] for S in subsets if S)
                  for u, xx in (("s", xs), ("t", xt))) for i in range(3)]
        assert sum(w) == 1 - lsco - K * (ltco + ltC)
        assert m1 + m2 + ltC + ltco == N[2] / 2
        assert Fv[0] - 1 <= -F(1, 20) * w[1] + F(7, 10) / DSTAR * w[2]
        assert Fv[1] - 1 <= F(3, 20) * w[0] - F(3, 20) / DSTAR * w[2]
        assert Fv[2] - 1 <= -F(1, 20) * w[0] + F(1, 20) * w[1] + w[2] / (6 * DSTAR) + 3 * ltab
        count += 1
    print(f"6. occupation identity and the three inequalities of the occupation lemma hold on {count} stationary profiles"
          " (quit probabilities in {0, 1/3, 1}, play absorbed with probability 1)")


def check_pure_equilibria():
    def values(prof, beta):
        out = {"s": [None] * 3, "t": [None] * 3}
        rs, rt = row("s", prof["s"]), row("t", prof["t"])
        for i in range(3):
            bs = beta * rs[2] * (rs[3][i] if rs[3] else 0)
            bt = beta * rt[2] * (rt[3][i] if rt[3] else 0)
            a11, a12, a21, a22 = 1 - beta * rs[0], -beta * rs[1], -beta * rt[1], 1 - beta * rt[0]
            de = a11 * a22 - a12 * a21
            out["s"][i] = (bs * a22 - a12 * bt) / de
            out["t"][i] = (a11 * bt - a21 * bs) / de
        return out
    for beta in (F(99, 100), F(999, 1000), F(9999, 10000)):
        found = []
        for ms, mt in product(range(8), repeat=2):
            prof = {"s": {i for i in range(3) if ms >> (2 - i) & 1}, "t": {i for i in range(3) if mt >> (2 - i) & 1}}
            V = values(prof, beta)
            ok = True
            for u in STATES:
                for i in range(3):
                    st, cr, ab, R = row(u, prof[u] ^ {i})
                    dev = beta * (st * V[u][i] + cr * V[OTHER[u]][i] + (ab * R[i] if ab else 0))
                    ok &= dev <= V[u][i]
            if ok:
                found.append("s " + "".join("WQ"[int(i in prof["s"])] for i in range(3))
                             + ", t " + "".join("WQ"[int(i in prof["t"])] for i in range(3)))
        assert found == ["s QQQ, t WQW", "s QQQ, t QWW", "s QQQ, t QQQ"], found
        print(f"7. beta = {beta}: pure stationary discounted equilibria: " + "; ".join(found))


def main():
    check_table()
    check_class()
    check_all_quit()
    check_branch()
    check_margins()
    check_identity()
    check_pure_equilibria()
    print("PASS: table, class, all-Q profile, branch at d = 0, constants of part (b), occupation identity,"
          " pure stationary equilibria")


if __name__ == "__main__":
    main()
    sys.exit(0)
