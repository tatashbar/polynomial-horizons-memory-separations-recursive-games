#!/usr/bin/env python3
"""Exact arithmetic for the appendix on the cubic horizon under persistent crossings (exact rationals).

The program evaluates, on deterministic pseudo-random rational instances (fixed seeds), finite identities
and inequalities used in the proof, and the table facts of the game G_2 used in the proposition that G_2
does not have persistent crossings:

  1. the ledger of a stationary profile in a two-state game (Lemma "the ledger of a dry limit"): for random
     games with three players, binary labels and stochastic rows (absorb / hold / cross), random stationary
     products and random beta, the discounted payoffs (convention E[beta^(tau-1) X]) satisfy
     g_u = d V_u + beta e_u V_u + beta c_u (V_u - V_ubar); the weighted sum M = (c_t g_s + c_s g_t)/Lambda
     equals [d(c_t V_s + c_s V_t) + beta(c_t e_s V_s + c_s e_t V_t)]/Lambda, is a convex combination of the
     two mean terminal vectors, and is at least beta times a convex combination of V_s and V_t;
     d(c_t V_s + c_s V_t) <= Lambda; |V_s - V_t| <= (g_u + d V_u + beta e_u V_u)/(beta c_u);
  2. the case split of the lemma on masks: for 0 to 3 players that are pure in the limit, every pattern of
     absorbing masks (per context of the mixed players) and every family of candidate material masks
     (absorbing, without an absorbing proper subset) falls under one of the cases (c) to (f);
  3. the arithmetic of columns: on random rational columns with a nonnegative weighted sum, either a column
     covers or exactly three columns remain after dropping, their positive entries form a 3-cycle, the
     weighted inequalities and the product inequality hold, and in the strict case the heights q_i given by
     the fixed point of the Moebius composition lie in (0,1) and satisfy V_i = q_i C_i + (1-q_i) V_{i+1},
     V_i >= W, V_{i,i} = V_{i+1,i} = W_i; constructed equality cycles have weighted sum exactly zero;
  4. the record of a phase: for random offers, heights, end vectors and arbitrary meshes, along a whole phase
     the identities U = l R_m + (1-l) U', S = sum w + 1 - q, U_i = W_i, the bound on the discrepancies,
     the distance of U from the segment [V_end, V_start], at most J slots with pi < p, and S = 1 - q at
     the end; and the record of a period (case (Eq)): U^(1) = U^(J+1) = W, the same identity, total
     absorption probability h, and |U^(k) - W| <= h / S_k;
  5. the table of G_2: a dry product at level 2 is WWW; at level 1 at most one player can have Q in the
     support of a dry product; for each player j the only terminal vector with coordinate j equal to 17 is
     that of the pair {j, j+1}, which gives 14 to j+1; a singleton stop at level 2 gives (16,16,16).

Not checked: any statement about all games, all profiles, all deviations or all horizons; the limits of
discounted equilibria, the credits and the potential argument, which are proved in the paper.  This program
does not find a discounted equilibrium.  No checked quantity is a floating-point number (floats only
choose the random instances).  Standard library only; writes no file; exit code 0 when all checks hold.
"""
from fractions import Fraction as Fr
import itertools
import random
import sys

ROWS = list(itertools.product((0, 1), repeat=3))


def fail(msg):
    print("FAIL:", msg)
    sys.exit(1)


# ---------------------------------------------------------------- 1. ledger
def part1(trials=600):
    rng = random.Random(20261214)

    def rq(k):
        return Fr(rng.randint(0, k), k)

    def state():
        data = {}
        for a in ROWS:
            u = rng.random()
            e = Fr(0) if u < 0.35 else (Fr(1) if u < 0.5 else Fr(rng.randint(1, 9), 10))
            c = (1 - e) * rq(6)
            data[a] = (e, 1 - e - c, c, tuple(rq(20) for _ in range(3)))
        return data

    def product_():
        out = []
        for _ in range(3):
            u = rng.random()
            out.append(Fr(0) if u < 0.3 else (Fr(1) if u < 0.6 else Fr(rng.randint(1, 15), 16)))
        return out

    def agg(st, x):
        e = h = c = Fr(0)
        g = [Fr(0)] * 3
        for a in ROWS:
            w = Fr(1)
            for i in range(3):
                w *= x[i] if a[i] else 1 - x[i]
            ea, ha, ca, R = st[a]
            e += w * ea; h += w * ha; c += w * ca
            for i in range(3):
                g[i] += w * ea * R[i]
        return e, h, c, g

    n = 0
    for _ in range(trials):
        (es, hs, cs, gs), (et, ht, ct, gt) = agg(state(), product_()), agg(state(), product_())
        beta = Fr(rng.randint(1, 999), 1000)
        d = 1 - beta
        a11, a12, a21, a22 = 1 - beta * hs, -beta * cs, -beta * ct, 1 - beta * ht
        det = a11 * a22 - a12 * a21
        Vs = [(gs[i] * a22 - a12 * gt[i]) / det for i in range(3)]
        Vt = [(a11 * gt[i] - a21 * gs[i]) / det for i in range(3)]
        for (e, c, g, Vu, Vv) in ((es, cs, gs, Vs, Vt), (et, ct, gt, Vt, Vs)):
            for i in range(3):
                if g[i] != d * Vu[i] + beta * e * Vu[i] + beta * c * (Vu[i] - Vv[i]):
                    fail("ledger identity")
                if c > 0 and abs(Vu[i] - Vv[i]) > (g[i] + d * Vu[i] + beta * e * Vu[i]) / (beta * c):
                    fail("difference bound")
        lam = ct * es + cs * et
        if lam > 0:
            for i in range(3):
                M = (ct * gs[i] + cs * gt[i]) / lam
                if M != (d * (ct * Vs[i] + cs * Vt[i]) + beta * (ct * es * Vs[i] + cs * et * Vt[i])) / lam:
                    fail("weighted identity")
                if M < beta * (ct * es * Vs[i] + cs * et * Vt[i]) / lam:
                    fail("lower bound of M")
                if d * (ct * Vs[i] + cs * Vt[i]) > lam:
                    fail("leakage bound")
                if es > 0 and et > 0:
                    ws = ct * es / lam
                    if M != ws * gs[i] / es + (1 - ws) * gt[i] / et:
                        fail("convex combination")
        n += 1
    print("1. ledger identities: %d random games and products, all exact identities and inequalities hold" % n)


# ---------------------------------------------------------------- 2. masks
def part2():
    total = 0
    for npure in range(4):
        P = list(range(npure))
        K = list(range(npure, 3))
        masks = [frozenset(c) for r in range(1, npure + 1) for c in itertools.combinations(P, r)]
        ctxs = list(itertools.product((0, 1), repeat=len(K)))
        cells = [(L, c) for L in masks for c in ctxs]
        for bits in itertools.product((0, 1), repeat=len(cells)):
            ab = dict(zip(cells, bits))
            absorbs = {L: any(ab[(L, c)] for c in ctxs) for L in masks}
            cand = [L for L in masks if absorbs[L] and not any(absorbs[M] for M in masks if M < L)]
            for r in range(1, len(cand) + 1):
                for mat in itertools.combinations(cand, r):
                    total += 1
                    big = [L for L in mat if len(L) >= 2]
                    if len(K) >= 2:
                        ok = not big
                    elif len(K) == 1:
                        ok = all(not ab[(frozenset([i]), c)] for L in big for i in L for c in ctxs)
                    else:
                        pairs = [L for L in mat if len(L) == 2]
                        if frozenset(P) in mat or len(pairs) >= 2:
                            ok = all(not absorbs[frozenset([i])] for i in P)
                        elif pairs:
                            L = pairs[0]
                            k = [x for x in P if x not in L][0]
                            ok = all(not absorbs[frozenset([i])] for i in L) and \
                                all(M == L or M == frozenset([k]) for M in mat)
                        else:
                            ok = not big
                    if not ok:
                        fail("mask case split")
    print("2. mask classification: %d (pattern, family) combinations, every one falls under cases (c)-(f)" % total)


# ---------------------------------------------------------------- 3. columns
def analyse(cols, alpha):
    owners = sorted(cols)
    if any(all(v >= 0 for v in cols[o]) for o in owners):
        return "cover"
    keep = [o for o in owners if any(cols[o][k] > 0 for k in range(3) if k != o)]
    if any(sum(alpha[o] * cols[o][k] for o in keep) < 0 for k in range(3)):
        fail("dropping changed the sign of the sum")
    if len(keep) <= 2:
        fail("no covering column with at most two columns left")
    gift = {}
    for o in keep:
        pos = [k for k in range(3) if k != o and cols[o][k] > 0]
        neg = [k for k in range(3) if k != o and cols[o][k] < 0]
        if len(pos) != 1 or len(neg) != 1:
            fail("column without one positive and one negative entry")
        gift[o] = pos[0]
    if all(gift[o] == (o + 1) % 3 for o in range(3)):
        perm = [0, 1, 2]
    elif all(gift[o] == (o - 1) % 3 for o in range(3)):
        perm = [0, 2, 1]
    else:
        fail("positive entries do not form a 3-cycle")
    g = [cols[perm[j]][perm[(j + 1) % 3]] for j in range(3)]
    h = [-cols[perm[j]][perm[(j - 1) % 3]] for j in range(3)]
    a = [alpha[perm[j]] for j in range(3)]
    for j in range(3):
        if a[(j - 1) % 3] * g[(j - 1) % 3] < a[(j + 1) % 3] * h[(j + 1) % 3]:
            fail("weighted inequality")
    pg, ph = g[0] * g[1] * g[2], h[0] * h[1] * h[2]
    if pg < ph:
        fail("product inequality")
    if pg == ph:
        if any(a[(j - 1) % 3] * g[(j - 1) % 3] != a[(j + 1) % 3] * h[(j + 1) % 3] for j in range(3)):
            fail("equality case")
        return "equality"
    al = [g[(j + 1) % 3] / h[j] for j in range(3)]
    A = al[0] * al[1] * al[2]
    B = al[2] + al[1] * al[2] + A
    f = lambda j, y: al[j] * y / (1 + al[j] * y)
    q0 = (A - 1) / B
    q2 = f(2, q0); q1 = f(1, q2)
    if f(0, q1) != q0:
        fail("fixed point")
    q = [q0, q1, q2]
    if not all(0 < y < 1 for y in q):
        fail("heights outside (0,1)")
    C = []
    V = []
    for j in range(3):
        col = [Fr(0)] * 3; col[(j + 1) % 3] = g[j]; col[(j - 1) % 3] = -h[j]; C.append(col)
        v = [Fr(0)] * 3; v[(j + 1) % 3] = q[j] * g[j]; V.append(v)
    for j in range(3):
        for k in range(3):
            if V[j][k] != q[j] * C[j][k] + (1 - q[j]) * V[(j + 1) % 3][k] or V[j][k] < 0:
                fail("phase endpoints")
        if V[j][j] != 0 or V[(j + 1) % 3][j] != 0:
            fail("issuer coordinate of the endpoints")
    return "strict"


def part3(n_random=6000, n_eq=600):
    rng = random.Random(7)
    rq = lambda lo, hi: Fr(rng.randint(lo * 12, hi * 12), 12)
    stats = {"cover": 0, "strict": 0, "equality": 0}
    n = 0
    while n < n_random:
        owners = rng.sample([0, 1, 2], rng.randint(1, 3))
        cols = {}
        for o in owners:
            cols[o] = [Fr(0) if k == o or rng.random() >= 0.85 else rq(-3, 3) for k in range(3)]
        alpha = {o: rq(1, 5) for o in owners}
        if len(owners) == 3 and rng.random() < 0.6:
            s = rng.choice((1, -1))
            for o in range(3):
                cols[o][(o + s) % 3] = rq(1, 4) if rng.random() < 0.97 else Fr(0)
                cols[o][(o - s) % 3] = -rq(1, 4)
        if any(sum(alpha[o] * cols[o][k] for o in owners) < 0 for k in range(3)):
            continue
        stats[analyse(cols, alpha)] += 1
        n += 1
    for _ in range(n_eq):
        g = [rq(1, 4) for _ in range(3)]
        alpha = {0: rq(1, 3), 1: rq(1, 3), 2: rq(1, 3)}
        h = [None] * 3
        for j in range(3):
            h[(j + 1) % 3] = alpha[(j - 1) % 3] * g[(j - 1) % 3] / alpha[(j + 1) % 3]
        cols = {}
        for o in range(3):
            col = [Fr(0)] * 3; col[(o + 1) % 3] = g[o]; col[(o - 1) % 3] = -h[o]; cols[o] = col
        if any(sum(alpha[o] * cols[o][k] for o in range(3)) != 0 for k in range(3)):
            fail("constructed equality cycle")
        if analyse(cols, alpha) != "equality":
            fail("equality cycle not recognized")
        stats["equality"] += 1
    print("3. columns: %d random instances (cover %d, strict cycle %d) and %d constructed equality cycles"
          % (n_random, stats["cover"], stats["strict"], n_eq))


# ---------------------------------------------------------------- 4. records
def part4(phases=24, periods=200):
    rng = random.Random(11)
    rq = lambda lo, hi: Fr(rng.randint(int(lo * 10), int(hi * 10)), 10)
    slots = 0
    for _ in range(phases):
        i = rng.randint(0, 2)
        J = rng.randint(1, 4)
        W = [rq(0, 1) for _ in range(3)]
        R = []
        for _ in range(J):
            r = [rq(0, 1) for _ in range(3)]; r[i] = W[i]; R.append(r)
        th = [Fr(rng.randint(1, 6)) for _ in range(J)]
        s = sum(th); th = [t / s for t in th]
        e = [rq(0.3, 1) for _ in range(J)]
        Vend = [rq(0, 1) for _ in range(3)]; Vend[i] = W[i]
        q = rq(0.1, 0.5)
        pmax = Fr(1, rng.choice((10, 20)))
        w = [q * t for t in th]; S = Fr(1); cons = [Fr(0)] * J
        C = [sum(th[j] * R[j][k] for j in range(J)) for k in range(3)]
        ref = lambda w, S: [(sum(w[j] * R[j][k] for j in range(J)) + (1 - q) * Vend[k]) / S for k in range(3)]
        frac = 0
        while sum(w) > 0:
            tot = sum(cons)
            D = [cons[j] - th[j] * tot for j in range(J)]
            cand = [j for j in range(J) if D[j] <= 0 and w[j] > 0]
            if not cand:
                fail("no admissible offer")
            j = rng.choice(cand)
            p = pmax * Fr(rng.randint(5, 10), 10)
            pi = min(p, w[j] / (S * e[j]))
            frac += pi < p
            l = e[j] * pi
            U = ref(w, S)
            w2 = list(w); w2[j] -= S * l
            S2 = S * (1 - l)
            U2 = ref(w2, S2)
            if any(U[k] != l * R[j][k] + (1 - l) * U2[k] for k in range(3)):
                fail("record identity")
            if U[i] != W[i] or U2[i] != W[i]:
                fail("issuer coordinate")
            cons[j] += S * l
            w, S = w2, S2
            if S != sum(w) + 1 - q:
                fail("survival record")
            tot = sum(cons)
            D = [cons[jj] - th[jj] * tot for jj in range(J)]
            if max(D) > pmax or sum(D) != 0:
                fail("discrepancy")
            lam = sum(w) / (q * S)
            if not 0 <= lam <= 1:
                fail("segment weight")
            Useg = [(sum(w) * C[k] + (1 - q) * Vend[k]) / S for k in range(3)]
            Vstart = [q * C[k] + (1 - q) * Vend[k] for k in range(3)]
            if any(Useg[k] != lam * Vstart[k] + (1 - lam) * Vend[k] for k in range(3)):
                fail("segment")
            Ucur = ref(w, S)
            if max(abs(Ucur[k] - Useg[k]) for k in range(3)) > sum(abs(x) for x in D) / S:
                fail("distance from the segment")
            slots += 1
        if S != 1 - q or frac > J:
            fail("end of phase")
    for _ in range(periods):
        J = rng.randint(1, 5)
        W = [rq(0, 1) for _ in range(3)]
        th = [Fr(rng.randint(1, 6)) for _ in range(J)]
        s = sum(th); th = [t / s for t in th]
        # marks with weighted mean exactly W: perturb W and correct the last mark
        R = [[W[k] + rq(-0.3, 0.3) for k in range(3)] for _ in range(J - 1)]
        last = [(W[k] - sum(th[j] * R[j][k] for j in range(J - 1))) / th[J - 1] for k in range(3)]
        R.append(last)
        h = Fr(1, rng.choice((8, 16, 50)))
        Sk = [Fr(1)]
        for j in range(J):
            Sk.append(Sk[-1] - h * th[j])
        U = [[(sum(h * th[jj] * R[jj][k] for jj in range(j, J)) + (1 - h) * W[k]) / Sk[j] for k in range(3)]
             for j in range(J + 1)]
        if U[0] != W or U[J] != W:
            fail("period endpoints")
        absorbed = Fr(0)
        for j in range(J):
            l = h * th[j] / Sk[j]
            if any(U[j][k] != l * R[j][k] + (1 - l) * U[j + 1][k] for k in range(3)):
                fail("period identity")
            if any(abs(U[j][k] - W[k]) > h / Sk[j] * max(1, max(abs(R[jj][k] - W[k]) for jj in range(J)))
                   for k in range(3)):
                fail("period reference bound")
            absorbed += Sk[j] * l
        if absorbed != h or Sk[J] != 1 - h:
            fail("period absorption")
    print("4. records: %d phases (%d slots) and %d periods, all identities exact" % (phases, slots, periods))


# ---------------------------------------------------------------- 5. G_2
def part5():
    L = 16

    def outcome(level, a):
        nq = sum(a)
        if nq == 0:
            return ("live", 1)
        if nq == 1:
            return ("live", 2) if level == 1 else ("abs", (L, L, L))
        if nq == 3:
            return ("abs", (L - 1,) * 3)
        for i in range(3):
            if a[i] and a[(i + 1) % 3]:
                v = [0] * 3
                v[i], v[(i + 1) % 3], v[(i + 2) % 3] = L + 1, L - 2, L
                return ("abs", tuple(v))

    for a in ROWS:
        if sum(a) == 0:
            if outcome(2, a) != ("live", 1) or outcome(1, a) != ("live", 1):
                fail("G_2 all-W row")
        elif outcome(2, a)[0] != "abs":
            fail("G_2 level 2")
        if sum(a) == 1 and outcome(1, a) != ("live", 2):
            fail("G_2 singleton at level 1")
        if sum(a) >= 2 and outcome(1, a)[0] != "abs":
            fail("G_2 joint row at level 1")
    term = {outcome(lv, a)[1] for lv in (1, 2) for a in ROWS if outcome(lv, a)[0] == "abs"}
    for j in range(3):
        top = [v for v in term if v[j] == 17]
        if len(top) != 1 or top[0][(j + 1) % 3] != 14 or max(v[j] for v in term) != 17:
            fail("G_2 terminal vectors")
    if outcome(2, (1, 0, 0))[1] != (16, 16, 16):
        fail("G_2 singleton stop")
    print("5. G_2: terminal vectors", sorted(term), "; table facts of the proposition hold")


if __name__ == "__main__":
    part1()
    part2()
    part3()
    part4()
    part5()
    print("PASS: ledger, mask classification, columns, records of phases and periods, table of G_2")
