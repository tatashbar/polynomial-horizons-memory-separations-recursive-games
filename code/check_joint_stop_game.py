#!/usr/bin/env python3
"""Exact rational checks of finite identities used for the game G_2^+ of the section in which stopping by all three players is better for everyone.

Run: python3 -I check_joint_stop_game.py

G_2^+ has the rows of G_2 (live states s = level 1, t = level 2;
players 0, 1, 2; labels W = 0, Q = 1).  At s no Q stays at s and one Q crosses to t; at t no Q
crosses to s and one Q is absorbed with (16, 16, 16).  At either state the pair {i, i+1} is
absorbed with 17 to i, 14 to i+1 and 16 + XI to i-1, and the triple with 16 + CHI to all,
where XI = 1/4 and CHI = 2^-17.  Q0 = XI/(64*17) = 1/4352 and NU = (3/4)(1-XI)Q0 are the
constants of the lemma on joint stops at a calm history.

The program computes, in exact rational arithmetic:
  * the sixteen rows: that the triple row pays more than 16 to every player, and that the
    terminal payoff of player i when it plays Q, with a live outcome credited 16, equals
    16 + x - 2y + (1 + CHI)xy at the four vertices (x, y) of the peers' labels (both sides
    are multi-affine, so this is the identity of the one-date lemma); and that a Q at s
    that crosses leads to t, where every row with that player's Q is absorbed;
  * the range of CHI and the inequality (1-Q0)[(1-2Q0)(XI-CHI)/2 - 34 Q0] > XI/16 of the
    proof of the lemma on joint stops;
  * the inequality (1-XI)u2 - 3 CHI u3 >= NU(u2 + u3) of the lemma on joint stops at every vertex
    of each box in which one player's Q-probability is at most 1 - Q0 (the left side minus
    the right side is multi-affine in the three probabilities, so its minimum over a box is
    attained at a vertex);
  * the two inequalities for the difference of weights of the lemma on weights at the
    breakpoints, for four choices of (N, D) with H = max(8N, 4D) and every v < N (the number v
    of that lemma, called a in the code).
It does not establish: the inequalities of the lemma on weights for other (N, D, H) (they are
proved in the appendix on the lower bound for G_2^+); the security bound, the martingale and
maximal-inequality steps, the lemmas on the loss budget and the delay window, the regrets of the
one-bit profile, part (d) of the theorem on G_2^+, the proposition on its natives, the weighted
condition and persistent crossings, or the lower bound of the theorem, which concerns all profiles
and is proved in that appendix; it enumerates no strategies.
"""
from fractions import Fraction as F
from itertools import product

L = F(16)
R = L + 1
XI = F(1, 4)
Q0 = XI / (64 * R)
CHI = F(1, 2 ** 17)
NU = F(3, 4) * (1 - XI) * Q0
BITS = tuple(product((0, 1), repeat=3))


def row(state, labels):
    if sum(labels) == 0:
        return ("s", None)
    if sum(labels) == 1:
        return ("t", None) if state == "s" else ("absorbed", (L,) * 3)
    if sum(labels) == 3:
        return ("absorbed", (L + CHI,) * 3)
    i = next(i for i in range(3) if labels[i] and labels[(i + 1) % 3])
    payoff = [L + XI] * 3
    payoff[i], payoff[(i + 1) % 3] = L + 1, L - 2
    return ("absorbed", tuple(payoff))


def prob(p, a):
    out = F(1)
    for x, y in zip(p, a):
        out *= x if y else 1 - x
    return out


def product_loss(p):
    u2 = sum(prob(p, a) for a in BITS if sum(a) == 2)
    u3 = prob(p, (1, 1, 1))
    return (1 - XI) * u2 - 3 * CHI * u3 - NU * (u2 + u3)


def credited_payoff(state, i, a):
    dest, payoff = row(state, a)
    return L if dest != "absorbed" else payoff[i]


def main():
    assert 0 < CHI < min(XI / 4, Q0 * (1 - XI) / 12)
    assert ((1 - Q0) * ((1 - 2*Q0)*(XI - CHI)/2 - 2*Q0*R)
            > XI / 16)
    for s in "st":
        assert all(value > L for value in row(s, (1, 1, 1))[1])
        for i in range(3):
            for x, y in product((0, 1), repeat=2):
                a = [0, 0, 0]
                a[i], a[(i+1)%3], a[(i-1)%3] = 1, x, y
                cash = credited_payoff(s, i, a)
                # Equality on all four vertices identifies the multi-affine polynomial.
                assert cash == L + x - 2*y + (1 + CHI)*x*y
                d, _ = row(s, a)
                if d != "absorbed":
                    assert d == "t"
                    assert all(row(d, b)[0] == "absorbed" for b in BITS if b[i])
    # A multi-affine function attains its minimum over a box at a vertex.
    for i in range(3):
        box = [(F(0), F(1)) for _ in range(3)]
        box[i] = (F(0), 1 - Q0)
        assert all(product_loss(p) >= 0 for p in product(*box))
    # Weight comparison at all breakpoints; both sides are piecewise affine in the delay.
    for n, D in [(4, 1), (17, 8), (31, 50), (100, 19)]:
        H = max(8*n, 4*D)
        for a in range(n):
            m = 2*n-a
            pts = {F(0), F(m), F(H-a), F(D), F(H,2)-a}
            for t in pts:
                diff = max(0, 1-F(a+t,H)) - max(0, 1-F(t,m))
                assert diff >= -F(a,H)
                if D <= t <= F(H,2)-a:
                    assert diff >= min(F(D,m), 1)/2 - F(a,H)
    print("PASS: rows, threshold of the lemma on joint stops at a calm history, joint-stop inequality, and weight inequalities.")
    print(f"xi={XI}, q0={Q0}, chi={CHI}, nu={NU}")


if __name__ == "__main__":
    main()
