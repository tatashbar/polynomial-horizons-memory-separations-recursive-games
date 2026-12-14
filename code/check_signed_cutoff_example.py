"""Exact arithmetic for the appendix on certified intervals for the least regret from a given horizon (exact rationals).

The program computes, in exact rational arithmetic, three finite things:

  1. Example (b) of the appendix: one live state, one player with two labels, absorbed with probability 1/3 or 2/3,
     terminal payoff -1 in both cases. For every horizon n = 1, ..., 50 it computes the best total payoff over n
     rounds by backward induction, checks that the label with probability 1/3 is a maximizer at every step,
     that the total equals -sum_{t<n} (1 - (2/3)^t), and that the best average lies strictly above the eventual
     value -1 and at most 3/n above it (the occupation bound |Z| q^(-|Z|) = 3 of the appendix's lemma on finite
     public controllers), with n times the excess equal to 3 (1 - (2/3)^n).
  2. Example (a) of the appendix (absorption probability 1/2, terminal payoff -1, a single label): for every
     horizon n = 1, ..., 50 the average -(1/n) sum_{t<n} (1 - 2^(-t)) equals -1 + 2 (1 - 2^(-n))/n.
  3. One instance of the inequality of Step 5 of the proof of the theorem of the appendix:
     (K r + (n - K)(r + 2 eta) + c)/n <= r + 3 eta for r = 3/100, eta = 1/1000, K = 3000, c = 3, at four
     horizons n > K (and c/K <= eta, here with equality).

What it does not establish: none of the statements of the appendix (the lower end points by quantifier
elimination, the attained minimum, the punishment, attribution and resting-module lemmas, the construction of the
theorem, the occupation bound for any controller with more than one augmented state, any horizon above 50, the
procedure of the corollary); no program carries out that procedure. The identities of items 1 and 2 hold for every
n by the computations written in the appendix; the program evaluates them for n <= 50 only.

Run: python3 -I check_signed_cutoff_example.py   (standard library only; about one second).
"""
from fractions import Fraction as F

# Example (b): one live state x, two labels, terminal payoff -1 for both. Rounds before absorption pay 0.
slow, fast = F(1, 3), F(2, 3)
terminal_best = F(-1)  # either label, even chosen adaptively, is absorbed with probability one
capacity = 1 / slow    # |Z| q^(-|Z|) with |Z| = 1, q = 1/3
assert capacity == 3

# Best total payoff over n rounds; absorption at the current date pays -1 in each of the n-1 later rounds.
b = F(0)  # no rounds left
slow_sum = F(0)
for n in range(1, 51):
    # b is the best total payoff over n-1 rounds if play is still live at the next date.
    scores = [(1 - p) * b - p * (n - 1) for p in (slow, fast)]
    b = max(scores)
    assert b == scores[0]
    slow_sum -= 1 - (1 - slow) ** (n - 1)
    assert b == slow_sum
    average = b / n
    assert terminal_best < average <= terminal_best + capacity / n
    assert n * (average - terminal_best) == (1 - (1 - slow) ** n) / slow

# Example (a): a single label.
for n in range(1, 51):
    exact_average = -sum(1 - F(1, 2) ** j for j in range(n)) / n
    assert exact_average == -1 + 2 * (1 - F(1, 2) ** n) / n

# One instance of the inequality of Step 5 (the horizon N is not changed).
r, eta, K = F(3, 100), F(1, 1000), 3000
assert capacity / K <= eta
for n in [K + 1, 5 * K // 4, 2 * K, 100 * K]:
    splice_bound = (K * r + (n - K) * (r + 2 * eta) + capacity) / n
    assert splice_bound <= r + 3 * eta
print("Examples (a) and (b) for horizons 1 to 50 and one instance of the inequality of Step 5: all exact checks hold.")
