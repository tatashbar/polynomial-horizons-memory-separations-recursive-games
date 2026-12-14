# Programs for "How Long Does Approximate Equilibrium Take?"

The theorems of the paper rest on the written proofs. The programs in this folder check, in exact
rational arithmetic, the literal payoff table of the fixed two-live-state game, the explicit
profiles built on it, the two examples on payoff tracking, a set of elementary identities and
inequalities used in the proof of the polynomial bound, finite identities used in the proof of the
cubic horizon under persistent crossings, the cases of the lemma "programs for one run" of the
appendix on finite proper interfaces on generated instances, and the game of the appendix on
discounted branches. No program is a solver, and no program checks a statement about all games, all
profiles or all horizons. In particular the lower bounds Theta(eps^-3) and Theta(eps^-4) (and the
exponents k+1 and 2^k) are proved in the paper and are not inferred from any computation here, and no
program checks the polynomial bound, the quadratic horizon for one live state, the cubic horizon
under persistent crossings, the theorem on finite interfaces or the main statement of the example on
discounted branches.

## Requirements and how to run

- Python 3.10 or later, standard library only (`fractions`, `itertools`, `math`, `json`, `argparse`,
  `random` with fixed seeds, `pathlib`, `sys`). The saved outputs were made with Python 3.11.0 on
  Windows 11, one core.
- Run every command from this folder. No program uses the network or writes a file. Each program
  exits with code 0 when its checks hold and stops with an error (nonzero exit code) when one fails.
- The output of each command is in `outputs/<name>.txt` (only the program's output; the command is
  given in this file). An output made with an option has the option in its file name, for example
  `outputs/check_reset_dag_example_long.txt`. The saved outputs have LF line endings; on Windows
  Python writes CRLF, so compare a new run with `diff --strip-trailing-cr`.
- The programs whose names begin with `check_` reproduce the computed numbers stated in the paper
  (the remark "the separation is asymptotic" on the least horizons of explicit profiles in G_2, the
  comparison in the introduction, the explicit bounds of the two profiles, the payoff-tracking
  examples and the reset-DAG construction) or check the finite steps of the results added in version
  1.1 (`check_crossing_identities.py`, `check_interface_cases.py`,
  `check_discounted_branch_example.py`); they are described after the other five programs. Exact
  rational or integer arithmetic is used everywhere except in `check_family_horizons_float.py`,
  whose horizon scan is in floating point, as the paper states (`check_interface_cases.py` also
  turns one exact number into a decimal for printing).

## The game: `two_state_game.json`

The literal table of the fixed game with three players, two live levels and two actions W = 0, Q = 1
per player and level: 16 rows, one per level and action profile, each giving the next live level or
the terminal payoff vector. All W returns play to level 1; exactly one Q moves from level 1 to level
2, and at level 2 stops with (16,16,16); two Q's by the cyclic pair {i, i+1} stop with 17 to i, 14
to i+1 and 16 to the third player; three Q's stop with (15,15,15). Live rounds, including the round
in which play stops, pay 0; the terminal payoff is received in every later round; a play that never
stops pays 0. Terminal payoffs lie in [14,17]; dividing by 17 gives payoffs in [0,1] and divides
every regret by 17. The file is produced by `python3 fixed_game_horizons.py --export 2` (see below).

## fixed_game_horizons.py

For k = 1, 2, 3, 4 live levels and eps = 1/10, 1/100 the program:

1. builds every row of the k-level table and checks the row rules (successor levels; payoffs in
   [14,17]; payoff sums 3L, 3L-1, 3L-3 for one, two, three Q's, L = 16);
2. builds two explicit profiles: the one-bit profile (player 1 plays Q with probability p = eps/4 at
   every level, the others W; a fault bit is set when another player makes a solo Q that leaves play
   live, and after a fault all play W) and the date-free level-only profile (all three play Q with
   rate r_j at level j, r_k = d, r_j = d r_{j+1} ... r_k, d = eps/(64k));
3. computes exactly, by rational Gaussian elimination, the honest eventual payoff E[X_i], the
   expected number tau of unpaid rounds and E[X_i tau] from every live level;
4. checks exactly, at every controller state and for each action of each player, the one-step
   inequality that bounds the eventual payoff of every deviation (against these fixed peers) by L +
   p (one-bit profile) or by L (level-only profile), and the exact centered terminal numerators -r_j
   (own Q) and -r_j^2 (honest) of the level-only profile;
5. computes a horizon `cutoff` with (L + p) - E[X_i] + E[X_i tau]/n <= eps for all n >= cutoff and
   all i and levels. With the identity n(E[X_i] - A_i(n)) = E[X_i min(n, tau)] and the deviation
   bound of step 4 this gives regret at most eps for these two profiles at every horizon n >= cutoff
   (the reasoning is in the paper; the program checks the numbers);
6. computes exact finite-horizon best replies by backward induction over (controller state, rounds
   left) at n = 1, 2, 5, 11, and checks that the best deviating average is at most the cap of step 4
   and that the honest average is at least E[X_i] - E[X_i tau]/n.

Not checked: profiles other than these two (the level-only profile here is stationary; arbitrary
date-dependent schedules and arbitrary history-dependent profiles are not enumerated); regret at
horizons between 11 and `cutoff`; the least horizon over all profiles; any lower bound. The `cutoff`
is an upper bound for these two profiles only.

Command: `python3 fixed_game_horizons.py`. Expected last line:
`PASS: literal rows, constructions, certified cutoffs, and exact best replies`. Run time: about 2.5
s.

Command: `python3 fixed_game_horizons.py --export 2` prints the table of the two-level game; its
output is identical, byte for byte, to `two_state_game.json`. Run time: under 1 s.

## fixed_game_independent_check.py

A second computation for the two-level game, written separately from `fixed_game_horizons.py`.

1. Reads `two_state_game.json` and checks each of its 16 rows against the rules of the table above,
   coded from their statement in words; prints the table.
2. Builds the one-bit and the level-only profiles (k = 2) for eps = 1/2, 1/10, 1/100 and computes
   E[X_i], E[tau] and E[X_i tau] by Cramer's rule.
3. Computes the honest horizon-n payoff in two ways (backward recursion; forward distribution of the
   round in which play stops) and the exact best-reply payoff by backward induction, at n = 1, 2, 3,
   5, 8, 11, 20, 40, 80, and checks: best average at most the cap; regret at most (cap - E[X_i]) +
   E[X_i tau]/n; for the one-bit profile regret at most p + L E[tau]/n; E[tau] at most 2 p^-2.
4. Recomputes the horizons `cutoff` printed by `fixed_game_horizons.py` for k = 2 and compares them.
5. For the one-bit profile with eps = 1/2 computes the exact regret at every horizon up to its
   `cutoff` (3072) and reports the least N such that this profile has regret at most eps at every n
   >= N: 2992 from level 1 and 2688 from level 2. With the option `--long` it does the same for eps
   = 1/3 (cutoff 9984; N = 9861 and 9152; about 2 minutes).

A best reply against these peers may depend on the whole history; since the peers' play depends only
on the current controller state (level and, for the one-bit profile, the fault bit), backward
induction over (controller state, rounds left) gives the exact best reply over all deviations. Not
checked: other profiles, other games, lower bounds.

Command: `python3 fixed_game_independent_check.py two_state_game.json`. Expected last line:
`PASS: table matches the text rules; moments, finite-horizon best replies and cutoffs agree`. Run
time: about 11 s. With `--long` (output `outputs/fixed_game_independent_check_long.txt`): about 2
minutes.

## payoff_moment_examples.py

For eps = 1/10, 1/100, 1/1000 the program checks, exactly, the two examples of the payoff-tracking
criterion: (a) a forced play with two unpaid rounds and payoff (0, 1/2, 0), where payoff tracking
within eps holds exactly when n >= ceil(1/eps) (checked at n = ceil(1/eps) - 1, ceil(1/eps),
ceil(1/eps) + 1); (b) the mixed example (fast option (0,1,0) after one unpaid round with probability
2 eps, forced (1/10,1/2,0) after two rounds otherwise), where it checks the closed forms of the
horizon-n averages, tracking of (1/10, 1/2, 0) within eps, and the gain eps/5 of the slow pure
choice, at n = ceil(1/(2 eps)), ceil(1/(2 eps)) + 1, ceil(1/eps), 5 ceil(1/eps); and the identity
n(E X_i - A_i(n)) = E[X_i min(n, tau)]. In example (b) only the first player has a choice, at the
first round, so the slow pure choice is the best deviation; the program does not enumerate
deviations. Not checked: other horizons, the limit theorem itself.

Command: `python3 payoff_moment_examples.py`. Expected last line:
`PASS: moment identity and both sharp payoff-tracking examples`. Run time: under 1 s.

## polynomial_bound_components.py

Exact checks of elementary steps used in the proof of the polynomial bound, each on a small finite
set of rational inputs:

1. centered windows: conditional hit chances u/survive give the unconditional hits size times weight
   and total hit `size` (weights 1/v, (v-2)/v, 1/v for v = 2..7, size 1/9);
2. the one-start renewal chance q of the cycle with a K-restart: q plus the nonterminal chance
   equals 1 (all inputs from {0, 1/v, 1/2, 1}), and one value q = 109/1000;
3. the two-state continuation values (s, t) of the native recursion: they solve the two fixed-point
   equations and lie in [0, 1] (terminal and crossing numerators in {0, 1/5, 2/5});
4. the price grid: after rounding up to the mesh, adding 2(H - l) mesh steps and clipping at M, an
   unclipped parent's increase exceeds any child's increase by at least one mesh step (M = 2, mesh
   1/20, H = 5, all points i/29 in [0, 2]); and min(h1 + h2, n) <= min(h1, n) + min(h2, n) for small
   integers;
5. the elapsed cutoff T = ceil(m/zeta) + 1: T <= 2 + m/zeta and the chance of tau >= T is at most
   zeta, for one three-point law of tau and zeta = 1/20, 1/10, 1/3.

Not checked: the inequalities for general inputs, the charged finite-tree bound, the dry-component
extraction, the witness signatures, the semialgebraic growth argument, the transfer to the real
game, any exponent. The program does not find witnesses for a given game.

Command: `python3 polynomial_bound_components.py`. Expected last line:
`PASS: centered mass, actual renewal, native recursion, price grid, weighted delay, real cap`.
Run time: about 2 s.

## check_fixed_game_least_horizons.py

Exact least horizons of explicit profiles in the two-level game (rational and integer arithmetic).
For a profile and a tolerance eps, the least N is the least N such that the profile's horizon-n
regret is at most eps at every n >= N, from a given initial level. The program:

1. computes the honest eventual payoffs, E[tau] and E[X_i tau] by rational Gaussian elimination, and
   the ordinary best-reply value of each player as the largest value over its deterministic
   stationary policies on the controller states, certified by the one-step inequality v >= Tv (in
   this model with nonnegative payoffs this bounds every deviation, whatever history it uses);
2. computes a certified cutoff from regret_n <= (B_i - E X_i) + E[X_i tau]/n; beyond it the regret
   is at most eps;
3. computes the exact horizon-n regret at every n up to the cutoff, by backward induction over
   (controller state, rounds left) in integers, and reports the least N.

Profiles: the one-bit profile with p = eps/4 at eps = 1/2, 1/3, 1/4, 1/5 (least N 2992, 9861, 23045,
44592 from level 1 and 2688, 9152, 21760, 42560 from level 2; N eps^3 between 336 and 374); the
stationary profiles (r1, r2) = (1/3, 1/3), (1/4, 1/4), (1/7, 1/4) at eps = 1/2, 1/3, 1/4 (least N
25, 64, 149 from level 1); the four profiles with the smallest certified cutoff on the grid r2 = 1/a
(a = round(2 * 1.15^j) <= 400), r1 = 1/b (b = round(2 * 1.2^j) <= 10^6), with their exact least N;
and the ratios 2992/25, 9861/64, 23045/149 (all above 100).

Not checked: the least horizon over all profiles; the least N over the whole grid (the grid is
ranked by the certified cutoff, and only four profiles per tolerance get an exact scan; among those,
(1/5, 1/3) at eps = 1/3 has least N 63 and (1/6, 1/4) at eps = 1/4 has 125); any lower bound.

Command: `python3 check_fixed_game_least_horizons.py two_state_game.json`. Expected last line:
`PASS: exact least horizons of the listed profiles computed`. Run time: about 2.5 minutes.

## check_family_horizons_float.py

FLOATING POINT. Least horizons of two parametrized families at eps = 1/8, 1/12, 1/16: the one-bit
profile with p = eps j/12 (j = 1..11) and the stationary profiles with r2 = eps a, r1 = eps^2 b (a =
2/8, 3/8, ..., 24/8; b = 1/4, 2/4, ..., 40/4). In each family the parameter with the smallest
certified cutoff (computed exactly, as in the previous program) is selected; the regret of that
profile from level 1 is then computed at every horizon up to the cutoff in double precision, and the
least N is reported (one-bit: about 59167, 195871, 459294, N eps^3 = 115.6, 113.4, 112.1;
stationary: about 1463, 6147, 19338, N eps^4 = 0.36, 0.30, 0.30). The program also prints the
tolerance at which the constants found at the smallest eps would cross (0.30/112 = 1/373; 1/380 with
the unrounded constants). Stationary profiles outside the grid do better, so the paper does not use
this number as an estimate of a crossover.

Not checked: rounding near horizons where the regret is within about 1e-9 of eps (no exact scan is
made); parameters outside the two grids; that the constants persist at smaller eps.

Command: `python3 check_family_horizons_float.py two_state_game.json`. Expected last line:
`DONE: floating-point least horizons of the two families`. Run time: about 2 minutes.

## check_explicit_profile_bounds.py

For k = 1, 2, 3, 4 and eps = 1, 1/2, 1/10, exact checks of the bounds stated for the two explicit
profiles of G_k. One-bit profile (p = eps/4): honest payoff L = 16 from every level; E[tau] <= k
p^-k = k(4/eps)^k; ordinary best reply <= L + p (stationary policies on the 2k controller states,
certified by v >= Tv); and p + L E[tau]/n <= eps at n = (64/3) k 4^k eps^-(k+1). Stationary profile
with delta = eps/(8k) (and with delta = eps/(64k) at eps = 1/10): r_j = delta^(2^(k-j)); 3 r_j (1 -
r_j)^2 >= 2 r_j; ordinary best reply <= L; honest payoff >= L - 2k delta = L - eps/4; E[tau] <= k(1
+ 2^-k delta^-(2^k-1)).

Not checked: other k or eps; the regret at finite horizons (see the programs above); the lower
bounds.

Command: `python3 check_explicit_profile_bounds.py`. Expected last line:
`PASS: explicit bounds of the one-bit and stationary profiles, k = 1..4`. Run time: about 5 s.

## check_payoff_tracking_examples.py

Exact check of Example (a) and (b) of the payoff-tracking section. For each x on a grid it finds the
least N such that the requirements hold at every n >= N: every n up to 6 ceil(1/eps) is checked
exactly, and the limit; this covers all n because the regret (x/10)(1 - 2/n) increases in n and
every tracking error has the form |c - a/n| with a, c >= 0. It also checks the closed forms of the
averages for n >= 2 and the identity n(U_i - A_i(n)) = E[X_i min(n, tau)] on 200 random finite laws
(fixed seed). Results: in (a) N_own = N_v = ceil(1/eps) for eps = 1/3, 1/10, 1/37, 1/100, 1/1000,
but N_own = N_v = 1 at eps = 1/2 (ceil(1/eps) = 2); in (b) N_v = ceil(1/(2 eps)), attained at x = 2
eps, and N_own = ceil(1/eps) for every grid value of x at which an N exists (x <= 10 eps), for eps =
1/3, 1/4, 1/10, 1/37, 1/100; at eps = 1/2 N_own is 1 or 2 depending on x.

Not checked: x off the grid {j eps/20 : 0 <= j <= 240} (the minimum over all x is proved in the
paper); other eps.

Command: `python3 check_payoff_tracking_examples.py`. Expected last line:
`PASS: payoff-tracking examples`. Run time: about 1 minute.

## check_reset_dag_example.py

The one-bit construction for reset-DAG games on one explicit game with three live states, shortest
singleton route d = 2 and longest route 3 (the successors are listed in the program). The nominees
of one shortest route play Q with probability p = eps/4 while the public bit is 0. For eps = 1/2,
2/5, 1/4 it checks E[tau] = (1 + p)/p^2 <= (d + 1) p^-d and computes the exact best reply of each
player at n = 5, 20, 60, 150 by backward induction over (date, state, bit), checking regret <= p + L
E[tau]/n; at n = 400 it checks every deviating average <= L + p (eps = 1/2). With `--long` it also
computes the exact regrets at n = 3100 for eps = 1/2 (0.325161, 0.482379, 0.486210; all below eps).

Not checked: other reset-DAG games, the lower bounds, the least horizon of this profile.

Command: `python3 check_reset_dag_example.py`. Expected last line:
`PASS: reset-DAG one-bit construction on the example`. Run time: about 10 s; with `--long` about 45
s.

## check_crossing_identities.py

Exact arithmetic for the proof of the cubic horizon under persistent crossings. On fixed
pseudo-random rational instances (fixed seeds) it checks: (1) the ledger of a stationary profile in a
two-state game (600 random games and products, exact discounted payoffs, the identity g_u = d V_u +
beta e_u V_u + beta c_u (V_u - V_ubar), the weighted identity for M and its bounds); (2) by
enumeration, that every pattern of absorbing masks and every family of candidate material masks for
0 to 3 pure players falls under the cases of the lemma on masks; (3) the arithmetic of columns (6000
random instances with a nonnegative weighted sum and 600 constructed equality cycles: a covering
column, or a 3-cycle with heights in (0,1) and V_i = q_i C_i + (1-q_i) V_{i+1}, or equality); (4) the
record identities of a phase (24 phases, 381 slots) and of a period (200 periods); (5) the facts of G_2,
with outcomes generated from the rules of the games G_k, used to show that G_2 does not have persistent
crossings.

Not checked: discounted equilibria (none is computed), the credits, the potential argument, any
statement about all games.

Command: `python3 check_crossing_identities.py`. Expected last line:
`PASS: ledger, mask classification, columns, records of phases and periods, table of G_2`. Run time:
about 6 s.

## check_interface_cases.py

For the lemma "programs for one run" of the appendix on finite proper interfaces. The program
generates instances of one live state with deterministic rows (6000 with seed 20261214 and 400 in
which pairs of players can leave, seed 7), in which a rare label of player j has probability
kappa_j n^(-alpha_j), builds the program of the lemma for each case at eta = 10^-4 and 10^-5, and
checks exactly that, for the honest product and for every label that is not off-plan, the total
variation distance of the conditional law of the leaving row from its limit falls at least by the
factor 10/3 from eta = 10^-4 to eta = 10^-5 (or the label never leaves), that the honest leaving
probability falls at most by the factor 200, and that both labels of an off-plan player hold against
the base labels of the other two. It also checks the exact numbers of the example on off-plan labels,
and the honest payoff and the product bound of the remark on tolerances that fall with the run index
(not the supremum of the deviations stated there).

Not checked: the lemma for all instances (the rates are pure powers of n and mixed players do not
move with n), its constants, the theorem on finite interfaces, any statement about horizons, the
claim that G_2 has no proper interface.

Command: `python3 check_interface_cases.py`. Expected last line: `all checks hold`. Run time: about
28 s.

## check_discounted_branch_example.py

The example of the appendix on discounted branches: a game H with three players, live states s and
t and labels W = 0, Q = 1, whose 16 rows are in `discounted_branch_game.json` (one record per state
and action profile, with the probabilities of staying, crossing and absorption and the terminal
payoff vector on absorption, as exact fractions; kappa = 1/1000; terminal payoffs in [1/10, 4];
dividing by 4 gives payoffs in [0,1] and divides every regret by 4). The program

1. checks each row of the data file against the rules of the table, coded from their statement in
   words;
2. checks kappa, the payoff range, and that every row in which a player quits is absorbed with
   probability at least 1/2 and pays that player at least 1, and that against peers who always wait
   each player gets at most 1 (natives 1);
3. checks that in the profile in which all players quit every unilateral deviation at date 0 is
   absorbed at date 0 with the same payoff (regret 0 at every horizon), and that in the perturbed
   table H^delta it loses delta;
4. evaluates the eleven equations of the discounted branch at d = 0 and the point (V = 1, z_s =
   (100,120,35), z_t = (2,1)), checks that all residuals vanish, computes the Jacobian exactly (dual
   numbers over fractions), checks its block lower triangular form and its determinant
   -7997/8000000, and computes the first-order coefficients;
5. derives from the table the vectors used in the occupation lemma and at state t, and checks every
   numerical constant of the proof of part (b) of the proposition and of the corollary and part (d);
6. checks the occupation identity and the three inequalities of the occupation lemma on the 694
   stationary profiles with quit probabilities in {0, 1/3, 1} under which play is absorbed with
   probability 1;
7. goes through the 64 pure stationary profiles at beta = 99/100, 999/1000, 9999/10000 (exact
   values, one-shot deviations) and checks that exactly three of them are stationary discounted
   equilibria.

Not checked: the branch at any d > 0 (no equation is solved; its existence is the implicit function
argument of the paper); mixed stationary equilibria other than the branch; any statement about all
profiles, which is proved in the paper.

Command: `python3 check_discounted_branch_example.py`. Expected last line:
`PASS: table, class, all-Q profile, branch at d = 0, constants of part (b), occupation identity, pure stationary equilibria`.
Run time: about 3 s.
