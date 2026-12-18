# How Long Does Approximate Equilibrium Take? Polynomial Horizons and Sharp Memory Separations in Recursive Stochastic Games

Tohid Atashbar. Version v1.2, 14 December 2026. Not yet peer reviewed.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25183884 (all versions). Version 1.2: https://doi.org/10.5281/zenodo.25198758 . Version 1.1: https://doi.org/10.5281/zenodo.25193560 . Version 1.0: https://doi.org/10.5281/zenodo.25183885 .

Earlier version. This paper revises *Approximate Nash Equilibrium Without Observable Mixing: An
Existence Theorem for Binary Three-Player Games with Two Live States*, version 1.3 (13 December
2026), which remains available unchanged at https://doi.org/10.5281/zenodo.25175666 . The changes
are listed in `CHANGELOG.md` and in the section "Changes since version 1.3" of the paper.

Version 1.2 rewrites Section 7 and Appendix M and adds two sections and three appendices: quadratic horizons for games with any number
of live states and no closed set of live states, with a constant that depends only on kappa and the
number of live states (the one-live-state theorem of version 1.1 now has a constant that is uniform
over payoff tables); a fixed game with the transitions of the game of Theorem B in which stopping by
all three players pays every player more than the limit of its approximate equilibrium payoffs, and whose least horizon
is again of order epsilon^-3 (an order already shown by the game of Theorem B); a horizon of order
epsilon^-(Upsilon+1) for games that satisfy a weighted condition on the players' own min-max
payoffs; certified intervals for the least regret from a
given horizon on; and four programs. Theorems A, B and C are unchanged. The additions are listed in
`CHANGELOG.md` and in the section "Changes in version 1.2" of the paper.

Version 1.1 added two theorems on fixed games (a horizon of order epsilon^-2 for each fixed game
with one live state, and a horizon of order epsilon^-3 for fixed games with two live states in which
some sequence of stationary discounted equilibria, with discount factors tending to one, keeps the
crossing probabilities in both directions bounded away from zero), an appendix with a sufficient
condition (a proper finite interface that satisfies a score condition) for horizons of order
epsilon^-3 in games with deterministic rows, an appendix with an example on branches of discounted
equilibria, and three programs (section "Changes in version 1.1" of the paper).

This paper is part of a continuing series of studies in game theory and economic theory by the
author. The current list, with a link to the repository of each paper, is at
https://github.com/tatashbar/tatashbar/blob/main/REPOSITORIES.md (section Stochastic games and
verification).


## What this is

A paper (`paper/horizon.pdf`, with its LaTeX source `paper/horizon.tex`) and the programs that
check, in exact rational arithmetic, the literal table of its fixed game, the explicit profiles
built on the fixed games, the examples on payoff tracking, some elementary steps of the proof of the
general bound, finite identities used in the proof of the cubic horizon under persistent crossings,
the cases of one lemma of the appendix on finite interfaces on generated instances, the game of the
appendix on discounted branches, examples for the quadratic horizons without a closed set of live
states, finite identities for the fixed game in which stopping by all three players is better for everyone, the
example game of the section on the weighted graph, and two examples of the appendix on certified
intervals, with their saved outputs.

- `paper/`: the paper and its source.
- `code/`: the programs (Python, standard library only), the data files `two_state_game.json` and
  `discounted_branch_game.json`, and `README.md`, which describes every program and what it checks.
- `code/outputs/`: the saved output of each program, in the file `<name of the program>.txt`.

## Summary

A profile of a recursive stochastic game is a uniform epsilon-equilibrium if, beyond some horizon,
no player gains more than epsilon in average payoff from a unilateral deviation at any longer
horizon. Existence theorems give such profiles but say neither how long the horizon must be nor how
much memory the profile needs. The paper studies both questions for three-player recursive games
with two actions per player at each live state and terminal payoffs in [0,1], mostly with two live
states and in Sections 7 and 9 with any finite number of live states. States and realized actions
are public; the probabilities with which actions are drawn are not. Let kappa be the least positive
probability of holding, crossing or absorbing in the kernel in which each row's absorbing outcomes
are merged.

1. A polynomial bound (Theorem A). With two live states, for every epsilon and initial live state a
   single independent profile with a finite public controller of at most C(epsilon kappa)^(-D) modes
   has regret at most epsilon at every horizon n >= C(epsilon kappa)^(-D), and its honest average
   tracks its own expected payoff. C and D are universal; no value of D is obtained. The proof rests
   on the corresponding bound for games with one live state, which is proved in the paper.
2. One bit against date and state (Theorem B). On one fixed deterministic game (payoffs in [14,17];
   divided by 17 they lie in [0,1], so the game is in the class), the least horizon is of order
   epsilon^-3 for unrestricted independent play, attained by a profile whose public controller
   records the state and one bit, and of order epsilon^-4 when prescribed play uses fresh draws that
   depend only on the date and the state. Deviations may use the full history in both cases.
3. More live states (Theorem C). A family with k live levels gives the exponents k+1 and 2^k, with
   least expected delays of orders epsilon^-k and epsilon^-(2^k-1).
4. Quadratic horizons from the transition graph (Section 7, rewritten in version 1.2). Call a set of
   live states closed if at each of its states some row is never absorbed, leaves the state with
   positive probability and moves only to states of the set; inside a closed set play can cross from
   state to state for ever without risk of absorption. Every game with three players, two actions
   per player and state, any number d of live states, terminal payoffs in [0,1] and no closed set
   has a finite public controller whose profile tracks its own expected payoff and has regret at most
   epsilon at every horizon n >= 1548 d^2 kappa^-(2d+3) epsilon^-2; the constant does not depend on
   the payoff table. With one live state no set is closed, and the horizon 688 kappa^-3 epsilon^-2
   holds for every game, uniformly over payoff tables; in one case the paper gives no bound on the
   number of modes of the controller that is uniform over payoff tables. The game of Theorem C with
   one live level needs order epsilon^-2 for every independent profile, so the exponent 2 cannot be
   lowered for this class.
5. A fixed game in which stopping by all three players is better for everyone (Section 8, new in version 1.2).
   The game G_2^+ has the transitions of the game of Theorem B; the stop by all three players pays
   every player 16 + 2^-17, more than the payoff 16 to which the payoffs of its approximate
   equilibria converge. Its least horizon is again of order epsilon^-3: the upper bound is the one-bit
   profile, and the lower bound holds for every independent profile and uses the regret at three
   finite horizons only; correlated profiles are not covered. The order epsilon^-3 for a fixed game
   with two live states was already shown by the game of Theorem B. It satisfies the weighted
   condition of item 6 for no weights and has no persistent crossings.
6. A weighted graph of the players' own min-max payoffs (Section 9, new in version 1.2). With any
   finite number of live states, if for every live state some positive weighting of the players makes
   no row raise the weighted sum of the natives (the least payoffs to which the other two players, randomizing independently, can
   hold each player), with absorption paid and live states valued at their natives, a horizon of order
   epsilon^-(Upsilon+1) suffices, where Upsilon is the largest number of states in a set of states
   with equal nonzero natives that are strongly connected by moves without absorption. The constant
   depends on the game and is not computed; the profile records an episode counter and is not a
   finite controller. The games of Theorem C show that Upsilon+1 cannot be lowered for the games
   with a given Upsilon; for a given game it can be too large. A game with two live states and
   Upsilon = 1 needs order epsilon^-2.
7. Persistent crossings (Section 10, new in version 1.1). A fixed game of the class of Theorem A has
   a horizon of order epsilon^-3 if some sequence of stationary discounted equilibria, with discount
   factors tending to one, keeps the probabilities of crossing from each live state to the other
   bounded away from zero. The profile depends on the public history; no controller size is claimed.
   The constant depends on the game, through the limit of one such sequence of equilibria. The game of
   Theorem B does not satisfy this condition.
8. Reset-DAG games (Appendix A). For unrestricted play the exponents are set by the shortest route
   of singleton moves to a stop, not by the number of live states.
9. Finite interfaces (Appendix O, new in version 1.1). For games with deterministic rows, a proper
   finite interface that satisfies a score condition is a sufficient condition for a horizon of
   order epsilon^-3, with a public controller of countably many modes. The game of Theorem B has no
   such interface.
10. A discounted branch (Appendix P, new in version 1.1). A game of the class has a branch of
    stationary discounted equilibria along which the probability of joint absorption tends to zero,
    while every ordinary 10^-9-equilibrium from its live state s, in the units of its table (terminal
    payoffs in [1/10, 4]), absorbs jointly with probability above 10^-5. This limits one method of
    proof; it is not a lower bound on any horizon.
11. Certified intervals (Appendix S, new in version 1.2). For one game, one initial live state and
    one horizon N, in a class with any finite numbers of players, live states and labels and terminal
    payoffs in [-1,1], the least regret that an independent profile can guarantee at every horizon
    from N on is enclosed, for rational data, in intervals with rational end points of any prescribed
    width: lower end points by quantifier elimination over finitely many horizons, upper end points by
    finite public controllers with the same N. The punishment and attribution lemmas are cited from
    the author's paper on finite memory; no lower bound of the paper rests on this appendix.
12. Payoff tracking (Section 11). If regret must be small and the honest average must be close to the
    profile's own eventual payoff, a horizon linear in 1/epsilon is possible exactly when some exact
    equilibrium has finite payoff-weighted expected absorption time; with a prescribed payoff vector
    the bounds differ by a factor two, and both ends are attained.

## What is not claimed

- Theorem A rests on the one-live-state bound proved in the paper. It gives no optimal or numerical
  exponent, does not implement a prescribed payoff target, does not cover signed payoffs or more
  states, actions or players, and gives no algorithm polynomial in the bit size of kappa. The
  selector map of version 1.3 is used as proved there.
- Theorems B and C are proved for one family of constructed games. They give the lower bound D >= 3
  for Theorem A (and D_1 >= 2 for the one-live-state bound) and no upper bound; the paper does not
  claim that the general bound is cubic.
- The quadratic horizons hold for games without a closed set of live states; the condition is
  sufficient, not necessary, and nothing is said about games with a closed set, among them the games
  of Theorem C with two or more levels. The constants are not optimized; no bound on the number of
  modes is given for several live states, and for one live state no bound on the number of modes that
  is uniform over payoff tables is given in one case. The matching lower bound is proved for one game.
  Neither result is used in the proof of Theorem A.
- The game of Section 8 is a single game; it gives no upper bound for the class, and the order
  epsilon^-3 for a fixed game with two live states is already given by the game of Theorem B. Its
  constants are not computed, and correlated profiles are not covered.
- The weighted-graph bound holds under its condition only, which is a condition on the natives; its
  exponent is an upper bound for each game of the class and, for each value of Upsilon, cannot be
  lowered for the games with that value; it is not the order for each game; its constants depend on the game
  and are not computed; its profile is not a finite controller; it gives no bound on D.
- The cubic horizon under persistent crossings holds under that condition only, gives no bound on D,
  and claims no controller size; its constant depends on the game.
- Whether every fixed game of the class of Theorem A has a horizon of order epsilon^-3 for
  unrestricted play, and whether some fixed game needs more, are open; both questions concern only
  games that have a closed set of live states, do not satisfy the weighted condition, and satisfy
  neither the hypothesis of the persistent-crossing theorem nor that of the interface theorem.
- The interface appendix covers deterministic rows only, gives no lower bound and no bound on the
  horizon of Theorem A, its constants depend on the game and on the interface, and its controller
  has countably many modes. The discounted-branch example is not a lower bound: the game has an exact
  equilibrium with regret zero at every horizon.
- The appendix on certified intervals gives intervals of any prescribed width for rational data,
  with no bound on the computation, no decision at equality and no horizon bound; no other result
  rests on it, and it does not extend Theorems A, B or C to signed payoffs.
- The bit is a function of the public history; the paper does not claim that it must be public, that
  observation of past actions is indispensable, or that one bit is the least memory that attains the
  first order. The unrestricted lower bounds cover every independent profile, also with private
  seeds; the date-and-state lower bounds say nothing about mixtures of date-and-state plans held as
  private seeds or about other hidden memory. Correlated profiles are not covered.
- The separations are asymptotic and their constants are not computed. At tolerances from 1/2 to 1/4
  an explicit stationary date-and-state profile needs a horizon more than one hundred times shorter
  than the one-bit profile of the proof. In computations down to a tolerance of 1/16 the stationary
  profiles keep the shorter horizon; the tolerance below which the one-bit construction overtakes
  them is not computed.
- For reset-DAG games the constants depend on the game, and the exponent of date-and-state play is
  not determined. The payoff-tracking criterion does not characterize the regret-only horizon.
- The results have not yet been peer reviewed.

## Relation to earlier work

Version 1.3 of this work proved the qualitative existence of uniform approximate equilibria in the
class of Theorem A. On 12 December 2026, before version 1.3 appeared, Yannik Ole Schiffner made
public a Lean 4 formalization of a proof that every finite stochastic game with public states and
realized actions has a uniform equilibrium payoff from every initial state
(doi:10.5281/zenodo.25130585), with an accompanying paper. His theorem is broader and contains the
qualitative conclusion of version 1.3; it asserts that a suitable horizon exists and does not bound
it. The existence proof of version 1.3 was developed independently; this is not a claim of earlier
release. The present paper studies the quantities that the existence assertion does not bound. A
note of E. Gershuni of 12 December 2026, an unformalized proof draft, covers part of the class of
version 1.3. A note of B. Cowgill gives, for ordinary quitting games with m players, a horizon of
order m^2/epsilon^2 for every attainable payoff with constants uniform over normalized payoff
tables. On three-player ordinary quitting games with one quit action per player both that note and the one-live-state theorem of
Section 7 give horizons of order epsilon^-2, uniform over payoff tables; the note covers every
attainable payoff and any numbers of players and of quit actions, and bounds uniformly the number
of dates at which its profiles are active; the theorems of Section 7 cover several action profiles
that keep play at the live state, rows absorbed with probability below one, and several live
states. The paper also relates its results to work on clocks and memory in the Big Match (Hansen,
Ibsen-Jensen and Neyman), on patience and value iteration in zero-sum concurrent games, on
stationary discounted equilibria (Fink; Takahashi), their limits (Sorin) and profiles built from
them (notes of B. Cowgill), on absorption paths in quitting games, on graph conditions and several
live states (Solan and Vieille; notes of B. Cowgill), on computing equilibria, values and least
regrets (Solan and Vieille; Hansen, Koucky, Lauritzen, Miltersen and Tsigaridas; Oliu-Barton;
Ummels and Wojtczak; Rajasekaran and Vardi; notes of B. Cowgill and E. Gershuni), and on identifying
a deviator (Alon, Gunby, He, Shmaya and Solan; the author's paper on identifying a deviator); see
its Section 4. The punishment and attribution lemmas of the appendix on certified intervals are
cited from the author's paper on finite memory in public recursive games.

## How to run

The programs need Python 3.10 or later and use only the standard library. `code/README.md` gives the
command of each program, what it checks and the last line that it prints. Run every command from the
folder `code/`:

- `python3 fixed_game_horizons.py`: the fixed games with k = 1 to 4 live levels and the two explicit
  profiles.
- `python3 fixed_game_independent_check.py two_state_game.json`: a separately written check of the
  two-level game; with `--long` it adds the exact least horizon of the one-bit profile at epsilon =
  1/3 (about 2 minutes).
- `python3 payoff_moment_examples.py`: the two examples on payoff tracking.
- `python3 polynomial_bound_components.py`: elementary steps used in the proof of Theorem A, on
  small finite sets of rational inputs.
- `python3 check_fixed_game_least_horizons.py two_state_game.json`: exact least horizons of the
  one-bit and stationary profiles of the two-level game quoted in the paper (about 2.5 minutes).
- `python3 check_family_horizons_float.py two_state_game.json`: least horizons of two parametrized
  families, with the horizon scan in floating point (about 2 minutes).
- `python3 check_explicit_profile_bounds.py`: the explicit bounds of the one-bit and stationary
  profiles for k = 1 to 4.
- `python3 check_payoff_tracking_examples.py`: the two payoff-tracking examples, by exact least
  horizons.
- `python3 check_reset_dag_example.py`: the one-bit construction on one reset-DAG game (with
  `--long`, more horizons).
- `python3 check_crossing_identities.py`: finite identities and a case split used in the proof of
  the cubic horizon under persistent crossings, and the facts of the fixed game, with outcomes
  generated from the rules of the games, used to show that it does not have persistent crossings
  (about 6 seconds).
- `python3 check_interface_cases.py`: the cases of one lemma of the interface appendix on 6400
  generated instances, the numbers of one example, and the honest payoff and a product bound of one
  remark (about 30 seconds).
- `python3 check_discounted_branch_example.py`: the game of the discounted-branch appendix, read from
  `discounted_branch_game.json`, its branch at the limit, the constants of the proof and its pure
  stationary equilibria at three discount factors (about 3 seconds).
- `python3 check_graph_condition_examples.py`: the numbers of crosses and the closed sets of three
  small games, the rescaled shares of one cyclic example and one decomposition near a dry edge, for
  the section on quadratic horizons (under one second).
- `python3 check_joint_stop_game.py`: finite identities and inequalities for the game in which
  stopping by all three players is better for everyone (under one second).
- `python3 check_weighted_condition_example.py`: the example game of the weighted-graph section, with
  its natives given as inputs: its rows, the weighted condition, the graph, and exact payoffs of one
  stationary profile at several horizons (about 1 second).
- `python3 check_signed_cutoff_example.py`: the two examples of the appendix on certified intervals
  at every horizon up to 50 and one instance of an inequality of its main proof (under one second).

All arithmetic is exact (Python fractions), except the horizon scan of
`check_family_horizons_float.py`. The programs check examples and algebraic steps; they are not
proofs, no program is a solver, and no program checks the general theorem, the theorems added in
version 1.1 or 1.2 or any lower bound. The saved outputs are in `code/outputs/`.

## How to build the paper

Run `pdflatex horizon.tex` three times in `paper/`. The reference list is written out in the source,
so no bibliography program is needed.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Astra
6.2 (OpenAI) and Claude Fable 5.2 (Anthropic), inside his own AI modeling tool, Economic Modeling
Studio ("The Studio"), https://github.com/tatashbar/Economic-Modeling-Studio, under the author's
direction and step-by-step guidance; see the section of that name in the paper. The author is
responsible for the content and for any errors.

The views expressed are those of the author and do not necessarily represent the views of the IMF,
its Executive Board, or IMF management.

## Licence

Paper, saved outputs, data files and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

> This repository is part of my **experiments** with [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio), using different AI models ([summary of all repositories](https://github.com/tatashbar/tatashbar/blob/main/REPOSITORIES.md)). I choose each problem, suggest how to attack it, and guide the work step by step. I follow the main reasoning, and accept it, reject it, or suggest another way. I usually do not read every line of the texts or the code, except in specific cases. So if you ask me later about a specific line, I will most probably need to go back and read it to refresh my memory. Any errors are mine. The results are not yet peer reviewed.
