# How Long Does Approximate Equilibrium Take? Polynomial Horizons and Sharp Memory Separations in Recursive Stochastic Games

Tohid Atashbar. Version v1.0, 14 December 2026. Not yet peer reviewed.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25183884 (all versions). Version 1.0: https://doi.org/10.5281/zenodo.25183885 .

Earlier version. This paper revises *Approximate Nash Equilibrium Without Observable Mixing: An
Existence Theorem for Binary Three-Player Games with Two Live States*, version 1.3 (13 December
2026), which remains available unchanged at https://doi.org/10.5281/zenodo.25175666 . The changes
are listed in `CHANGELOG.md` and in the section "Changes since version 1.3" of the paper.

This paper is part of a continuing series of studies in game theory and economic theory by the
author. The current list, with a link to the repository of each paper, is at
https://github.com/tatashbar/tatashbar/blob/main/REPOSITORIES.md (section Stochastic games and
verification).


## What this is

A paper (`paper/horizon.pdf`, with its LaTeX source `paper/horizon.tex`) and the programs that
check, in exact rational arithmetic, the literal table of its fixed game, the explicit profiles
built on the fixed games, the examples on payoff tracking and some elementary steps of the proof of
the general bound, with their saved outputs.

- `paper/`: the paper and its source.
- `code/`: the programs (Python, standard library only), the data file `two_state_game.json`, and
  `README.md`, which describes every program and what it checks.
- `code/outputs/`: the saved output of each program, in the file `<name of the program>.txt`.

## Summary

A profile of a recursive stochastic game is a uniform epsilon-equilibrium if, beyond some horizon,
no player gains more than epsilon in average payoff from a unilateral deviation at any longer
horizon. Existence theorems give such profiles but say neither how long the horizon must be nor how
much memory the profile needs. The paper studies both questions for three-player recursive games
with two live states, two actions per player at each live state and terminal payoffs in [0,1].
States and realized actions are public; the probabilities with which actions are drawn are not. Let
kappa be the least positive probability of holding, crossing or absorbing in the kernel in which
each row's absorbing outcomes are merged.

1. A polynomial bound (Theorem A). For every epsilon and initial live state a single independent
   profile with a finite public controller of at most C(epsilon kappa)^(-D) modes has regret at most
   epsilon at every horizon n >= C(epsilon kappa)^(-D), and its honest average tracks its own
   expected payoff. C and D are universal; no value of D is obtained. The proof rests on the
   corresponding bound for games with one live state, which is proved in the paper.
2. One bit against date and state (Theorem B). On one fixed deterministic game (payoffs in [14,17];
   divided by 17 they lie in [0,1], so the game is in the class), the least horizon is of order
   epsilon^-3 for unrestricted independent play, attained by a profile whose public controller
   records the state and one bit, and of order epsilon^-4 when prescribed play uses fresh draws that
   depend only on the date and the state. Deviations may use the full history in both cases.
3. More live states (Theorem C). A family with k live levels gives the exponents k+1 and 2^k, with
   least expected delays of orders epsilon^-k and epsilon^-(2^k-1).
4. Reset-DAG games (Appendix A). For unrestricted play the exponents are set by the shortest route
   of singleton moves to a stop, not by the number of live states.
5. Payoff tracking (Section 7). If regret must be small and the honest average must be close to the
   profile's own eventual payoff, a horizon linear in 1/epsilon is possible exactly when some exact
   equilibrium has finite payoff-weighted expected absorption time; with a prescribed payoff vector
   the bounds differ by a factor two, and both ends are attained.

## What is not claimed

- Theorem A rests on the one-live-state bound proved in the paper. It gives no optimal or numerical
  exponent, does not implement a prescribed payoff target, does not cover signed payoffs or more
  states, actions or players, and gives no algorithm polynomial in the bit size of kappa. The
  selector map of version 1.3 is used as proved there.
- Theorems B and C are proved for one family of constructed games. They give the lower bound D >= 3
  for Theorem A and no upper bound; the paper does not claim that the general bound is cubic.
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
version 1.3. The paper also relates its results to work on clocks and memory in the Big Match
(Hansen, Ibsen-Jensen and Neyman) and on patience and value iteration in zero-sum concurrent games;
see its Section 4.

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

All arithmetic is exact (Python fractions), except the horizon scan of
`check_family_horizons_float.py`. The programs check examples and algebraic steps; they are not
proofs, no program is a solver, and no program checks the general theorem or any lower bound. The
saved outputs are in `code/outputs/`.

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

Paper, saved outputs, data file and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.
