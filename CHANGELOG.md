# Changes

## v1.1 (14 December 2026)

Additions; Theorems A, B and C and their proofs are unchanged.

- New Section 7 with Appendix M: for every fixed game with one live state (three players, two
  actions each, rows absorbed with any probability) a finite public controller gives a horizon
  C_G epsilon^-2, with a constant that depends on the game; no bound of that order uniform over
  payoff tables is claimed. The game G_1 of Theorem C needs order epsilon^-2 for every independent
  profile, so the exponent 2 cannot be lowered in general and the exponent of the uniform
  one-live-state bound is at least 2.
- New Section 8 with Appendix N: a fixed game of the class of Theorem A has a horizon of order
  epsilon^-3 if some sequence of stationary discounted equilibria, with discount factors tending to
  one, keeps the probabilities of crossing in both directions bounded away from zero; the profile
  depends on the public history, no controller size is claimed, and the constant depends on the
  game. The game G_2 of Theorem B does
  not satisfy this condition.
- New Appendix O: for games with deterministic rows, a proper finite interface that satisfies a
  score condition is a sufficient condition for a horizon of order epsilon^-3, with a public
  controller of countably many modes; G_2 has no such interface.
- New Appendix P: a game of the class with a branch of stationary discounted equilibria along which
  joint absorption vanishes, while every ordinary 10^-9-equilibrium from its live state s, in the
  units of its table (terminal payoffs in [1/10, 4]),
  absorbs jointly with probability above 10^-5. It limits one method of proof and is not a lower
  bound on any horizon.
- New programs with saved outputs: `check_crossing_identities.py`, `check_interface_cases.py`, and
  `check_discounted_branch_example.py` with the data file `discounted_branch_game.json`.
- Abstract, introduction, the remarks on the scope of the lower bounds, the outline of the
  one-live-state proof, the sections on earlier work, programs and limits, and the last section
  updated to state the new results with their limits. The sentence of version 1.0 that no exponent
  is computed for one live state now refers to the uniform bound only. New references: Fink (1964),
  Takahashi (1964), Sorin (1986), Ashkenazi-Golan, Krasikov, Rainer and Solan (2024), notes of
  B. Cowgill and E. Gershuni on horizons and calendars for quitting games, and notes of B. Cowgill on
  profiles built from stationary discounted equilibria.
- New section "Changes in version 1.1".

## v1.0 (14 December 2026)

First version under the title *How Long Does Approximate Equilibrium Take? Polynomial Horizons and
Sharp Memory Separations in Recursive Stochastic Games*. It revises *Approximate Nash Equilibrium
Without Observable Mixing: An Existence Theorem for Binary Three-Player Games with Two Live States*,
version 1.3 of 13 December 2026, which remains available unchanged at
https://doi.org/10.5281/zenodo.25175666 .

Changes from version 1.3:

- Subject. Version 1.3 proved the qualitative existence of uniform approximate equilibria in its
  class. That conclusion is contained in a broader existence theorem for all finite stochastic games
  with public states and realized actions, made public by Y. O. Schiffner on 12 December 2026,
  before version 1.3 appeared. The revised paper studies what the existence assertion does not
  bound: the horizon and the memory that uniform approximate equilibria need.
- New title, abstract and introduction; a new section on earlier work, with the dates of Schiffner's
  release and of version 1.3, and a note of E. Gershuni of 12 December 2026.
- New Theorem A: a polynomial bound C(epsilon kappa)^(-D) on the horizon and on the size of a finite
  public controller for the class of version 1.3, with the corresponding bound for games with one
  live state, proved in the paper. The arguments of version 1.3 that it uses are restated with their
  hypotheses.
- New Theorems B and C, with full proofs: on fixed games the least horizon is of order
  epsilon^-(k+1) for unrestricted independent play (one bit suffices) and of order epsilon^-(2^k)
  for date-and-state play.
- New appendix on reset-DAG games and new section on the payoff-weighted absorption-time criterion
  for regret with payoff tracking.
- New programs, with saved outputs, in exact rational arithmetic. The programs of version 1.3, which
  check its qualitative lemmas, remain in its archived record.
- New sections "What is not claimed" and "Changes since version 1.3".
