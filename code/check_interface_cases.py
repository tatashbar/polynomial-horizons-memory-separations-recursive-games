"""Exact checks for the appendix "Cubic horizons from a finite proper interface".

What is checked (exact rational arithmetic, Python standard library only):

1. The case analysis of the lemma "programs for one run", on generated instances. An instance is one live
   state with deterministic rows (each row leaves the state or holds), a limit product x under which every row
   in the supports holds, and a sequence of products y^n in which each quiet player j plays its other label with
   probability kappa_j * n^(-alpha_j) (kappa_j = 0: the player is absent) and each mixed player plays a fixed
   mixed action. For each instance the program builds the product of the lemma at eta = 10^-4 and 10^-5 and
   checks, for the honest test and for every label of every player that is not off-plan:
     - the conditional law of the leaving row is within O(eta) in total variation of the limit of the
       conditional laws under y^n (its total variation distance falls at least by the factor 10 / 3 when
       eta falls by the factor 10), or the new leaving probability is exactly zero;
     - a label whose new leaving probability is positive also has positive leaving probability under y^n;
     - the honest leaving probability is at least of order eta^2 (it falls by at most the factor 200);
   and, where the lemma uses off-plan labels, that both labels of each off-plan player hold against the base
   labels of the other two players (part (c) of the lemma). Since scores are expectations of a function with
   values in [0,1] under these laws, prices play no role in these checks.
   6000 instances are drawn with a fixed seed, and 400 further instances in which every pair of quiet players
   can leave (the case of three material edges).

2. The example "why off-plan labels are needed": the scores under the products (n^-3, n^-2, n^-2) at
   n = 10, 100, 1000; the program of the lemma (A plays Q with probability eta, B and C play W) and its scores;
   the payoff 2*eta of an off-plan Q of B; the native 0 of B against (W, W); the exact equilibrium (Q, Q, Q);
   and, on a grid of rational (a, b, c), the per-date implication used in the example:
   if both score bounds hold and bc <= 2 eta (a + (1 - a) bc), then the leaving probability is at most 64 eta^3.

3. The example on falling tolerances: the honest payoff 1/2 + eta/(2(2 - eta)) of A under a constant eta, by
   solving the one-step equation, and, for eta_k = eta_*/(k+1)^2 with eta_* = 1/100, the bound
   1 - prod_{l<m}(1 - eta_{2l})/2 <= 1/2 + sum_{l<m} eta_{2l}/2 for m = 1, ..., 200.

What is not checked: the lemma for all instances (the generated rates are pure powers of n, and the mixed
players' mixed actions do not move with n); the constants of the lemma; Theorem "cubic horizon from a proper
finite interface" itself, its supermartingale argument, or any statement about horizons; the claim that G_2 has
no proper interface. No program proves a theorem; the appendix rests on its written proofs.

Usage: python3 check_interface_cases.py   (no options; no file is written; exit code 0 when all checks hold)
"""
import random
import sys
from fractions import Fraction as Fr
from itertools import combinations, product

ROWS = list(product((0, 1), repeat=3))
FAILURES = []


def fail(msg):
    FAILURES.append(msg)


# ---------------------------------------------------------------------------------------------------------
# Part 1: the case analysis
# struct[j] = ('mixed', prob of label 1)  or  ('quiet', base label, kappa, alpha)


def limit_law(struct, table, fixed):
    """Limit as n -> infinity of the conditional law of the leaving row under y^n (labels in `fixed` fixed).
    None if no row with positive weight leaves."""
    best, coef = None, {}
    for row in ROWS:
        if any(row[j] != fixed[j] for j in fixed) or not table[row]:
            continue
        c, e, ok = Fr(1), Fr(0), True
        for j in range(3):
            if j in fixed:
                continue
            s = struct[j]
            if s[0] == 'mixed':
                c *= s[1] if row[j] == 1 else 1 - s[1]
            elif row[j] != s[1]:
                if s[2] == 0:
                    ok = False
                    break
                c *= s[2]
                e += s[3]
        if not ok or c == 0:
            continue
        coef[row] = (e, c)
        if best is None or e < best:
            best = e
    if best is None:
        return None
    tot = sum(c for (e, c) in coef.values() if e == best)
    return {row: c / tot for row, (e, c) in coef.items() if e == best}


def program_law(prog, table, fixed):
    """Exact leaving probability and conditional law of the leaving row under a fixed product."""
    mass = {}
    for row in ROWS:
        if any(row[j] != fixed[j] for j in fixed) or not table[row]:
            continue
        w = Fr(1)
        for j in range(3):
            if j in fixed:
                continue
            s = prog[j]
            if s[0] == 'mixed':
                w *= s[1] if row[j] == 1 else 1 - s[1]
            else:
                w *= s[2] if row[j] != s[1] else 1 - s[2]
        if w > 0:
            mass[row] = w
    tot = sum(mass.values())
    if tot == 0:
        return Fr(0), None
    return tot, {r: w / tot for r, w in mass.items()}


def tv(a, b):
    return sum(abs(a.get(k, 0) - b.get(k, 0)) for k in set(a) | set(b)) / 2


def mask_leaves(struct, table, mask):
    for row in ROWS:
        if all(struct[j][0] != 'quiet' or ((row[j] != struct[j][1]) == (j in mask)) for j in range(3)):
            if table[row]:
                return True
    return False


def material_masks(struct, table, quiet):
    ms = []
    for k in range(1, len(quiet) + 1):
        for S in combinations(quiet, k):
            if mask_leaves(struct, table, S) and all(struct[j][2] != 0 for j in S):
                ms.append((frozenset(S), sum(struct[j][3] for j in S)))
    if not ms:
        return set()
    mn = min(e for _, e in ms)
    return {S for S, e in ms if e == mn}


def ladder(struct, players, eta):
    """Ladder of the lemma: classes of comparable players (equal exponent), class m gets eta^m times rho_j."""
    pos = [j for j in players if struct[j][2] != 0]
    alphas = sorted(set(struct[j][3] for j in pos))
    rates = {}
    for m, a in enumerate(alphas):
        cl = [j for j in pos if struct[j][3] == a]
        kmax = max(struct[j][2] for j in cl)
        for j in cl:
            rates[j] = eta ** (m + 1) * struct[j][2] / kmax
    return rates


def build(struct, table, eta):
    """The product of the lemma. Returns (product, case name, set of off-plan players)."""
    quiet = [j for j in range(3) if struct[j][0] == 'quiet']
    rates = {j: Fr(0) for j in quiet}
    offplan = set()
    if len(quiet) == 1:
        rates[quiet[0]] = Fr(1)
        case = 'Case 1'
    elif len(quiet) == 2:
        A, B = quiet
        sA, sB = mask_leaves(struct, table, (A,)), mask_leaves(struct, table, (B,))
        if not sA and not sB:
            rates[A] = rates[B] = Fr(1)
            case = 'Case 2a'
        elif sA != sB:
            rates[A if sA else B] = Fr(1)
            case = 'Case 2b'
        else:
            rates.update(ladder(struct, (A, B), eta))
            case = 'Case 2c'
    elif len(quiet) == 3:
        O = [j for j in quiet if mask_leaves(struct, table, (j,))]
        if len(O) >= 2:
            rates.update(ladder(struct, O, eta))
            case = 'Case 3a'
        elif len(O) == 0:
            edges = [S for S in material_masks(struct, table, quiet) if len(S) == 2]
            if not edges:
                for j in quiet:
                    rates[j] = Fr(1)
                case = 'Case 3b, no material edge'
            elif len(edges) == 3:
                rates.update(ladder(struct, quiet, eta))
                case = 'Case 3b, three material edges'
            elif len(edges) == 2:
                a = list(edges[0] & edges[1])[0]
                rates[a] = Fr(1)
                rates.update(ladder(struct, [j for j in quiet if j != a], eta))
                case = 'Case 3b, two material edges'
            else:
                a, b = sorted(edges[0])
                c = [j for j in quiet if j not in (a, b)][0]
                if struct[a][3] == struct[b][3]:
                    rates.update(ladder(struct, (a, b), eta))
                    case = 'Case 3b, one material edge (i)'
                else:
                    dom, sub = (a, b) if struct[a][3] < struct[b][3] else (b, a)
                    if mask_leaves(struct, table, (dom, c)):
                        rates[dom], rates[sub] = Fr(1), eta
                        case = 'Case 3b, one material edge (ii)'
                    else:
                        rates[dom] = rates[sub] = eta
                        case = 'Case 3b, one material edge (iii)'
        else:
            A = O[0]
            B, C = [j for j in quiet if j != A]
            if not mask_leaves(struct, table, (B, C)):
                rates[A] = Fr(1)
                case = 'Case 3c, BC not an edge'
            else:
                mat = material_masks(struct, table, quiet)
                fA, fBC = frozenset((A,)), frozenset((B, C))
                if mat == {fBC}:
                    rates[B] = rates[C] = eta
                    case = 'Case 3c, only BC material'
                elif mat == {fA, fBC}:
                    rates[B] = rates[C] = eta
                    rates[A] = struct[A][2] / (struct[B][2] * struct[C][2]) * eta * eta
                    case = 'Case 3c, A and BC material'
                elif mat == {fA}:
                    rates[A] = eta
                    offplan = {B, C}
                    case = 'Case 3c, off-plan labels'
                else:
                    raise RuntimeError('unexpected material masks')
    else:
        raise RuntimeError('no quiet player')
    prog = [struct[j] if struct[j][0] == 'mixed' else ('rate', struct[j][1], rates[j]) for j in range(3)]
    return prog, case, offplan


def check_instance(struct, table, etas=(Fr(1, 10**4), Fr(1, 10**5))):
    res = {}
    case = None
    for eta in etas:
        prog, case, offplan = build(struct, table, eta)
        out = {}
        ex, law = program_law(prog, table, {})
        out['honest'] = (ex, tv(law, limit_law(struct, table, {})) if law else None)
        for i in range(3):
            for z in (0, 1):
                if i in offplan and z != struct[i][1]:
                    others = [j for j in range(3) if j != i]
                    for zz in (0, 1):
                        row = [0, 0, 0]
                        row[i] = zz
                        for j in others:
                            row[j] = struct[j][1]
                        if table[tuple(row)]:
                            return 'part (c) fails', case
                    out[(i, z)] = ('off-plan', None)
                    continue
                lim = limit_law(struct, table, {i: z})
                nx, nl = program_law(prog, table, {i: z})
                if nx == 0:
                    out[(i, z)] = ('zero', None)
                elif lim is None:
                    return 'label leaves under the program but not under y^n %r' % ((i, z),), case
                else:
                    out[(i, z)] = ('tv', tv(nl, lim))
        res[eta] = out
    e1, e2 = etas
    ratio = e2 / e1
    for key in res[e1]:
        a, b = res[e1][key], res[e2][key]
        if key == 'honest':
            if a[0] == 0 or b[0] == 0:
                return 'honest leaving probability zero', case
            if b[1] > 3 * ratio * a[1]:
                return 'honest law not within O(eta)', case
            if b[0] < ratio ** 2 * a[0] / 2:
                return 'honest leaving probability below order eta^2', case
            continue
        if a[0] != b[0]:
            return 'status of label %r changes with eta' % (key,), case
        if a[0] == 'tv' and b[1] > 3 * ratio * a[1]:
            return 'law of label %r not within O(eta)' % (key,), case
    a0, b0 = res[e1]['honest'][0], res[e2]['honest'][0]
    order = 0 if b0 == a0 else (1 if b0 * 20 >= a0 else 2)
    return 'ok', case, order


def random_instance(rng):
    while True:
        nq = rng.choice((1, 2, 3, 3, 3))
        quiet = set(rng.sample(range(3), nq))
        struct = []
        for j in range(3):
            if j in quiet:
                base = rng.randint(0, 1)
                if rng.random() < 0.15:
                    struct.append(('quiet', base, Fr(0), Fr(1)))
                else:
                    struct.append(('quiet', base, rng.choice((Fr(1, 3), Fr(1, 2), Fr(1), Fr(2), Fr(5))),
                                   rng.choice((Fr(1), Fr(1), Fr(2), Fr(3), Fr(3, 2), Fr(1, 2)))))
            else:
                struct.append(('mixed', rng.choice((Fr(1, 5), Fr(1, 3), Fr(1, 2), Fr(3, 4)))))
        pe = rng.choice((3, 5, 7))
        table = {}
        for row in ROWS:
            insupp = all(struct[j][0] == 'mixed' or row[j] == struct[j][1] for j in range(3))
            table[row] = False if insupp else (rng.randrange(10) < pe)
        if limit_law(struct, table, {}) is not None:
            return struct, table


def edge_instance(rng):
    while True:
        struct = []
        for j in range(3):
            kap = Fr(0) if rng.randrange(10) == 0 else rng.choice((Fr(1, 2), Fr(1), Fr(3)))
            struct.append(('quiet', rng.randint(0, 1), kap, Fr(1)))
        table = {}
        for row in ROWS:
            on = sum(row[j] != struct[j][1] for j in range(3))
            table[row] = (on >= 2) if on != 3 else (rng.randrange(2) == 0)
            if on == 2 and rng.randrange(20) < 3:
                table[row] = False
        if limit_law(struct, table, {}) is not None:
            return struct, table


def part1():
    print('Part 1: case analysis of the lemma "programs for one run" (eta = 10^-4 and 10^-5)')
    for title, gen, seed, count in (('generated instances', random_instance, 20261214, 6000),
                                    ('instances in which pairs leave', edge_instance, 7, 400)):
        rng = random.Random(seed)
        counts, orders, bad = {}, {}, 0
        for _ in range(count):
            struct, table = gen(rng)
            try:
                r = check_instance(struct, table)
            except RuntimeError as exc:
                r = (str(exc), None)
            if r[0] != 'ok':
                bad += 1
                fail('part 1 (%s): %s in %s; instance %r %r' % (title, r[0], r[1], struct, table))
                continue
            counts[r[1]] = counts.get(r[1], 0) + 1
            orders[r[1]] = max(orders.get(r[1], 0), r[2])
        print('  %s: %d, failures: %d' % (title, count, bad))
        for c in sorted(counts):
            print('    %-36s %5d   honest leaving probability of order eta^%d at most' % (c, counts[c], orders[c]))


# ---------------------------------------------------------------------------------------------------------
# Part 2: the example on off-plan labels.  Players A, B, C = 0, 1, 2; W = 0, Q = 1; units of the example.

EX_TABLE = {
    (0, 0, 0): 'hold', (0, 1, 0): 'hold', (0, 0, 1): 'hold',
    (1, 0, 0): (1, 1, 1),            # crosses to t; price (1, 1, 1)
    (1, 1, 0): (1, 2, 1), (1, 0, 1): (1, 1, 2), (0, 1, 1): (0, 1, 1), (1, 1, 1): (0, 1, 1),
}


def ex_score(probs, i, z):
    """Score of label z of player i: conditional expected payoff given that the row leaves (0 if it never does)."""
    num, den = Fr(0), Fr(0)
    for row in ROWS:
        if row[i] != z:
            continue
        w = Fr(1)
        for j in range(3):
            if j != i:
                w *= probs[j] if row[j] == 1 else 1 - probs[j]
        out = EX_TABLE[row]
        if out != 'hold' and w > 0:
            num += w * out[i]
            den += w
    return num / den if den else Fr(0)


def part2():
    print('Part 2: the example "why off-plan labels are needed"')
    for n in (10, 100, 1000):
        probs = (Fr(1, n ** 3), Fr(1, n ** 2), Fr(1, n ** 2))
        mx = max(ex_score(probs, i, z) for i in range(3) for z in (0, 1))
        ok = mx <= 1 + Fr(1, n)
        if not ok:
            fail('part 2: score above 1 + 1/n at n = %d' % n)
        print('  n = %4d: largest score - 1 = %s (at most 1/n: %s)' % (n, mx - 1, ok))
    eta = Fr(1, 1000)
    probs = (eta, Fr(0), Fr(0))
    sc = {(i, z): ex_score(probs, i, z) for i in range(3) for z in (0, 1) if not (i > 0 and z == 1)}
    ok = all(v <= 1 for v in sc.values())
    holds = all(EX_TABLE[r] == 'hold' for r in ((0, 0, 0), (0, 1, 0), (0, 0, 1)))
    fault = eta * EX_TABLE[(1, 1, 0)][1] + (1 - eta) * 0
    native = all(EX_TABLE[(0, zz, 0)] == 'hold' for zz in (0, 1))
    eq = all(EX_TABLE[tuple(0 if j == i else 1 for j in range(3))][i] <= EX_TABLE[(1, 1, 1)][i] for i in range(3))
    for flag, msg in ((ok, 'scores of labels that are not off-plan at most 1'), (holds, 'rows of part (c) hold'),
                      (fault == 2 * eta, 'off-plan Q of B pays 2 eta'), (native, 'native of B against (W, W) is 0'),
                      (eq, '(Q, Q, Q) is an exact equilibrium')):
        if not flag:
            fail('part 2: ' + msg)
        print('  program at eta = 1/1000: %s: %s' % (msg, flag))
    grid = [Fr(0)] + [Fr(1, 2 ** k) for k in range(0, 41)]
    for eta in (Fr(1, 16), Fr(1, 32), Fr(1, 64)):
        worst, n_ok = Fr(0), 0
        for a in grid:
            for b in grid:
                for c in grid:
                    if a * (1 - c) > eta * (a + c - a * c) or a * (1 - b) > eta * (a + b - a * b):
                        continue
                    e = a + (1 - a) * b * c
                    if b * c > 2 * eta * e:
                        continue
                    n_ok += 1
                    worst = max(worst, e / eta ** 3)
        ok = worst <= 64
        if not ok:
            fail('part 2: per-date bound fails at eta = %s' % eta)
        print('  grid check at eta = %-5s: %6d admissible (a, b, c); largest leaving probability / eta^3 = %s '
              '(at most 64: %s)' % (eta, n_ok, worst, ok))


# ---------------------------------------------------------------------------------------------------------
# Part 3: the example on falling tolerances.

def part3():
    print('Part 3: the example on tolerances that fall with the run index')
    for eta in (Fr(1, 10), Fr(1, 100), Fr(1, 1000)):
        # honest payoff of A from s: rows with one Q cross to t (payoff 1/2 there), two Q's pay A the payoff 1
        p_two, p_one = eta * eta, 2 * eta * (1 - eta)
        v = (p_two * 1 + p_one * Fr(1, 2)) / (p_two + p_one)
        ok = v == Fr(1, 2) + eta / (2 * (2 - eta))
        if not ok:
            fail('part 3: honest payoff formula at eta = %s' % eta)
        print('  constant eta = %-6s: honest payoff of A = %s (formula holds: %s); deviation Q at both states: 1'
              % (eta, v, ok))
    eta_star = Fr(1, 100)
    prod_, sum_, ok = Fr(1), Fr(0), True
    for m in range(1, 201):
        e = eta_star / (2 * (m - 1) + 1) ** 2
        prod_ *= 1 - e
        sum_ += e
        if 1 - prod_ / 2 > Fr(1, 2) + sum_ / 2:
            ok = False
    if not ok:
        fail('part 3: product bound')
    print('  eta_* = 1/100: 1 - prod/2 <= 1/2 + sum/2 for m = 1..200: %s; at m = 200 the gain over 1/2 is %.6f'
          % (ok, float(Fr(1, 2) - prod_ / 2)))


def main():
    part1()
    part2()
    part3()
    if FAILURES:
        print('FAILURES: %d' % len(FAILURES))
        for f in FAILURES[:10]:
            print('  ' + f)
        sys.exit(1)
    print('all checks hold')


if __name__ == '__main__':
    main()
