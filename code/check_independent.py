#!/usr/bin/env python3
"""A second, separately written check of Sections 3, 4 and 5.

Written from the original text (Theorems 2, 3 and 4(2)); it shares no
code with check_constructions.py. Standard library only, exact Fractions except
the clearly marked floating-point convergence table of the splitting in part B.

A. Section 3 (Theorem 2) mirror schedules: builds the joint law
   P(state, tA, tB) as an explicit dictionary, then runs the *set-valued*
   ICR deletion for two actions (conjectures chosen pointwise in
   (state, rival type) among the rival's surviving actions; no use of
   monotonicity), and separately the least-equilibrium iteration
   "smallest best response from all-low" with conditional (normalised)
   expectations. Also records the stage at which each label adopts.
B. Section 5 (Theorem 4, part 2) three-state rational checkpoints:
   closed-form flows of the two linear source steps, the eigenvector
   of the simultaneous step, the target y-values recomputed from the
   payoff table, the zero full-cap gap, and the Strang-splitting
   convergence order of the matching approximation.
C. Section 4 (Theorem 3) IPCR example: survival of the middle action at
   rational x via exact polynomial integration, strict deletion after
   equal-bin recoding, and a brute-force check that equal bins are
   optimal for K = 2, 3 among grid partitions.
"""
from fractions import Fraction as Fr
import math
import itertools


# ---------------------------------------------------------------- A
def mirror_game(L):
    e = Fr(2, 3) ** L
    eta = 2 * e
    d = Fr(3, 4) ** L
    dates = list(range(L + 2))          # high dates 0..L+1
    LOW = 'low'
    labels = dates + [LOW]
    # leader/follower marginal laws, written from the text
    F = {l: Fr(2, 3) ** (L - l) for l in range(L + 1)}
    T = {l: Fr(3, 4) ** l for l in range(L + 1)}
    leader = {0: F[0]}
    for l in range(1, L + 1):
        leader[l] = F[l] - F[l - 1]
    follower = {0: Fr(0)}
    for l in range(1, L + 1):
        follower[l] = T[l - 1] - T[l]
    follower[L + 1] = T[L]               # releases d at L+1
    good = {l: e / (L + 2) for l in dates}
    good[0] += e                         # date-0 mass e, plus e spread
    good[LOW] = 1 - eta
    dormant = {LOW: Fr(1)}
    closing = {L + 1: d, LOW: 1 - d}
    # state: prior, law of A, law of B, gain of A (vs B=0, B=1), gain of B
    states = {
        'X': (Fr(1, 5), leader, follower, (-1, 0), (0, 2)),
        'Y': (Fr(1, 5), follower, leader, (0, 2), (-1, 0)),
        'G': (Fr(1, 5), good, good, (1, 1), (1, 1)),
        'D': (Fr(1, 5), dormant, dormant, (-2, -2), (-2, -2)),
        'ZA': (Fr(1, 10), closing, dormant, (Fr(-1, 2), Fr(-1, 2)), (-1, -1)),
        'ZB': (Fr(1, 10), dormant, closing, (-1, -1), (Fr(-1, 2), Fr(-1, 2))),
    }
    joint = {}
    for s, (p, la, lb, ga, gb) in states.items():
        assert sum(la.values()) == 1 and sum(lb.values()) == 1
        assert all(v >= 0 for v in list(la.values()) + list(lb.values()))
        for ta, pa in la.items():
            for tb, pb in lb.items():
                if pa * pb:
                    joint[(s, ta, tb)] = joint.get((s, ta, tb), 0) + p * pa * pb
    assert sum(joint.values()) == 1
    gains = {s: (v[3], v[4]) for s, v in states.items()}
    return labels, joint, gains, e, d


def cond_extreme_gain(i, t, joint, gains, rival_sets, pick):
    """E[gain of action 1 | own type t] with rival action chosen pointwise
    in (state, rival type) from rival_sets by pick (max or min)."""
    num = Fr(0)
    den = Fr(0)
    for (s, ta, tb), p in joint.items():
        own, riv = (ta, tb) if i == 0 else (tb, ta)
        if own != t:
            continue
        den += p
        num += p * pick(Fr(gains[s][i][a]) for a in rival_sets[riv])
    assert den > 0, (i, t)
    return num / den


def icr_sets(labels, joint, gains):
    S = [{t: {0, 1} for t in labels} for _ in range(2)]
    stages = 0
    while True:
        new = []
        for i in range(2):
            Si = {}
            for t in labels:
                hi = cond_extreme_gain(i, t, joint, gains, S[1 - i], max)
                lo = cond_extreme_gain(i, t, joint, gains, S[1 - i], min)
                keep = set()
                if hi >= 0:      # action 1 optimal under some conjecture
                    keep.add(1)
                if lo <= 0:      # action 0 optimal under some conjecture
                    keep.add(0)
                Si[t] = keep & S[i][t]
            new.append(Si)
        stages += 1
        if new == S:
            return S, stages
        S = new


def least_equilibrium(labels, joint, gains):
    act = [{t: 0 for t in labels} for _ in range(2)]
    first = [{} for _ in range(2)]
    r = 0
    while True:
        r += 1
        new = []
        for i in range(2):
            ai = {}
            for t in labels:
                g = cond_extreme_gain(i, t, joint, gains,
                                      {u: {act[1 - i][u]} for u in labels}, max)
                ai[t] = 1 if g > 0 else 0          # smallest best response
                if ai[t] and t not in first[i]:
                    first[i][t] = r
            new.append(ai)
        if new == act:
            return act, first
        act = new


def part_A():
    out = []
    for L in range(2, 11):
        labels, joint, gains, e, d = mirror_game(L)
        S, stages = icr_sets(labels, joint, gains)
        act, first = least_equilibrium(labels, joint, gains)
        for i in range(2):
            for t in labels:
                want = 0 if t == 'low' else 1
                assert S[i][t] == {want}, (L, i, t, S[i][t])
                assert act[i][t] == want
        # planned date l is an upper bound: label l adopts by stage l+1
        # (the iteration may be faster than the plan; the text allows this)
        assert all(first[i][l] <= l + 1 for i in range(2) for l in range(L + 2))
        assert first[0] == first[1]
        early = [l for l in range(L + 2) if first[0][l] < l + 1]
        pG = sum(p for (s, ta, tb), p in joint.items() if s == 'G' and ta != 'low')
        assert pG / Fr(1, 5) == 2 * e
        pZ = sum(p for (s, ta, tb), p in joint.items() if s == 'ZA' and ta != 'low')
        assert pZ / Fr(1, 10) == d
        out.append((L, len(labels), stages, early))
    return out


# ---------------------------------------------------------------- B
def part_B():
    s = Fr(1, 10000)
    a = {1: 3 * s / 4, 2: 3 * s / 32}
    b = {1: Fr(7, 2), 2: Fr(127, 128)}
    dd = {1: Fr(7, 8), 2: Fr(127, 128)}
    g = {1: s / (32 * b[2]), 2: s / (4 * b[1])}
    # caps on reserve credit to U = X1*Y2 and V = X2*Y1 (Y2 = a1 + b1 y2)
    ubar, vbar = b[1] * g[2], b[2] * g[1]
    assert (ubar, vbar) == (s / 4, s / 32)
    # transfer caps v_i: actor 1 has v1 <= b2/d2, actor 2 has v2 <= b1/d1
    assert b[2] / dd[2] == 1 and b[1] / dd[1] == 4
    U0, V0 = a[1] + ubar, a[2] + vbar
    assert (U0 / s, V0 / s) == (1, Fr(1, 8))

    # closed-form flows: actor 1 step  U'=-U, V'=U   (v1 = 1)
    #                    actor 2 step  V'=-V, U'=4V  (v2 = 4)
    def step1(UV, r):      # r = exp(-t)
        U, V = UV
        return (U * r, V + U * (1 - r))

    def step2(UV, r):
        U, V = UV
        return (U + 4 * V * (1 - r), V * r)

    p1 = step1((U0, V0), Fr(3, 4))                      # t = log(4/3)
    assert p1 == (3 * s / 4, 3 * s / 8)
    # simultaneous step: matrix M = [[-1,4],[1,-1]] has eigenvalue 1 on (2,1)
    M = ((-1, 4), (1, -1))
    vec = (2, 1)
    assert tuple(M[r][0] * vec[0] + M[r][1] * vec[1] for r in range(2)) == vec
    assert p1[0] == 2 * p1[1]
    p2 = (8 * p1[0], 8 * p1[1])                         # exp(log 8) = 8
    p3 = step1(p2, Fr(1, 12))                           # t = log 12
    assert p3 == (s / 2, 17 * s / 2)
    # source totals: actor 1: log(4/3)+log 8+log 12 = log 128; actor 2: log 8
    assert Fr(4, 3) * 8 * 12 == 128
    X1, X2 = 1 - dd[2] * 1, 1 - dd[1] * 1                # x_i = 1
    assert (X1, X2) == (Fr(1, 128), Fr(1, 8))
    Y2, Y1 = p3[0] / X1, p3[1] / X2
    assert (Y2 / s, Y1 / s) == (64, 68)
    y2 = (Y2 - a[1]) / b[1]
    y1 = (Y1 - a[2]) / b[2]
    assert 0 < y1 < 1 and 0 < y2 < 1
    # full-cap gap: log(I+J) + S*phi(q0) - log(Uf+Vf), S = log 8,
    # Q_I = log(Y2/I) = log 64, q0 = 2, phi(2) = 3*2/(4+2) = 1
    I, J = U0, V0
    assert Y2 / I == 64 and 8 ** 2 == 64
    assert Fr(3 * 2, 4 + 2) == 1
    assert (I + J) * 8 == p3[0] + p3[1]                 # gap exactly zero
    # I/J >= 6 and phi' <= 3/4 claim at full caps
    assert I / J == 8 and Fr(12, 16) == Fr(3, 4)

    # Strang splitting of the simultaneous segment (floating point table)
    def flow(UV, A, t):
        U, V = UV
        r = math.exp(-t)
        return (U * r, V + U * (1 - r)) if A == 1 else (U + 4 * V * (1 - r), V * r)
    tot = math.log(8)
    errs = []
    for N in (1, 2, 4, 8, 16, 32, 64, 128):
        UV = (0.75, 0.375)
        h = tot / N
        for _ in range(N):
            UV = flow(UV, 1, h / 2)
            UV = flow(UV, 2, h)
            UV = flow(UV, 1, h / 2)
        err = max(abs(UV[0] - 6.0), abs(UV[1] - 3.0))
        errs.append((N, err, err * N * N))
    # order two: err*N^2 settles to a constant
    ratios = [errs[k][1] / errs[k + 1][1] for k in range(3, len(errs) - 1)]
    assert all(3.8 < r < 4.1 for r in ratios) and ratios[-1] > 3.99, ratios
    return y1, y2, errs


# ---------------------------------------------------------------- C
def pint(poly, lo, hi):
    return sum(Fr(c) / (k + 1) * (hi ** (k + 1) - lo ** (k + 1)) for k, c in enumerate(poly))


def pmul(p, q):
    r = [Fr(0)] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            r[i + j] += x * y
    return r


def part_C():
    # raw x-densities and y-densities of the four states
    for x in (Fr(0), Fr(1, 7), Fr(1, 3), Fr(1, 2), Fr(5, 6), Fr(1)):
        px = {'+': 1 - x, '-': x, 'C1': (1 - x) * (1 - x * x), 'C2': x * (1 - x) ** 2}
        # conjecture b = 1{y > x}: E d1 raw and E d2 raw
        Ed1 = px['+'] * pint([0, 2], x, Fr(1)) - px['C1']
        Ed2 = px['-'] * pint([2, -2], x, Fr(1)) - px['C2']
        assert Ed1 == 0 and Ed2 == 0
        # max over b(y) of raw E[d1-d2] = 0
        best = pint(pmul([2], [-x, 1]), x, Fr(1)) - (px['C1'] - px['C2'])
        assert best == 0
    # prior
    N = 1 + pint([1, -1, -1, 1], 0, 1) + pint([0, 1, -2, 1], 0, 1)
    assert N == Fr(3, 2)

    # equal bins: raw numerator strictly negative at sample interior x
    def raw_after(cuts, x):
        tot = Fr(0)
        for lo, hi in zip(cuts, cuts[1:]):
            w, m = hi - lo, (lo + hi) / 2
            tot += 2 * w * max(Fr(0), m - x)
        return tot - (1 - x) ** 2

    def avg_loss(cuts):
        # E Var(Y | bin) under uniform reference, divided by N
        return sum((hi - lo) ** 3 / 12 for lo, hi in zip(cuts, cuts[1:])) / N

    for K in (1, 2, 3, 4, 8):
        cuts = [Fr(j, K) for j in range(K + 1)]
        for x in [Fr(j, 7 * K) for j in range(1, 7 * K)]:
            if x in cuts:      # bin endpoints: Jensen not strict (paper allows)
                assert raw_after(cuts, x) <= 0
            else:
                assert raw_after(cuts, x) < 0
        # at interior cut points the bound is attained with equality
        assert all(raw_after(cuts, c) == 0 for c in cuts[1:-1])
        assert avg_loss(cuts) == Fr(1, 18 * K * K)
        # direct average of -raw over x in [0,1], exact piecewise integration
        brk = sorted(set(cuts + [(lo + hi) / 2 for lo, hi in zip(cuts, cuts[1:])]))
        total = Fr(0)
        for lo, hi in zip(brk, brk[1:]):
            mid = (lo + hi) / 2
            # on (lo,hi) raw is a polynomial in x: active bins are those with m > x
            act = [(c1 - c0, (c0 + c1) / 2) for c0, c1 in zip(cuts, cuts[1:]) if (c0 + c1) / 2 > mid]
            lin = [sum(2 * w * m for w, m in act), -sum(2 * w for w, m in act)]
            poly = [lin[0] - 1, lin[1] + 2, Fr(-1)]
            total += pint(poly, lo, hi)
        assert -total / N == Fr(1, 18 * K * K)
    # grid search: no partition into K intervals beats equal bins (K=2,3)
    G = 60
    for K in (2, 3):
        best = min(avg_loss([Fr(0)] + [Fr(c, G) for c in cc] + [Fr(1)])
                   for cc in itertools.combinations(range(1, G), K - 1))
        assert best == Fr(1, 18 * K * K)
    return N


if __name__ == '__main__':
    A = part_A()
    print('A  mirror schedules L=2..10: set-valued ICR and least equilibrium give the target;')
    print('   (L, labels per player, ICR stages to fixed point, labels adopting before their planned date):')
    for row in A:
        print('  ', row)
    y1, y2, errs = part_B()
    print('B  three-state targets y1, y2 =', y1, y2, '; full-cap gap exactly zero')
    print('   Strang cells N, max error, error*N^2:')
    for N, err, sc in errs:
        print('   %4d  %.3e  %.4f' % (N, err, sc))
    print('C  IPCR: N =', part_C(), '; equal bins give 1/(18K^2) and are grid-optimal for K=2,3')
