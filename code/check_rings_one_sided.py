#!/usr/bin/env python3
"""Directed predecessor rings with one-sided effects: the compaction of Theorem 5.

Two states: F, in which every player strictly gains from adoption at every
predecessor action, and A, in which every player strictly loses.  Player i's gain is
  F:  alpha_i + beta_i * s_(i-1)          A:  -(gamma_i - delta_i * s_(i-1)).
Case (b1): constant adverse costs (all delta_i = 0).  Case (b2): constant favorable
gains (all beta_i = 0).  Case (a): an acyclic chain (player 0 has no predecessor).

For each instance the program builds a random experiment with many labels per player
(drawn independently given the state) and computes its exact least-equilibrium
outcome from all-low; the serialized stage-by-stage chart is the starting chart.
It then applies the construction of the proof: in case (b1) the timing measure of
each player's favorable-state mass is reduced, one player at a time, to at most three
atoms by Caratheodory's theorem for cones in R^3 (preserving its mass, its own credit
and its successor's credit), and the adverse-state mass is spread over these atoms in
proportion to credit; case (b2) is the same with the adverse-state mass and costs; in
case (a) each player moves once, in topological order.  The new experiment is built
and its least equilibrium is computed from all-low.  Checks (exact rational
arithmetic): every new high label is strictly profitable against its prefix, the
least equilibrium equals the target, and each player has at most three high labels
and one low label (one high label in case (a)).

General rings with both effects (the Claim of Section 6) are not tested.
Standard library only.
"""
from fractions import Fraction as Fr
import math
import random

GRID = 10 ** 12


def make_game(n, seed, case):
    rnd = random.Random(seed)
    al = [Fr(rnd.randint(2, 6), 10) for _ in range(n)]
    be = [Fr(rnd.randint(1, 9), 10) for _ in range(n)]
    ga = [Fr(rnd.randint(8, 14), 10) for _ in range(n)]
    de = [Fr(rnd.randint(5, 9), 10) for _ in range(n)]
    if case == 'b1':
        de = [Fr(0)] * n
    if case == 'b2':
        be = [Fr(0)] * n
    pred = [(i - 1) % n for i in range(n)]
    if case == 'a':
        pred[0] = None
    return dict(n=n, pF=Fr(rnd.randint(3, 7), 10), al=al, be=be, ga=ga, de=de, pred=pred)


def gain_F(G, i, xp):
    """favorable gain per unit F-mass, prior odds absorbed (divided by pA)"""
    return G['pF'] / (1 - G['pF']) * (G['al'][i] + G['be'][i] * xp)


def cost_A(G, i, yp):
    return G['ga'][i] - G['de'][i] * yp


def pred_masses(G, i, x, y):
    p = G['pred'][i]
    return (Fr(0), Fr(0)) if p is None else (x[p], y[p])


def least_equilibrium(G, labels):
    n, pF = G['n'], G['pF']
    pA = 1 - pF
    act = [[False] * len(labels[i]) for i in range(n)]
    first = [[None] * len(labels[i]) for i in range(n)]
    stages = 0
    while True:
        stages += 1
        xs = [sum(m[0] for m, z in zip(labels[i], act[i]) if z) for i in range(n)]
        ys = [sum(m[1] for m, z in zip(labels[i], act[i]) if z) for i in range(n)]
        new = []
        for i in range(n):
            xp, yp = pred_masses(G, i, xs, ys)
            row = []
            for t, (mF, mA) in enumerate(labels[i]):
                gn = pF * mF * (G['al'][i] + G['be'][i] * xp) - pA * mA * (G['ga'][i] - G['de'][i] * yp)
                row.append(gn > 0)
                if gn > 0 and first[i][t] is None:
                    first[i][t] = stages
            new.append(row)
        if new == act:
            return xs, ys, stages, first
        act = new


def long_experiment(G, seed, K):
    rnd = random.Random(seed)
    n = G['n']
    x, y = [Fr(0)] * n, [Fr(0)] * n
    labels = [[] for _ in range(n)]
    for k in range(K):
        for i in range(n):
            dx = Fr(rnd.randint(5, 25), 1000)
            if x[i] + dx > Fr(19, 20):
                continue
            xp, yp = pred_masses(G, i, x, y)
            rho = Fr(rnd.randint(995, 999), 1000)
            dy = rho * gain_F(G, i, xp) * dx / cost_A(G, i, yp)
            dy = max(Fr(0), min(Fr(math.floor(dy * GRID), GRID), Fr(49, 50) - y[i]))
            labels[i].append((dx, dy))
            x[i] += dx
            y[i] += dy
    for i in range(n):
        labels[i].append((1 - x[i], 1 - y[i]))
    xs, ys, stages, first = least_equilibrium(G, labels)
    chart = []
    for st in range(1, stages + 1):
        for i in range(n):
            dx = sum(m[0] for m, f in zip(labels[i], first[i]) if f == st)
            dy = sum(m[1] for m, f in zip(labels[i], first[i]) if f == st)
            if dx + dy > 0:
                chart.append((i, dx, dy))
    return labels, chart, xs, ys


def check_chart(G, chart, xbar, ybar):
    n = G['n']
    x, y = [Fr(0)] * n, [Fr(0)] * n
    for (i, dx, dy) in chart:
        xp, yp = pred_masses(G, i, x, y)
        assert dx >= 0 and dy >= 0 and dx + dy > 0
        assert gain_F(G, i, xp) * dx - cost_A(G, i, yp) * dy > 0
        x[i] += dx
        y[i] += dy
    assert x == list(xbar) and y == list(ybar)
    labels = [[] for _ in range(n)]
    for (i, dx, dy) in chart:
        labels[i].append((dx, dy))
    for i in range(n):
        if xbar[i] < 1 or ybar[i] < 1:
            labels[i].append((1 - xbar[i], 1 - ybar[i]))
    xs, ys, stages, first = least_equilibrium(G, labels)
    assert xs == list(xbar) and ys == list(ybar)
    return labels


def null_vector(cols):
    """nonzero z with sum_k z_k cols[k] = 0 for 4 columns in Q^3 (exact)"""
    m = len(cols)
    A = [[cols[k][r] for k in range(m)] for r in range(3)]
    piv_cols, row = [], 0
    for c in range(m):
        p = next((r for r in range(row, 3) if A[r][c] != 0), None)
        if p is None:
            continue
        A[row], A[p] = A[p], A[row]
        A[row] = [v / A[row][c] for v in A[row]]
        for r in range(3):
            if r != row and A[r][c] != 0:
                f = A[r][c]
                A[r] = [u - f * w for u, w in zip(A[r], A[row])]
        piv_cols.append(c)
        row += 1
        if row == 3:
            break
    free = next(c for c in range(m) if c not in piv_cols)
    z = [Fr(0)] * m
    z[free] = Fr(1)
    for r, c in enumerate(piv_cols):
        z[c] = -A[r][free]
    return z


def caratheodory(masses, vecs):
    """reduce a nonnegative combination sum masses[k] vecs[k] (vecs in Q^3) to at most
    three positive coefficients, keeping the sum; returns the new masses."""
    m = list(masses)
    while True:
        act = [k for k in range(len(m)) if m[k] > 0]
        if len(act) <= 3:
            return m
        sub = act[:4]
        z = null_vector([vecs[k] for k in sub])
        if not any(v > 0 for v in z):
            z = [-v for v in z]
        theta = min(m[k] / zk for k, zk in zip(sub, z) if zk > 0)
        for k, zk in zip(sub, z):
            m[k] -= theta * zk
        assert all(m[k] >= 0 for k in sub)
        m[min((k for k, zk in zip(sub, z) if zk > 0 and m[k] == 0))] = Fr(0)


def compact(G, chart, xbar, ybar, case):
    n = G['n']
    T = len(chart)
    owner = [c[0] for c in chart]
    coord = 1 if case == 'b2' else 0          # the timing measure that matters
    mass = [c[1 + coord] for c in chart]       # current atom masses (by time slot)
    for i in range(n):
        slots = [t for t in range(T) if owner[t] == i and mass[t] > 0]
        if len(slots) <= 3:
            continue
        p = (i - 1) % n
        q = (i + 1) % n
        before_p = lambda t: sum(mass[u] for u in range(t) if owner[u] == p)
        after_q = lambda t: sum(mass[u] for u in range(t + 1, T) if owner[u] == q)
        vecs = [(Fr(1), before_p(t), after_q(t)) for t in slots]
        new = caratheodory([mass[t] for t in slots], vecs)
        for t, v in zip(slots, new):
            mass[t] = v
    # spread the other coordinate in proportion to credit (b1) or cost (b2)
    x, y = [Fr(0)] * n, [Fr(0)] * n
    weights = {}
    for t in range(T):
        i = owner[t]
        if mass[t] == 0:
            continue
        p = G['pred'][i]
        if case == 'b1':
            weights[t] = gain_F(G, i, x[p]) * mass[t]          # credit of this atom
            x[i] += mass[t]
        else:
            weights[t] = cost_A(G, i, y[p]) * mass[t]          # cost of this atom
            y[i] += mass[t]
    new_chart = []
    tot = [sum(w for t, w in weights.items() if owner[t] == i) for i in range(n)]
    for t in range(T):
        if t not in weights:
            continue
        i = owner[t]
        other = (ybar if case == 'b1' else xbar)[i] * weights[t] / tot[i]
        new_chart.append((i, mass[t], other) if case == 'b1' else (i, other, mass[t]))
    if case == 'b2':          # a player with no adverse mass moves once, at the start
        for i in range(n):
            if tot[i] == 0 and xbar[i] > 0:
                new_chart.insert(0, (i, xbar[i], Fr(0)))
    return new_chart


def run(label, n, seed, case, K):
    G = make_game(n, seed, case)
    labels0, chart, xbar, ybar = long_experiment(G, seed + 100, K)
    check_chart(G, chart, xbar, ybar)
    if case == 'a':
        order = [0] + [i for i in range(1, n)]          # topological order of the chain
        new = [(i, xbar[i], ybar[i]) for i in order if xbar[i] + ybar[i] > 0]
    else:
        new = compact(G, chart, xbar, ybar, case)
    labels = check_chart(G, new, xbar, ybar)
    high = [sum(1 for (i, _, _) in new if i == p) for p in range(n)]
    assert max(high) <= (1 if case == 'a' else 3)
    batches = [sum(1 for (i, _, _) in chart if i == p) for p in range(n)]
    print('%s: n=%d, labels per player %s, serialized batches per player %s'
          % (label, n, [len(l) for l in labels0], batches))
    print('      -> high labels per player %s (+1 low each); strict; least equilibrium = target exactly'
          % high)


if __name__ == '__main__':
    for n, seed in ((3, 1), (4, 2), (5, 3), (6, 4)):
        run('(b1) constant adverse costs ', n, seed, 'b1', 20)
    for n, seed in ((3, 5), (4, 6), (5, 7), (6, 8)):
        run('(b2) constant favorable gains', n, seed, 'b2', 20)
    for n, seed in ((3, 9), (5, 10)):
        run('(a) acyclic chain           ', n, seed, 'a', 12)
    print('PASS: one-sided rings compacted to at most three high labels per player, acyclic chains to one')
