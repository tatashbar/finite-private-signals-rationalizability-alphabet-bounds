#!/usr/bin/env python3
"""Two states with a common strictly favorable state: the compiler of Theorem 4(1).

For each of four rational two-player games (state G favorable to both players at
every rival action, state B arbitrary in sign, increasing differences) the program
  1. builds a long strict finite chart with conditionally independent labels and
     computes its exact least-equilibrium outcome (the target);
  2. follows the proof of Theorem 4(1): hardening by eta, the cut point P at which a
     hardened cost first falls to eta/2, the moment problem on the prefix, solved by
     the dual of the proof (pointwise maximization of the score a - lambda.h_a(Q)),
     then one batch for each player after P;
  3. rounds the batch endpoints to rationals, sets the last endpoints of each
     player exactly to the target, and checks in exact rational arithmetic that
     every high label is strictly profitable against its prefix in the original
     game, that the least equilibrium computed from all-low equals the target, and
     that each player has at most 12 labels.

The search for the compact chart (dual minimization and Newton refinement of the
switching points) uses floating point. Every statement printed as a check is then
decided in exact rational arithmetic. Standard library only.
"""
from fractions import Fraction as Fr
import math
import random

GRID = 10 ** 12          # grid for the masses of the long chart
FINE = 10 ** 15          # grid for the endpoints of the compact chart


# ------------------------------------------------------------------ the games
# Player i in {0,1}; rival j = 1 - i.
# Gain from adoption in G:  A[i] + Bs[i]*s_j   (A[i] > 0, Bs[i] >= 0)
# Gain from adoption in B: -C[i] + Ds[i]*s_j   (Ds[i] >= 0; C[i] of any sign)
GAMES = {
    'game 1 (no sign change)': dict(pG=Fr(1, 2), A=(Fr(1, 5), Fr(3, 10)), Bs=(Fr(1, 2), Fr(2, 5)),
                                    C=(Fr(1), Fr(4, 5)), Ds=(Fr(1, 4), Fr(3, 10)), seed=11, K=60),
    'game 2 (B-state cost of player 1 changes sign)': dict(pG=Fr(2, 5), A=(Fr(1, 10), Fr(1, 2)),
                                    Bs=(Fr(3, 2), Fr(1)), C=(Fr(1, 10), Fr(3, 2)),
                                    Ds=(Fr(1), Fr(1, 5)), seed=5, K=60),
    'game 3 (zero slopes Bs[0] = 0, Ds[1] = 0)': dict(pG=Fr(1, 3), A=(Fr(2, 5), Fr(1, 2)),
                                    Bs=(Fr(0), Fr(3, 5)), C=(Fr(3, 5), Fr(9, 10)),
                                    Ds=(Fr(1, 3), Fr(0)), seed=7, K=50),
    'game 4 (B favorable to player 1 from the start)': dict(pG=Fr(1, 2), A=(Fr(1, 5), Fr(1, 5)),
                                    Bs=(Fr(1, 5), Fr(1, 2)), C=(Fr(-1, 10), Fr(3)),
                                    Ds=(Fr(1, 2), Fr(2, 5)), seed=3, K=40),
}


def g_true(G, i, xj):
    """favorable gain per unit G-mass, prior odds absorbed (divided by pB)"""
    return G['pG'] / (1 - G['pG']) * (G['A'][i] + G['Bs'][i] * xj)


def d_true(G, i, yj):
    """cost per unit B-mass"""
    return G['C'][i] - G['Ds'][i] * yj


def incentive(G, i, x, y, dx, dy):
    j = 1 - i
    return g_true(G, i, x[j]) * dx - d_true(G, i, y[j]) * dy


# ------------------------------------------------------------- exact least equilibrium
def least_equilibrium(G, labels):
    """labels[i] = list of (mass in G, mass in B). Independent draws given the state.
    Iterate the smallest best response from all-low; return adoption masses, the
    final profile, the number of stages and the stage at which each label adopts."""
    pG, pB = G['pG'], 1 - G['pG']
    act = [[False] * len(labels[0]), [False] * len(labels[1])]
    first = [[None] * len(labels[0]), [None] * len(labels[1])]
    stages = 0
    while True:
        stages += 1
        xs = [sum(m[0] for m, a in zip(labels[i], act[i]) if a) for i in (0, 1)]
        ys = [sum(m[1] for m, a in zip(labels[i], act[i]) if a) for i in (0, 1)]
        new = []
        for i in (0, 1):
            j = 1 - i
            row = []
            for t, (mG, mB) in enumerate(labels[i]):
                gain = pG * mG * (G['A'][i] + G['Bs'][i] * xs[j]) \
                    + pB * mB * (-G['C'][i] + G['Ds'][i] * ys[j])
                row.append(gain > 0)
                if gain > 0 and first[i][t] is None:
                    first[i][t] = stages
            new.append(row)
        if new == act:
            return xs, ys, act, stages, first
        act = new


def labels_from_chart(chart, xbar, ybar):
    labels = [[], []]
    for (i, dx, dy) in chart:
        labels[i].append((dx, dy))
    for i in (0, 1):
        lowG, lowB = 1 - xbar[i], 1 - ybar[i]
        if lowG > 0 or lowB > 0:
            labels[i].append((lowG, lowB))
    return labels


def check_chart(G, chart, xbar, ybar, strict=True):
    """exact: every batch strictly profitable against its prefix; totals; least eq."""
    x, y = [Fr(0), Fr(0)], [Fr(0), Fr(0)]
    for (i, dx, dy) in chart:
        assert dx >= 0 and dy >= 0 and dx + dy > 0
        inc = incentive(G, i, x, y, dx, dy)
        assert inc > 0 if strict else inc >= 0, (i, dx, dy, inc)
        x[i] += dx
        y[i] += dy
    assert x == list(xbar) and y == list(ybar), (x, y, xbar, ybar)
    # pooled low label: weakly nonpositive gain at the terminal profile
    labels = labels_from_chart(chart, xbar, ybar)
    xs, ys, act, stages, first = least_equilibrium(G, labels)
    assert xs == list(xbar) and ys == list(ybar)
    return labels, stages


# ------------------------------------------------------------- a long experiment
def long_experiment(G, seed, K):
    """K random labels, drawn independently given the state, plus one low label per
    player; the target is its exact least-equilibrium outcome, and the strict chart
    is the serialized least-equilibrium iteration (stage by stage, player 1 first)."""
    rnd = random.Random(seed)
    x, y = [Fr(0), Fr(0)], [Fr(0), Fr(0)]
    labels = [[], []]
    for k in range(K):
        i = k % 2 if rnd.random() < 0.7 else rnd.randrange(2)
        j = 1 - i
        dx = Fr(rnd.randint(5, 25), 1000)
        if x[i] + dx > Fr(19, 20):
            continue
        cost = d_true(G, i, y[j])
        if cost > 0:
            rho = Fr(rnd.randint(990, 999), 1000)
            dy = rho * g_true(G, i, x[j]) * dx / cost
        else:
            dy = Fr(rnd.randint(1, 30), 1000)
        dy = Fr(math.floor(dy * GRID), GRID)
        dy = max(Fr(0), min(dy, Fr(49, 50) - y[i]))
        labels[i].append((dx, dy))
        x[i] += dx
        y[i] += dy
    for i in (0, 1):
        labels[i].append((1 - x[i], 1 - y[i]))
    xs, ys, act, stages, first = least_equilibrium(G, labels)
    chart = []
    for st in range(1, stages + 1):
        for i in (0, 1):
            dx = sum(m[0] for m, f in zip(labels[i], first[i]) if f == st)
            dy = sum(m[1] for m, f in zip(labels[i], first[i]) if f == st)
            if dx + dy > 0:
                chart.append((i, dx, dy))
    return labels, chart, tuple(xs), tuple(ys)


# ------------------------------------------------------- the proof's construction
def hardening(G, chart):
    """eta with incentive >= 2 eta (dx + dy) on every batch, eta < min favorable intercept"""
    x, y = [Fr(0), Fr(0)], [Fr(0), Fr(0)]
    ratios = []
    for (i, dx, dy) in chart:
        ratios.append(incentive(G, i, x, y, dx, dy) / (dx + dy))
        x[i] += dx
        y[i] += dy
    eta = min(ratios) / 2
    eta = min(eta, min(g_true(G, i, 0) for i in (0, 1)) / 2)
    eta = Fr(math.floor(eta * 10 ** 9), 10 ** 9)
    assert eta > 0
    return eta


def compile_params(G, eta):
    """hardened game: g^c = g - eta + delta x, d^c = d + eta - delta y, delta = eta/4"""
    delta = eta / 4
    a = [g_true(G, i, 0) - eta for i in (0, 1)]
    b = [g_true(G, i, 1) - g_true(G, i, 0) + delta for i in (0, 1)]
    c = [d_true(G, i, 0) + eta for i in (0, 1)]
    dp = [d_true(G, i, 0) - d_true(G, i, 1) + delta for i in (0, 1)]
    assert all(v > 0 for v in a + b + dp)
    return a, b, c, dp, delta


def cut_point(G, chart, eta, par):
    """first point of the chart where a hardened cost d^c_i(y_j) <= eta/2.
    Returns (index of split batch, fraction kept, player i) or None."""
    a, b, c, dp, delta = par
    y = [Fr(0), Fr(0)]
    thr = [(c[i] - eta / 2) / dp[i] for i in (0, 1)]     # d^c_i(y_j) <= eta/2  iff  y_j >= thr_i
    for i in (0, 1):
        if y[1 - i] >= thr[i]:
            return (0, Fr(0), i)
    for k, (i, dx, dy) in enumerate(chart):
        j = 1 - i                     # player j = 1 - i receives credit from i's y
        if dy > 0 and y[i] + dy >= thr[j] > y[i]:
            return (k, (thr[j] - y[i]) / dy, j)
        y[i] += dy
    return None


class Moments:
    """the moment problem of the proof in the hardened game (floats)"""

    def __init__(self, par, Pstart, Pend):
        a, b, c, dp, delta = [list(map(float, v)) if isinstance(v, list) else float(v) for v in par]
        self.a, self.b, self.c, self.dp = a, b, c, dp
        self.k = [dp[1] / b[1], dp[0] / b[0]]       # k_i = d'_j / b_j
        (x0, y0), (x1, y1) = Pstart, Pend
        U0 = [a[1] + b[1] * x0[0], a[0] + b[0] * x0[1]]
        V0 = [c[1] - dp[1] * y0[0], c[0] - dp[0] * y0[1]]
        U1 = [a[1] + b[1] * x1[0], a[0] + b[0] * x1[1]]
        V1 = [c[1] - dp[1] * y1[0], c[0] - dp[0] * y1[1]]
        self.Qa = V0[0] * V0[1] / (U0[0] * U0[1])
        self.Qb = V1[0] * V1[1] / (U1[0] * U1[1])
        self.U0, self.V0 = U0, V0
        self.target = [math.log(U1[0] / U0[0]), math.log(U1[1] / U0[1]),
                       -math.log(V1[0] / V0[0]), -math.log(V1[1] / V0[1])]
        self.modes = [(0, 0), (0, 1), (1, 0), (1, 1)]
        self.reward = [1.0, 2.0, 3.0, 4.0]

    def h(self, m, Q):
        i, v = self.modes[m]
        kv = self.k[i] * v
        out = [0.0] * 4
        out[i] = 1 / (Q + kv)
        out[2 + i] = kv / (Q * (Q + kv))
        return out

    def H(self, m, Qhi, Qlo):
        i, v = self.modes[m]
        kv = self.k[i] * v
        out = [0.0] * 4
        out[i] = math.log((Qhi + kv) / (Qlo + kv))
        out[2 + i] = math.log(Qhi / Qlo) - out[i]
        return out

    def score(self, lam, m, Q):
        return self.reward[m] - sum(l * hh for l, hh in zip(lam, self.h(m, Q)))

    def best(self, lam, Q):
        sc = [self.score(lam, m, Q) for m in range(4)]
        return max(range(4), key=lambda m: sc[m])

    def structure(self, lam, n=300):
        la, lb = math.log(self.Qa), math.log(self.Qb)
        grid = [math.exp(la + (lb - la) * t / n) for t in range(n + 1)]
        modes = [self.best(lam, Q) for Q in grid]
        pts = [self.Qa]
        seq = [modes[0]]
        for t in range(n):
            if modes[t + 1] != modes[t]:
                hi, lo = grid[t], grid[t + 1]
                for _ in range(60):
                    mid = math.sqrt(hi * lo)
                    if self.best(lam, mid) == modes[t]:
                        hi = mid
                    else:
                        lo = mid
                pts.append(math.sqrt(hi * lo))
                seq.append(modes[t + 1])
        pts.append(self.Qb)
        return seq, pts

    def moment(self, seq, pts):
        tot = [0.0] * 4
        for m, hi, lo in zip(seq, pts, pts[1:]):
            for r, val in enumerate(self.H(m, hi, lo)):
                tot[r] += val
        return tot

    def phi(self, lam3):
        lam = list(lam3) + [0.0]
        seq, pts = self.structure(lam)
        val = 0.0
        for m, hi, lo in zip(seq, pts, pts[1:]):
            val += self.reward[m] * (hi - lo) - sum(l * hh for l, hh in zip(lam, self.H(m, hi, lo)))
        return val + sum(l * t for l, t in zip(lam, self.target))


def nelder_mead(f, x0, step, iters=250):
    n = len(x0)
    simplex = [list(x0)]
    for k in range(n):
        p = list(x0)
        p[k] += step
        simplex.append(p)
    vals = [f(p) for p in simplex]
    for _ in range(iters):
        order = sorted(range(n + 1), key=lambda t: vals[t])
        simplex = [simplex[t] for t in order]
        vals = [vals[t] for t in order]
        cen = [sum(simplex[t][k] for t in range(n)) / n for k in range(n)]
        refl = [cen[k] + (cen[k] - simplex[-1][k]) for k in range(n)]
        fr = f(refl)
        if fr < vals[0]:
            exp_ = [cen[k] + 2 * (cen[k] - simplex[-1][k]) for k in range(n)]
            fe = f(exp_)
            simplex[-1], vals[-1] = (exp_, fe) if fe < fr else (refl, fr)
        elif fr < vals[-2]:
            simplex[-1], vals[-1] = refl, fr
        else:
            con = [cen[k] + 0.5 * (simplex[-1][k] - cen[k]) for k in range(n)]
            fc = f(con)
            if fc < vals[-1]:
                simplex[-1], vals[-1] = con, fc
            else:
                for t in range(1, n + 1):
                    simplex[t] = [simplex[0][k] + 0.5 * (simplex[t][k] - simplex[0][k]) for k in range(n)]
                    vals[t] = f(simplex[t])
    return simplex[0]


def solve_linear(M, r):
    """least-norm solution of M z = r (M: 3 x n, n >= 3) via normal equations"""
    rows = len(M)
    MMt = [[sum(M[p][t] * M[q][t] for t in range(len(M[0]))) for q in range(rows)] for p in range(rows)]
    # Gaussian elimination on MMt w = r
    A = [row[:] + [r[p]] for p, row in enumerate(MMt)]
    for col in range(rows):
        piv = max(range(col, rows), key=lambda p: abs(A[p][col]))
        A[col], A[piv] = A[piv], A[col]
        if abs(A[col][col]) < 1e-300:
            raise ArithmeticError('singular')
        for p in range(rows):
            if p != col:
                fac = A[p][col] / A[col][col]
                A[p] = [u - fac * w for u, w in zip(A[p], A[col])]
    w = [A[p][rows] / A[p][p] for p in range(rows)]
    return [sum(M[p][t] * w[p] for p in range(rows)) for t in range(len(M[0]))]


def refine(mom, seq, pts):
    """Newton on the log switching points so that the moment equals the target."""
    logs = [math.log(p) for p in pts[1:-1]]
    for _ in range(60):
        cur = [mom.Qa] + [math.exp(v) for v in logs] + [mom.Qb]
        res = [t - m for t, m in zip(mom.target, mom.moment(seq, cur))][:3]
        if max(abs(v) for v in res) < 1e-14:
            break
        J = [[0.0] * len(logs) for _ in range(3)]
        for t in range(len(logs)):
            Q = math.exp(logs[t])
            hp = mom.h(seq[t], Q)        # interval above the switch point
            hm = mom.h(seq[t + 1], Q)    # interval below it
            for r in range(3):
                J[r][t] = (hm[r] - hp[r]) * Q          # d moment / d log Q_switch
        step = solve_linear(J, res)
        logs = [v + s for v, s in zip(logs, step)]
        cur = [mom.Qa] + [math.exp(v) for v in logs] + [mom.Qb]
        if any(hi <= lo for hi, lo in zip(cur, cur[1:])):
            raise ArithmeticError('switch points crossed')
    cur = [mom.Qa] + [math.exp(v) for v in logs] + [mom.Qb]
    res = [t - m for t, m in zip(mom.target, mom.moment(seq, cur))]
    return cur, max(abs(v) for v in res)


def compile_prefix(G, par, Pstart, Pend):
    """returns a list of (player, x-endpoint, y-endpoint) in floats, one per interval"""
    mom = Moments(par, Pstart, Pend)
    lam = nelder_mead(mom.phi, [0.0, 0.0, 0.0], step=max(1.0, mom.Qa))
    lam = nelder_mead(mom.phi, lam, step=0.01 * max(1.0, mom.Qa))
    seq, pts = mom.structure(list(lam) + [0.0], n=3000)
    cur, res = refine(mom, seq, pts)
    a, b, c, dp = mom.a, mom.b, mom.c, mom.dp
    U, V = list(mom.U0), list(mom.V0)
    path = []
    for m, hi, lo in zip(seq, cur, cur[1:]):
        i, v = mom.modes[m]
        j = 1 - i
        dU = mom.H(m, hi, lo)
        U[i] *= math.exp(dU[i])
        V[i] *= math.exp(-dU[2 + i])
        xi = (U[i] - a[j]) / b[j]
        yi = (c[j] - V[i]) / dp[j]
        path.append((i, xi, yi))
    return path, len(seq), res


def to_rational_chart(path, Pend, start):
    """batch endpoints rounded to the grid 1e-15, last endpoint of each player = P exactly;
    consecutive batches of one player merged."""
    (x1, y1) = Pend
    last = {}
    for t, (i, _, _) in enumerate(path):
        last[i] = t
    pos_x, pos_y = list(start[0]), list(start[1])
    chart = []
    for t, (i, xf, yf) in enumerate(path):
        if t == last[i]:
            nx, ny = x1[i], y1[i]
        else:
            nx = Fr(round(xf * FINE), FINE)
            ny = Fr(round(yf * FINE), FINE)
            nx = min(max(nx, pos_x[i]), x1[i])
            ny = min(max(ny, pos_y[i]), y1[i])
        dx, dy = nx - pos_x[i], ny - pos_y[i]
        if dx + dy > 0:
            if chart and chart[-1][0] == i:
                chart[-1] = (i, chart[-1][1] + dx, chart[-1][2] + dy)
            else:
                chart.append((i, dx, dy))
        pos_x[i], pos_y[i] = nx, ny
    return chart


def run_game(name, G):
    labels0, chart, xbar, ybar = long_experiment(G, G['seed'], G['K'])
    check_chart(G, chart, xbar, ybar)
    eta = hardening(G, chart)
    par = compile_params(G, eta)
    cut = cut_point(G, chart, eta, par)
    # prefix end point P (exact) and the remaining original batches after it
    x, y = [Fr(0), Fr(0)], [Fr(0), Fr(0)]
    if cut is None:
        P = (tuple(xbar), tuple(ybar))
        crossing = None
    else:
        kc, frac, crossing = cut
        for (i, dx, dy) in chart[:kc]:
            x[i] += dx
            y[i] += dy
        i, dx, dy = chart[kc]
        x[i] += frac * dx
        y[i] += frac * dy
        P = (tuple(x), tuple(y))
    start = ((Fr(0), Fr(0)), (Fr(0), Fr(0)))
    new = []
    nint, res = 0, 0.0
    if P != start:
        Pf = ([float(v) for v in P[0]], [float(v) for v in P[1]])
        path, nint, res = compile_prefix(G, par, ((0.0, 0.0), (0.0, 0.0)), Pf)
        new = to_rational_chart(path, P, start)
    if crossing is not None:
        i = crossing
        for p in (i, 1 - i):
            dx, dy = xbar[p] - P[0][p], ybar[p] - P[1][p]
            if dx + dy > 0:
                if new and new[-1][0] == p:
                    new[-1] = (p, new[-1][1] + dx, new[-1][2] + dy)
                else:
                    new.append((p, dx, dy))
    labels, stages = check_chart(G, new, xbar, ybar)
    counts = [len(labels[i]) for i in (0, 1)]
    assert max(counts) <= 12
    print(name)
    print('   target (x1, x2; y1, y2) =', ', '.join('%.6f' % float(v) for v in list(xbar) + list(ybar)))
    print('   long experiment: labels per player', [len(l) for l in labels0],
          '; serialized least-equilibrium chart:', len(chart), 'strict batches')
    print('   eta =', eta, '; cut point:', 'none' if crossing is None else
          'hardened cost of player %d reaches eta/2' % (crossing + 1))
    print('   prefix: %d one-mode intervals, moment residual %.1e' % (nint, res))
    print('   compact chart: labels per player', counts,
          '(at most 12 by Theorem 4 part 1); every high label strictly profitable;'
          ' least equilibrium from all-low = target exactly (%d stages)' % stages)


if __name__ == '__main__':
    for name, G in GAMES.items():
        run_game(name, G)
    print('PASS: four rational two-state games compiled to at most 12 labels per player, checked exactly')
