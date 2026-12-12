#!/usr/bin/env python3
"""The three-state game of Theorem 4(2): exact constants and finite designs.

Part 1 (exact): the rational target, the reserve caps, the reference chart
  (1, 1/8) -> (3/4, 3/8) -> (6, 3) -> (1/2, 17/2) in units of s, the eigenvector of
  the simultaneous step, the zero full-cap gap, and the algebraic identities used
  in the lower-bound proof:
      phi(q0) + phi'(q0)(q - q0) - phi(q) = 12 (q - q0)^2 / ((4 + q)(4 + q0)^2),
      phi(q) - (v - 1) q / (v + q)        = q (1 + q)(4 - v) / ((4 + q)(v + q)),
  checked as rational-function identities at many rational points, and the
  explicit constants kappa, c_D, c_T of the proof.
Part 2 (exact): finite conditionally independent designs built from the
  palindromic chart with N cells (rational cell ends: X_2 falls in N equal steps
  from 1 to 1/8, X_1 = (3/4) X_2 at cell ends, the half steps of actor 1 end at
  arithmetic midpoints), every high label using the fraction 1 - 1/(1000 N^2) of its
  funding.  The least equilibrium is computed from all-low by iterating the smallest
  best response; the program checks that every high label adopts, no low label
  adopts, x_1 = x_2 = 1 and full adoption in G, and prints the total variation
  error and the label counts.  The rate TV = O(N^-2) with N + O(1) labels is
  printed, not proved, by the program.

The lower bound Omega(eps^(-1/2)) itself is proved in the text and is not tested.
Standard library only; all checks in exact rational arithmetic.
"""
from fractions import Fraction as Fr
import random

s = Fr(1, 10000)
a = {1: 3 * s / 4, 2: 3 * s / 32}
b = {1: Fr(7, 2), 2: Fr(127, 128)}
d = {1: Fr(7, 8), 2: Fr(127, 128)}
g = {1: s / (32 * b[2]), 2: s / (4 * b[1])}
Y1_T, Y2_T = 68 * s, 64 * s
y_star = {1: (Y1_T - a[2]) / b[2], 2: (Y2_T - a[1]) / b[1]}


def phi(q):
    return 3 * q / (4 + q)


def dphi(q):
    return Fr(12) / (4 + q) ** 2


def part1():
    assert y_star == {1: Fr(2173, 317500), 2: Fr(253, 140000)}
    assert 0 < y_star[1] < 1 and 0 < y_star[2] < 1
    ubar, vbar = b[1] * g[2], b[2] * g[1]          # reserve caps on U and V
    assert (ubar, vbar) == (s / 4, s / 32)
    assert b[2] / d[2] == 1 and b[1] / d[1] == 4    # transfer caps v1 <= 1, v2 <= 4
    I, J = a[1] + ubar, a[2] + vbar
    assert (I, J) == (s, s / 8)
    # reference chart in units of s
    U, V = Fr(1), Fr(1, 8)
    r = Fr(3, 4)                                     # actor-1 step of source length log(4/3)
    U, V = U * r, V + U * (1 - r)
    assert (U, V) == (Fr(3, 4), Fr(3, 8)) and U == 2 * V
    M = ((-1, 4), (1, -1))                           # simultaneous step at maximal rates
    assert (M[0][0] * 2 + M[0][1] * 1, M[1][0] * 2 + M[1][1] * 1) == (2, 1)   # eigenvalue 1
    U, V = 8 * U, 8 * V                              # source length log 8 in both clocks
    assert (U, V) == (6, 3)
    r = Fr(1, 12)                                    # actor-1 step of source length log 12
    U, V = U * r, V + U * (1 - r)
    assert (U, V) == (Fr(1, 2), Fr(17, 2))
    assert Fr(4, 3) * 8 * 12 == 128                  # actor-1 source total log 128
    X1f, X2f = 1 - d[2], 1 - d[1]
    assert (X1f, X2f) == (Fr(1, 128), Fr(1, 8))
    assert (U * s / X1f, V * s / X2f) == (Y2_T, Y1_T)
    # full-cap gap: log(I+J) + S phi(q0) - log(Uf+Vf) with S = log 8, q0 = log 64 / log 8 = 2
    assert Y2_T / I == 64 == 8 ** 2 and phi(Fr(2)) == 1
    assert (I + J) * 8 == (U + V) * s                # log(I+J) + log 8 - log(Uf+Vf) = 0
    # monotonicity of the gap in log I on the reserve rectangle: I/(I+J) - phi' > 0
    assert Fr(6, 7) > Fr(3, 4) == dphi(Fr(0))
    # identities
    rnd = random.Random(1)
    for _ in range(300):
        q = Fr(rnd.randint(0, 10 ** 6), rnd.randint(1, 10 ** 4))
        q0 = Fr(rnd.randint(1, 10 ** 6), rnd.randint(1, 10 ** 4))
        v = Fr(rnd.randint(0, 4 * 10 ** 4), 10 ** 4)
        assert phi(q0) + dphi(q0) * (q - q0) - phi(q) == 12 * (q - q0) ** 2 / ((4 + q) * (4 + q0) ** 2)
        if v + q > 0:
            assert phi(q) - (v - 1) * q / (v + q) == q * (1 + q) * (4 - v) / ((4 + q) * (v + q))
    # explicit constants of the proof (q0 in [19/10, 11/5], q >= q0/2 >= 19/20)
    qlo = Fr(19, 20)
    c_D = min(qlo * (1 + qlo) / (4 + qlo) ** 2, 3 * qlo / (4 * (4 + qlo)))
    c_T = 12 * (Fr(19, 20)) ** 2 / ((4 + Fr(11, 10)) * (4 + Fr(11, 5)) ** 2)
    kappa = 4 * (Fr(1, 8) * a[2]) / (65 * s)
    qmax = 4 * (69 * s) / ((Fr(1, 128)) * a[1])
    assert kappa == Fr(3, 4160) and qmax == Fr(47104)
    return c_D, c_T, kappa, qmax


class Design:
    """labels[i] = list of (mass in own favorable state, mass in costly state, mass in G)"""

    def __init__(self, delta):
        self.delta = delta
        self.labels = {1: [], 2: []}
        self.x = {1: Fr(0), 2: Fr(0)}
        self.y = {1: Fr(0), 2: Fr(0)}
        self.h = {1: Fr(0), 2: Fr(0)}
        self.last = None

    def X(self, i):              # cost of the other player j in state F_i: 1 - d_j x_i
        return 1 - d[3 - i] * self.x[i]

    def Y(self, i):              # gain of the other player j in F_j: a_j + b_j y_i
        return a[3 - i] + b[3 - i] * self.y[i]

    def add(self, i, fx, cy, gh, merge=True):
        if merge and self.last == i and self.labels[i][-1][2] == 0 and gh == 0:
            f0, c0, h0 = self.labels[i][-1]
            self.labels[i][-1] = (f0 + fx, c0 + cy, h0)
        else:
            self.labels[i].append((fx, cy, gh))
        self.last = i
        self.x[i] += fx
        self.y[i] += cy
        self.h[i] += gh

    def reserve(self, i):
        j = 3 - i
        self.add(i, Fr(0), (1 - self.delta) * g[i] / self.X(j), Fr(1), merge=False)

    def step(self, i, X_new):
        j = 3 - i
        fx = (self.X(i) - X_new) / d[j]
        assert fx > 0
        self.add(i, fx, (1 - self.delta) * self.Y(j) * fx / self.X(j), Fr(0))


def build(N):
    D = Design(Fr(1, 1000 * N * N))
    D.reserve(1)
    D.reserve(2)
    D.step(1, Fr(3, 4))
    rho = [1 - Fr(7, 8) * Fr(k, N) for k in range(N + 1)]
    for k in range(N):
        D.step(1, Fr(3, 4) * (rho[k] + rho[k + 1]) / 2)
        D.step(2, rho[k + 1])
        D.step(1, Fr(3, 4) * rho[k + 1])
    D.step(1, Fr(1, 128))
    assert D.x == {1: 1, 2: 1} and D.h == {1: 1, 2: 1}
    for i in (1, 2):
        D.labels[i].append((Fr(0), 1 - D.y[i], Fr(0)))      # low label: costly state only
    return D


def least_equilibrium(labels):
    act = {1: [False] * len(labels[1]), 2: [False] * len(labels[2])}
    stages = 0
    while True:
        stages += 1
        ax = {i: sum(l[0] for l, z in zip(labels[i], act[i]) if z) for i in (1, 2)}
        ay = {i: sum(l[1] for l, z in zip(labels[i], act[i]) if z) for i in (1, 2)}
        ah = {i: sum(l[2] for l, z in zip(labels[i], act[i]) if z) for i in (1, 2)}
        new = {}
        for i in (1, 2):
            j = 3 - i
            # equal priors 1/3 omitted; rival's adoption: in F_i it is y_j, in F_j it is x_j
            new[i] = [fx * (a[i] + b[i] * ay[j]) + gh * g[i] - cy * (1 - d[i] * ax[j]) > 0
                      for (fx, cy, gh) in labels[i]]
        if new == act:
            return act, stages, ax, ay, ah
        act = new


def part2():
    rows = []
    for N in (3, 6, 12, 24, 48, 96):
        D = build(N)
        act, stages, ax, ay, ah = least_equilibrium(D.labels)
        assert all(all(act[i][:-1]) and not act[i][-1] for i in (1, 2))
        assert ax == {1: 1, 2: 1} and ah == {1: 1, 2: 1}
        tv = max(abs(ay[1] - y_star[1]), abs(ay[2] - y_star[2]))
        rows.append((N, len(D.labels[1]), len(D.labels[2]), stages, tv))
    return rows


if __name__ == '__main__':
    c_D, c_T, kappa, qmax = part1()
    print('target y1, y2 =', y_star[1], y_star[2], '; caps (s/4, s/32); reference chart ends at (s/2, 17s/2)')
    print('full-cap gap exactly zero; identities for the tangent gap T and for D hold exactly at 300 rational points')
    print('constants: c_D >= %.4f, c_T >= %.4f, kappa = %s, q~ <= %s' % (float(c_D), float(c_T), kappa, qmax))
    print('finite designs (N cells): N, labels of player 1, labels of player 2, stages, TV error, TV*N^2')
    for N, l1, l2, st, tv in part2():
        print('   %3d  %3d  %3d  %4d  %.4e  %.4f' % (N, l1, l2, st, float(tv), float(tv) * N * N))
    print('PASS: every high label adopts, no low label adopts, x1 = x2 = 1 and full adoption in G, exactly')
