# Code

Five self-contained Python 3 programs. They use only the standard library. Every check that a program reports
is decided in exact rational arithmetic (`fractions.Fraction`); floating point is used only where stated below.
No program reads or writes data files and none uses the network; each only prints. The saved output of each
program is in `outputs/`, under the name of the program.

The statements of the paper are established by its proofs. The programs check finite instances of the
constructions. No program tests a lower bound (Theorem 2, Theorem 3, Theorem 4 part 2), Theorem 1 (the
recoding runs described in the paper were made with separate programs that are not included), or Claim 6 on
general rings.

Run times below were measured with Python 3.11 on a Windows 11 machine. Run every command from this folder. On
Windows the printed lines end with CRLF; compare with `diff -u --strip-trailing-cr`.

## check_constructions.py

Command: `python3 -I check_constructions.py` (about a second).

What it checks: for the fixed game of Section 3 (Theorem 2), the label laws and the funding identities of the
construction for L = 2, 5, 8, 30 and 100, and, for L = 2, 5 and 8 only, the least and greatest best-response
iterations, which give the singleton targets; for the example of Section 4 (Theorem 3), the prior and the loss
1/(18 K^2) of equal bins for K = 1, 2, 3, 8, 32, with a strictly negative bound at bin midpoints; the rational
endpoints of the three-state reference chart of Section 5.3; the agreement through second order of the
symmetric splitting e^{A/2} e^{B} e^{A/2} with e^{A+B}; and two scalar inequalities on grids (the coordinates of
the four rate vectors of Section 5.1 and a curvature inequality used in the sketch of Section 6).

What it does not check: no best-response iteration for L = 30 and 100; the optimality of equal bins among all
K-label recodings; the growth factor 8 of the simultaneous step, which is entered, not derived (it is derived in
`check_independent.py` and `check_three_state_rate.py`); any lower bound.

Last line of output: `Four-color scalar identities and scaled inverse-affine curvature checks passed.`

## check_independent.py

Command: `python3 -I check_independent.py` (about 3 seconds).

What it checks, from the text and with no code shared with `check_constructions.py`: (A) for L = 2 to 10, the
joint law of the construction of Section 3 as an explicit table, the set-valued ICR iteration (conjectures
chosen pointwise among the rival's surviving actions, without using monotonicity) and, separately, the least
equilibrium from all-low; both give the target singletons, and the stage at which each label adopts is
recorded (some labels adopt before their planned date, never after). (B) The three-state checkpoints of
Section 5.2 and 5.3: the reserve caps, the closed-form flows of the two pure parts, the eigenvector (2, 1) of
the simultaneous step with eigenvalue 1 (so the factor 8 is derived), the target values, and the zero full-cap
gap; then a table of the error of the symmetric splitting for N = 1 to 128 cells, computed in floating point,
in which the error times N^2 settles near 23.2. (C) The example of Section 4 at rational points: the cutoff
conjecture makes both adjacent gains exactly zero; after equal-bin recoding the bound is strictly negative
except at bin ends; the exact average loss is 1/(18 K^2); and among partitions with cut points on the grid
1/60, equal bins are optimal for K = 2 and 3.

What it does not check: optimality of equal bins beyond the grid search; any lower bound. Part B's splitting
table is floating point.

Last line of output: `C  IPCR: N = 3/2 ; equal bins give 1/(18K^2) and are grid-optimal for K=2,3`.

## check_two_state_compiler.py

Command: `python3 -I check_two_state_compiler.py` (about 30 seconds).

What it checks: Theorem 4 part 1 on four rational two-player games with a state G favorable to both players
(game 1: no sign change; game 2: the cost of player 1 in the other state changes sign; game 3: two zero slopes;
game 4: the other state is favorable to player 1 from the start). For each game it draws an independent
experiment with 19 to 38 labels per player, computes its exact least-equilibrium outcome (the target) and the
serialized strict chart of Lemma 1, and then follows Steps 1 to 6 of the proof: hardening by eta, the cut point
P, the moment problem on the prefix, solved through the pointwise maximization of the scores of Lemma 2, and one
batch per player after P. The batch endpoints are rounded to rationals, the last endpoint of each player is set
exactly to the target, and the program checks exactly that every high label is strictly profitable against its
prefix in the original game, that the least equilibrium computed from all-low equals the target, and that each
player has at most 12 labels (the result: 1 to 5 labels per player).

What it does not check: the theorem for all games. The search for the compact chart (minimization of the dual
function and Newton refinement of the switching points) uses floating point; only its result is checked
exactly. In games 2 and 4 the serialized chart is short (four and two batches), because many labels adopt at the
same stage, so these two games test the cut point rather than the compression.

Last line of output: `PASS: four rational two-state games compiled to at most 12 labels per player, checked exactly`.

## check_three_state_rate.py

Command: `python3 -I check_three_state_rate.py` (about 10 seconds).

What it checks: for the game and target of Theorem 4 part 2, exactly: the target values, the reserve caps, the
reference chart (1, 1/8) -> (3/4, 3/8) -> (6, 3) -> (1/2, 17/2) in units of s with the eigenvector of the
simultaneous step, the zero full-cap gap, the monotonicity condition 6/7 > 3/4, the two identities used in the
lower bound (for the tangent gap T and for D) at 300 rational points, and the constants kappa = 3/4160,
bar q = 47104, c_D > 0.0756 and c_T > 0.0552 of Section 5.2. It then builds the finite designs of Section 5.3
for N = 3, 6, 12, 24, 48, 96 cells, with rational cell ends (X_2 falls in N equal steps from 1 to 1/8, X_1 =
(3/4) X_2 at cell ends, the half parts of player 1 end at arithmetic midpoints) and every high label using the
fraction 1 - 1/(1000 N^2) of its funding, and computes the least equilibrium from all-low exactly: every high
label adopts, no low label adopts, x_1 = x_2 = 1 and adoption in G is full. It prints the error and the label
counts (N + 3 and N + 2); the error times N^2 rises to about 0.078.

What it does not check: the lower bound Omega(eps^(-1/2)), which is proved in the text; the order N^-2 of the
error, which is printed for six values of N, not proved; the Lipschitz constant of the full-cap gap.

Last line of output: `PASS: every high label adopts, no low label adopts, x1 = x2 = 1 and full adoption in G, exactly`.

## check_rings_one_sided.py

Command: `python3 -I check_rings_one_sided.py` (about 2 seconds).

What it checks: Theorem 5 (a) and (b). For rings of 3, 4, 5 and 6 players with constant adverse costs, and with
constant favorable gains, it draws an independent experiment with 21 labels per player, computes its exact
least-equilibrium outcome and serialized chart (4 to 18 batches per player), applies the reduction of the proof
(Caratheodory's theorem for cones in R^3, one player at a time, computed exactly, then the other state's mass
spread in proportion to credit or cost), and checks exactly that every new high label is strictly profitable,
that the least equilibrium from all-low equals the target, and that each player has at most three high labels.
For chains of 3 and 5 players (acyclic), each player moves once in topological order.

What it does not check: general rings in which both the favorable gain and the adverse cost depend on the
predecessor (Claim 6); networks with several components.

Last line of output: `PASS: one-sided rings compacted to at most three high labels per player, acyclic chains to one`.

## Relation to the original text

The original text came with one program and its expected output. That program is `check_constructions.py`,
renamed, with a docstring added and three printed lines corrected so that they say what is checked: the first
line now says that the ICR iteration is run for L <= 8 only, the second that the bin loss is checked for equal
bins and not its optimality, and the third that the growth factor 8 of the simultaneous step is entered, not
derived. Its printed numbers are identical to the expected output of the original text: labels [5, 8, 11, 33, 103],
normalization 3/2, and targets 2173/317500 and 253/140000; the last two lines are unchanged.
`check_independent.py` was written separately from the original text; its saved output is the same as
in that separate run, with the word "stages" for the steps of the iteration. `check_two_state_compiler.py`,
`check_three_state_rate.py` and `check_rings_one_sided.py` were written for this version to check the proofs
that are written out in full here (Theorem 4 and Theorem 5).
