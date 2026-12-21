# Finite Recoding of Private Signals: Exact Rationalizability and Uniform Alphabet Bounds

Tohid Atashbar. Version v1.0, 12 December 2026. Not yet peer reviewed.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25110104 (all versions). Version 1.0: https://doi.org/10.5281/zenodo.25110105 .

## What this is

A paper (`paper/finite_private_signals.pdf`, with its LaTeX source `paper/finite_private_signals.tex`) and the
programs that check its constructions on finite instances, with their saved outputs.

- `paper/`: the paper and its source.
- `code/`: five Python programs and `README.md`, which describes every program.
- `code/outputs/`: the saved output of each program.

## The question

A designer gives players private signals. Can the signals be replaced by finitely many labels without changing
what iterated reasoning predicts, and can the number of labels be bounded in advance across all targets of a
fixed game? The questions here are exact terminal rationalizability under recoding and uniform bounds on private
alphabets, mainly for conditionally independent signals. They differ from those of the earlier text When Do
Finitely Many Private Messages Suffice? (Zenodo, doi:10.5281/zenodo.25105734), which studies exact
implementation and bounded approximation in the smallest equilibrium with unrestricted correlated messages.

## What is in the paper

1. Exact finite recoding (Theorem 1). Every standard Borel information structure in a game with finitely many
   players, finite action sets and integrable payoffs has a finite local recoding that preserves each type's
   terminal set of interim correlated rationalizable (ICR) actions, for the same draws of the state and of the
   original types; in supermodular games it can preserve both extremal equilibria. It is the exact version, for
   terminal sets, of the countable exact representations and finite approximations of Gossner and Veiel (2026).
2. No uniform bound in a fixed game (Theorem 2). One fixed rational game has exact terminal ICR targets with
   conditionally independent implementations whose least alphabet is of order L in the index L, even with
   unrestricted correlation and free public disclosure.
3. Partially correlated rationalizability (Theorem 3). In a four-state supermodular example, finite local
   recoding deletes an action that survives in the original experiment; with K rival labels the least average
   loss is exactly 1/(18 K^2).
4. A common favorable state (Theorem 4). With two players, two states and a state that both strictly favor, 12
   labels per player suffice for every exact independent outcome. With three states, one fixed rational game has a
   rational target that independent signals approach but never reach, and each player needs order eps^(-1/2) labels
   to come within eps of it.
5. Directed rings (Theorem 5 and Claim 6). With a common favorable and a common adverse state, three high labels
   per player suffice for any number of players when either all favorable gains or all adverse costs do not
   depend on the predecessor; acyclic networks need one. For general rings a uniform bound that depends on the
   number of players is stated as Claim 6, with a sketch of an argument only; it is not proved.

## What is known and is used as such

Two results overlap with the author's earlier public texts. (i) A fixed game whose exact targets need arbitrarily
many labels is already in When Do Finitely Many Private Messages Suffice? (Zenodo, doi:10.5281/zenodo.25105734):
there, exact targets of bit length O(B) need about 2^B labels under correlated signals, and they are also singleton
terminal ICR targets. Theorem 2 adds product targets with conditionally independent implementations, the rate of
order L in its family, and a per-branch cap under free public disclosure. (ii) The three-state game of Theorem 4
consists of a supercritical opposite-role pair of the class studied in When Independent Signals Cannot Reach the
Limit (Zenodo, doi:10.5281/zenodo.25108505) plus a common favorable state, and its eps^(-1/2) rate is proved with
the same variables, variance bound and splitting as the two-state rate proved there. What is new is that the rate
survives the common favorable state, and that with two states and such a state 12 labels suffice. The deletion
certificates are an interim form of Pearce's lemma (1984), the extremal iterations follow Van Zandt and Vives
(2007), interim partially correlated rationalizability is due to Tang (2015), and the Caratheodory reduction of
rank laws in Theorem 5 is that of the cost-representation lemma of the companion text Private Information and the
Limits of Coordination (Zenodo, doi:10.5281/zenodo.25109693). Other companion texts: The Value of Private Message
Capacity (doi:10.5281/zenodo.25105799), How Many Private Messages Does Coordination Require?
(doi:10.5281/zenodo.25105024) and When Does a Finite Seed Suffice? (doi:10.5281/zenodo.25108768).

## Limits

- Theorem 1 needs standard Borel types and integrable payoffs and preserves terminal sets, not the number of
  elimination steps.
- Theorems 4 and 5 have binary actions. Theorem 4 part 1 is for two players and two states; the bound of 12 is not
  shown to be tight. Theorem 4 part 2 concerns one fixed game and target, with constants that are explicit
  except for a Lipschitz constant and eps_0, and far from sharp.
- Theorem 5 covers only rings with one-sided predecessor effects and acyclic networks. Claim 6 on general rings
  is not proved and gives no explicit bound.
- The lower bounds (Theorems 2, 3 and 4 part 2) and Theorem 1 rest on the proofs alone; the programs check
  finite instances. `check_constructions.py` comes with the original text and checks instances and identities only;
  `check_two_state_compiler.py` finds its compact charts with a floating-point search and then checks them
  exactly, on four games; `check_independent.py` computes one table in floating point.
- The checks share the limits of AI-assisted checking. The results have not yet been peer reviewed.

## How to check

The programs need Python 3 and use only the standard library; every reported check is decided in exact
rational arithmetic. Run every command from the folder `code/`:

- `python3 -I check_constructions.py` (about a second): the constructions of Sections 3, 4 and 5 on fixed
  instances (program of the original text, three printed lines corrected).
- `python3 -I check_independent.py` (about 3 seconds): a separately written check of the same sections.
- `python3 -I check_two_state_compiler.py` (about 30 seconds): the proof of Theorem 4 part 1 carried out on four
  rational games, with the least equilibrium computed exactly.
- `python3 -I check_three_state_rate.py` (about 10 seconds): the constants of the lower bound of Theorem 4 part 2
  and the finite designs of the upper bound.
- `python3 -I check_rings_one_sided.py` (about 2 seconds): the reductions of Theorem 5 on rings of three to six
  players and on two chains.

`code/README.md` says what each program checks and what it does not check. The saved outputs are in
`code/outputs/`.

To build the paper, run `pdflatex finite_private_signals.tex` three times in `paper/`. The reference list is
written out in the source, so no bibliography program is needed.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Astra 6.2 (OpenAI)
and Claude Fable 5.2 (Anthropic), inside his own AI modeling tool, Economic Modeling Studio ("The Studio"),
https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance; the
results, the arguments for them and the original text were obtained mainly with Astra 6.2; Claude Fable 5.2 was
used for separate checks and corrections, and in that checking stage the full proofs of Lemmas 1 and 2 and
Theorems 4 and 5 were written out with it and three programs were added. See the section of that name in the paper.
The author has read the statements of the results and followed the overall structure of the proofs, but has not checked every argument line by line. The line-by-line verification was delegated to a second AI system, Claude Fable 5.2, which checked the arguments separately and corrected them where needed. The author is responsible for the content and for any errors.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive
Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *Finite Recoding of Private Signals: Exact Rationalizability and Uniform Alphabet Bounds.* Version 1.0, 12 December 2026. https://doi.org/10.5281/zenodo.25110104 (all versions); https://github.com/tatashbar/finite-private-signals-rationalizability-alphabet-bounds.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
