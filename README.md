# Optimal pebbling with minimum degree 3: a census to 20 vertices and the claw-free cubic case

This repository is about Question 5.9 of D. P. Bunde, E. W. Chambers, D. Cranston, K. Milans and D. B. West,
*Pebbling and optimal pebbling in graphs*, J. Graph Theory 57 (2008) 215–238
([revised version](http://dwest.web.illinois.edu/pubs/pebbl.pdf), p. 19; cited below as [BCCMW]):

> Is it true that Π_OPT(G) ≤ ⌈n/2⌉ whenever G is a connected n-vertex graph with minimum degree at least 3? The bound
> would be sharp for even n.

A *pebbling move* takes two pebbles off a vertex and puts one pebble on a neighbour. A distribution of pebbles on the
vertices is *solvable* if for every vertex r some sequence of moves puts a pebble on r (each target starts again from
the same distribution). The optimal pebbling number π_opt(G) is the fewest pebbles in a solvable distribution.

For every connected graph, π_opt(G) ≤ ⌈2n/3⌉, with equality for paths and cycles ([BCCMW] Corollary 4.7 and
Theorem 4.5). For minimum degree 3, nothing better is in print. A 2025 Caltech SURF project (P. Mondol, mentor
M. Gherman) proved the bound for minimum degree at least 5 and improved the known bounds for minimum degrees 3 and 4.
We found only the project's abstract.

Girth matters. [BCCMW] Section 6 bounds π_opt for minimum degree k and girth at least 2t + 1 (Proposition 6.1 and
Theorem 6.2), but for k = 3 these bounds never fall below 0.74n, so they do not improve ⌈2n/3⌉. Their Question 6.3 asks
whether π_opt/n → 0 as the girth grows, for k = 3, 4 and 5. Czygrinow, Hurlbert, Katona and Papp (arXiv:1804.03717,
Section 4) answered it for k = 4 and 5; k = 3 is open. [BCCMW] Section 6 also shows that girth 4 does not help: some
graphs of girth 4 and minimum degree 3 need n/2 pebbles. The exact definitions, sources and file formats are in
[`PROBLEM.md`](PROBLEM.md).

## Results

**1. No counterexample among small graphs.** Every connected graph with minimum degree at least 3 on at most 10
vertices, every connected cubic graph on at most 20 vertices, and every connected cubic graph of girth at least 5 on
22 vertices has a solvable distribution of at most ⌈n/2⌉ pebbles. For every graph we also decided whether
⌈n/2⌉ − 1 pebbles can be enough. We call a graph *tight* when they are not, so that π_opt = ⌈n/2⌉ exactly.

Connected cubic graphs (all degrees 3), `results/cubic_n*.tsv.gz`:

| n | graphs | π_opt ≤ n/2 − 1 | tight (π_opt = n/2) |
|---|---:|---:|---:|
| 4 | 1 | 0 | 1 |
| 6 | 2 | 0 | 2 |
| 8 | 5 | 0 | 5 |
| 10 | 19 | 6 | 13 |
| 12 | 85 | 32 | 53 |
| 14 | 509 | 350 | 159 |
| 16 | 4,060 | 3,443 | 617 |
| 18 | 41,301 | 39,530 | 1,771 |
| 20 | 510,489 | 504,135 | 6,354 |

Connected graphs with minimum degree at least 3, `results/d3_n*.tsv.gz`:

| n | graphs | π_opt ≤ ⌈n/2⌉ − 1 | tight (π_opt = ⌈n/2⌉) |
|---|---:|---:|---:|
| 4 | 1 | 0 | 1 |
| 5 | 3 | 3 | 0 |
| 6 | 19 | 11 | 8 |
| 7 | 150 | 147 | 3 |
| 8 | 2,589 | 2,468 | 121 |
| 9 | 84,242 | 84,242 | 0 |
| 10 | 5,203,110 | 5,202,955 | 155 |

Connected cubic graphs of girth at least 5 (no triangle and no 4-cycle) on 22 vertices, `results/cubicg5_n22.tsv.gz`:
all 90,938 have π_opt ≤ 10 = n/2 − 1, so none is tight. (A run over all 7,319,447 cubic graphs on 22 vertices was
beyond our computing budget.)

The graph counts are those of OEIS [A002851](https://oeis.org/A002851), [A007111](https://oeis.org/A007111) (minus
the disconnected graphs, see `PROBLEM.md`) and [A014372](https://oeis.org/A014372), so each file covers its whole
class. Previously known for these classes:
the bound ⌈2n/3⌉. As of 30 Nov 2026 we found no earlier census of optimal pebbling numbers for them. We searched
arXiv, the papers citing [BCCMW] and Czygrinow–Hurlbert–Katona–Papp (arXiv:1804.03717), and OEIS.

**2. A proof for claw-free cubic graphs.** *Every 2-edge-connected claw-free cubic graph on n vertices has
π_opt ≤ n/2* ([`proofs/clawfree.md`](proofs/clawfree.md)). A graph is claw-free if no vertex has three pairwise
non-adjacent neighbours. By Oum's structure theorem (Electron. J. Combin. 18 (2011) #P62, Proposition 1), such a graph
is one of three things:
- K4;
- a ring of diamonds (a diamond is K4 minus an edge);
- a 2-edge-connected cubic multigraph H with every vertex replaced by a triangle and some edges replaced by strings of diamonds.

In the third case, take a perfect matching of H (Petersen's theorem). Put 3 pebbles on each matched pair of
triangles and 2 on each diamond (placed differently along matched strings). This uses exactly n/2 pebbles, and every
vertex is reached from the pebbles of its own piece. Every ring of diamonds attains the bound: [BCCMW] Proposition 5.4
gives π_opt ≥ n/2 for it, and the construction gives π_opt ≤ n/2.

**3. What the tight graphs look like.** These are observations from the census, not theorems.
- *Tight graphs become a smaller share.* The share of tight cubic graphs is 100% up to 8 vertices, then 68% at 10,
  62% at 12, 31% at 14, 15% at 16, 4.3% at 18 and 1.2% at 20. Their number still grows (617, 1,771, 6,354 at 16, 18,
  20), and infinite tight families exist (prisms and Möbius ladders, [BCCMW] Theorem 6.6).
- *They have short cycles.* From 14 vertices on, no cubic graph of girth at least 5 is tight: 0 of the 9, 49, 455,
  5,783 and 90,938 such graphs at n = 14, 16, 18, 20, 22 (OEIS [A014372](https://oeis.org/A014372)). At 20 vertices,
  6,241 of the tight graphs contain a triangle and the other 113 contain a 4-cycle. Below 14 vertices, one girth-5
  graph is tight (one of the two on 12 vertices), while the Petersen graph needs only 4 pebbles.
- *Claw-free cubic graphs are all tight* up to 20 vertices (41 graphs). This includes the 10 that have a cut-edge,
  which the theorem above does not cover.
- *Odd n.* Among graphs with minimum degree at least 3, the bound is attained at n = 7 (3 graphs) but at no graph with
  n = 5 or n = 9. This fits the wording "sharp for even n" in the revised paper; arXiv v1 had "sharp for n ≥ 6".
- *Minimum degree 4.* Among the 100,840 connected 4-regular graphs on 5 to 14 vertices (OEIS
  [A006820](https://oeis.org/A006820)), only three are tight: one at n = 6 and two at n = 8. For the Sierpinski graph
  H₃ of [BCCMW] Example 5.10 (15 vertices, 4-regular), π_opt(H₃) = 6, so the paper's distribution of 2·3^(j−2) pebbles
  is optimal for j = 3. For H₄ (42 vertices), we could not decide whether 17 pebbles suffice (CP-SAT ran 15
  minutes without an answer). If they do not, the paper's distribution of 18 pebbles is optimal for j = 4 as well.

## What this suggests for Question 5.9

For minimum degree 3, the bound holds on every graph we could reach. Among cubic graphs, the graphs that need exactly
n/2 pebbles are a shrinking share as n grows, and on 14 to 22 vertices every one of them has a triangle or a 4-cycle,
in line with the girth-4 examples of [BCCMW] Section 6. This suggests two questions that a proof could start from:
- Does every cubic graph of girth at least 5 on n ≥ 14 vertices have π_opt ≤ n/2 − 1? (True for n = 14, …, 22.)
- Is every claw-free cubic graph tight?

The census shows only that one pebble fewer than n/2 suffices for these graphs; it does not compute their exact
optimal pebbling numbers.

## How it was computed and checked

- **Upper bounds.** Every line of a result file lists a distribution D. The checker finds an explicit sequence of
  moves to every vertex and replays it.
- **Search (cubic graphs, 4-regular graphs).** This is exhaustive search in C ([`src/pebsearch.c`](src/pebsearch.c)).
  It enumerates every distribution of ⌈n/2⌉ − 1 pebbles and decides each one exactly by searching all pebbling
  configurations reachable from it. It discards distributions that fail two necessary conditions:
  - the weight inequality Σ_v D(v)·2^(−d(v,r)) ≥ 1 for every target r (no move increases this weight);
  - a last-move condition. If D(r) = 0, the first pebble to reach r comes from a neighbour u of r. All earlier moves
    avoid r, so u must collect 2 pebbles in G − r, and then the weight inequality must hold in G − r for the
    target u with right-hand side 2.
- **Search (minimum degree ≥ 3 to 10 vertices).** This is an exact integer program solved with CP-SAT
  ([`src/popt.py`](src/popt.py)). By the No-Cycle Lemma of [BCCMW], r is reachable exactly when there are move counts
  on the directed edges that keep every vertex non-negative and leave a pebble on r. For n ≥ 9, a graph of radius 2
  is settled at once: 4 pebbles on a centre reach everything, and 4 ≤ ⌈n/2⌉ − 1.
- **Independent checker.** [`verify.py`](verify.py) was written from `PROBLEM.md` alone, without access to the search
  code, and uses only the Python standard library. It checks that each file is the whole class (graph counts and,
  where nauty's `labelg` is installed, canonical forms), and it replays a move sequence for every (graph, target)
  pair. With `--lower`, it re-proves each tight graph by its own exhaustive enumeration. Every tight graph in every
  file has been re-proved this way. Its lower-bound search uses the same two necessary conditions as the C search
  (the weight inequality and the last-move condition), each proved in its own code, and its self-test compares the
  pruned search with unpruned brute force on small graphs. The classes `cubicg5` (girth at least 5) and `quartic`
  were added to the checker after the first census: a count table from OEIS and a test of the degrees and of the
  girth.
- **Cross-checks.** CP-SAT and the C search agree on every graph CP-SAT decided, with no disagreement:
  - 575 of the 621 cubic graphs to 14 vertices (at n = 14 CP-SAT left 14 graphs undecided at its time limit, and the
    run was stopped before the last 32);
  - every 4-regular graph to 13 vertices (12,672 graphs);
  - 7,801 of the 88,168 on 14 vertices (stopped once the C search had done them all).

  The value π_opt(H₃) = 6 was shown by both CP-SAT and HiGHS. The claw-free construction was also built and checked
  on all 31 graphs of the theorem's class to 20 vertices (1,550 perfect matchings) and on 300 random ones to 216
  vertices ([`src/clawfree.py`](src/clawfree.py),
  [`src/clawfree_random.py`](src/clawfree_random.py)).

## How to check

```
git clone https://github.com/Suzukiritsu/optimal-pebbling-census
cd optimal-pebbling-census
python3 verify.py results/*.tsv.gz results/quartic/*.tsv.gz
```

This checks every line of every file (about 12 core-minutes; a few minutes on a laptop). Add `--lower` to re-prove
every tight graph. The largest file, `cubic_n20`, then takes about 3 core-hours, and
`--max-lower N --lower-random --seed S` checks a random sample of N tight graphs per file instead.
`python3 verify.py --selftest` runs the checker's own tests. To rebuild the search, compile with
`mkdir -p build && cc -O3 -o build/pebsearch src/pebsearch.c` and run `geng -c -d3 -D3 20 | build/pebsearch`
(nauty's `geng`; add `-tf` for girth at least 5).

## Files

- `PROBLEM.md`: definitions quoted from the sources, the question, known results, file formats.
- `results/`: one file per class and n (graph6, verdict, size, distribution).
- `results/cubicg5_n22.tsv.gz`: the cubic graphs of girth at least 5 on 22 vertices.
- `results/quartic/`: the 4-regular graphs to 14 vertices.
- `proofs/clawfree.md`: the claw-free theorem.
- `verify.py`: the independent checker.
- `src/`: the search code, the claw-free construction and the H₃ computation (`sierpinski.py`).

## Tools

The code was written and run with an AI coding agent (Claude Code). I chose the problem and the approaches to try,
and checked every result: the result files with `verify.py`, the proof by reading it. The pebble distribution in the
claw-free proof was proposed by the agent.
