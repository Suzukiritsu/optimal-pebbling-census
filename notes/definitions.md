# Definitions, background and file formats

[BCCMW] is D. P. Bunde, E. W. Chambers, D. Cranston, K. Milans and D. B. West, *Pebbling and optimal pebbling in
graphs*, J. Graph Theory 57 (2008) 215–238, doi:10.1002/jgt.20278. Page numbers are those of the [revised
version](http://dwest.web.illinois.edu/pubs/pebbl.pdf) of 11 Jan 2007. [v1] is arXiv:math/0510621v1.

## Definitions

From [BCCMW], p. 2: "Initially, pebbles are placed on the vertices of a graph G according to a distribution D, a
function D : V(G) → ℕ ∪ {0}. A pebbling move from a vertex v to a neighbor u takes away two pebbles at v and adds one
pebble at u. Before the move, v must have at least two pebbles. A pebbling sequence is a sequence of pebbling moves."

"Given a distribution and a 'root' vertex r, the task is to put a pebble on r. A distribution D is r-solvable (and r
is reachable under D) if r has a pebble after some (possibly empty) pebbling sequence starting from D. […] A
distribution D is solvable if every vertex is reachable under D. […] The optimal pebbling number of G, denoted
Π_OPT(G), is the least k such that some distribution of k pebbles is solvable."

The size of D is |D| = Σ_v D(v), and π_opt(G) also stands for Π_OPT(G). Graphs are finite, simple and undirected. Each
move lowers the number of pebbles by 1, so a sequence has at most |D| − 1 moves.

Two lemmas from [BCCMW]:

- *No-Cycle Lemma* (p. 3). If a multiset of moves can be ordered legally from D, then so can an acyclic part of it that
  leaves at least as many pebbles on every vertex. Hence r is reachable from D if and only if there are nonnegative
  integers f(u→w) on the directed edges with D(v) + Σ_u f(u→v) − 2 Σ_w f(v→w) ≥ 0 for every v, and ≥ 1 for v = r (cancel
  directed cycles, then make the moves in topological order). This is the integer program given to CP-SAT and HiGHS.
- *Collapsing Lemma* (Lemma 5.3, p. 15). If H is obtained from G by collapsing sets of vertices to single vertices, then
  Π_OPT(G) ≥ Π_OPT(H).

## The question and what is known

[BCCMW] Question 5.9, p. 19: "Is it true that Π_OPT(G) ≤ ⌈n/2⌉ whenever G is a connected n-vertex graph with minimum
degree at least 3? The bound would be sharp for even n." ([v1] ends "The bound would be sharp for n ≥ 6.")

- Every connected graph has Π_OPT(G) ≤ ⌈2n/3⌉ ([BCCMW] Corollary 4.7), with equality for paths and cycles (Theorem 4.5).
- For minimum degree k, Π_OPT(G) ≤ 4n/(k+1) ([BCCMW] Corollary 5.2). The inequality is in fact strict, and that is sharp
  (Czygrinow, Hurlbert, Katona and Papp, arXiv:1804.03717, Corollary 3.12). For k = 3 this is weaker than ⌈2n/3⌉.
- Prisms C_m □ K_2 and Möbius ladders M_m, m ≥ 3, have n = 2m vertices and need exactly m pebbles ([BCCMW] Theorem 6.6).
  Rings of cliques need asymptotically n/2 (Proposition 5.4).
- The abstract of a 2025 Caltech student project by P. Mondol, mentored by M. Gherman, reports the bound for minimum degree
  at least 5, improved upper bounds for minimum degree 3 and 4 (not stated in the abstract), and bounds for 3-regular
  circulant graphs and grid graphs.

Apart from that abstract, I found nothing better than ⌈2n/3⌉ for minimum degree 3, and no earlier census of optimal
pebbling numbers for these graphs.

On girth, [BCCMW] Section 6 bounds Π_OPT for minimum degree k and girth at least 2t + 1 (Proposition 6.1 and Theorem
6.2). For k = 3 these bounds never fall below 0.74n, so they don't improve ⌈2n/3⌉. The same section has graphs of
girth 4 and minimum degree 3 that need n/2 pebbles. Question 6.3 asks whether Π_OPT/n → 0 as the girth grows, for k =
3, 4 and 5. Section 4 of arXiv:1804.03717 answers it for k = 4 and 5; k = 3 is open.

## Result files

There is one file per class and n. A file lists every graph of its class up to isomorphism, each with a solvable
distribution of at most ⌈n/2⌉ pebbles. The classes, with their counts from OEIS:

- `d3`: connected, minimum degree at least 3, n = 4, …, 10: 1, 3, 19, 150, 2589, 84242, 5203110. (A007111 also counts
  disconnected graphs: 1, 3, 19, 150, 2590, 84245, 5203135. The extra ones are 2K4 at n = 8, K4 with a 5-vertex graph at
  n = 9 (3 graphs), and at n = 10 K4 with a 6-vertex graph (19) and two 5-vertex graphs (6).)
- `cubic`: connected, 3-regular, n = 4, 6, …, 20: 1, 2, 5, 19, 85, 509, 4060, 41301, 510489 (A002851).
- `cubicg5`: connected, 3-regular, no triangle and no 4-cycle, n = 22: 90938 (A014372).
- `quartic`: connected, 4-regular, n = 5, …, 14: 1, 1, 2, 6, 16, 59, 265, 1544, 10778, 88168 (A006820).

Each line has tab-separated columns:

1. the graph in graph6 format (B. McKay, `formats.txt` in nauty);
2. `tight` if no distribution of ⌈n/2⌉ − 1 pebbles is solvable, otherwise `below`;
3. the size of the listed distribution, which is ⌈n/2⌉ for `tight` and at most ⌈n/2⌉ − 1 for `below`;
4. the distribution, as a list `v:c` of the vertices v with c ≥ 1 pebbles, numbered from 0 as in the graph6 string;
5. anything further is a comment.

## Known values used as tests

Paths and cycles need ⌈2n/3⌉ pebbles. Ladders P_m □ K_2 need m, except 3 for m = 2 and 6 for m = 5, and prisms and
Möbius ladders need m ([BCCMW] Theorems 4.5 and 6.6). K_n needs 2 for n ≥ 2: two pebbles on one vertex reach every
vertex, and one pebble reaches only its own. The Petersen graph needs 4: four pebbles on one vertex reach everything
within distance 2, which is the whole graph, and three pebbles reach at most 6 of the 10 vertices (N[u] ∪ N[w] for an
edge uw, or N[u] and one more vertex).
