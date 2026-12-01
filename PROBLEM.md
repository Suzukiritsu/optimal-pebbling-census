# Problem statement: optimal pebbling of graphs with minimum degree 3

Source: D. P. Bunde, E. W. Chambers, D. Cranston, K. Milans, D. B. West, *Pebbling and optimal pebbling in graphs*,
J. Graph Theory 57 (2008) 215–238 (doi:10.1002/jgt.20278, per Semantic Scholar); revised version dated 11 Jan 2007
(http://dwest.web.illinois.edu/pubs/pebbl.pdf, the PDF used here),
cited as [BCCMW] with its page numbers. Also arXiv:math/0510621v1 (28 Oct 2005), cited as [v1].

## 1. Definitions (quoted from [BCCMW], Section 1, p. 2)

"Initially, pebbles are placed on the vertices of a graph G according to a distribution D, a function
D : V(G) → ℕ ∪ {0}. A pebbling move from a vertex v to a neighbor u takes away two pebbles at v and adds one pebble
at u. Before the move, v must have at least two pebbles. A pebbling sequence is a sequence of pebbling moves."

"Given a distribution and a 'root' vertex r, the task is to put a pebble on r. A distribution D is r-solvable (and r
is reachable under D) if r has a pebble after some (possibly empty) pebbling sequence starting from D. […] A
distribution D is solvable if every vertex is reachable under D. […] The optimal pebbling number of G, denoted
Π_OPT(G), is the least k such that some distribution of k pebbles is solvable."

The size of D is |D| = Σ_v D(v). Graphs are finite, simple and undirected. We write π_opt(G) for Π_OPT(G).

Operationally, for a distribution D and a vertex r: r is reachable if D(r) ≥ 1, or if there is a finite list of moves
(v₁→u₁), …, (v_m→u_m), each uᵢ a neighbour of vᵢ, such that applying them in order from D never makes a vertex
negative (before each move, vᵢ holds at least 2 pebbles) and afterwards r holds at least 1 pebble. A move keeps the
counts nonnegative integers and lowers the total by 1, so any such list has length at most |D| − 1.

Two facts from [BCCMW] used to explain the results (verify.py does not rely on them):
- *No-Cycle Lemma* (p. 3): if a multiset of moves is orderable under D, an acyclic sub-multiset is orderable and gives
  every vertex at least as many pebbles. Consequence: r is reachable from D if and only if there are nonnegative
  integer move counts f(u→w) on the directed edges with D(v) + Σ_u f(u→v) − 2 Σ_w f(v→w) ≥ 0 for every v and ≥ 1 for
  v = r (cancel directed cycles, then make the moves in topological order). This is the integer program the CP-SAT
  and HiGHS cross-checks solve.
- *Collapsing Lemma* (Lemma 5.3, p. 15): if H is a quotient of G (vertex sets collapsed to single vertices), then
  Π_OPT(G) ≥ Π_OPT(H).

## 2. The question

[BCCMW] Question 5.9, p. 19: "Is it true that Π_OPT(G) ≤ ⌈n/2⌉ whenever G is a connected n-vertex graph with minimum
degree at least 3? The bound would be sharp for even n."
([v1] has the same question, TeX lines 1090–1094, ending "The bound would be sharp for n ≥ 6.")

Known (with sources):
- Every connected n-vertex graph: Π_OPT(G) ≤ ⌈2n/3⌉, sharp for paths and cycles ([BCCMW] Corollary 4.7, p. 13;
  Theorem 4.5: Π_OPT(C_n) = Π_OPT(P_n) = ⌈2n/3⌉).
- Minimum degree k: Π_OPT(G) ≤ 4n/(k+1) ([BCCMW] Corollary 5.2, p. 15), and strictly less, a sharp bound
  ([Czygrinow, Hurlbert, Katona, Papp, arXiv:1804.03717, Corollary 3.12]). For k = 3 this is weaker than ⌈2n/3⌉.
- Tight examples for δ = 3: Π_OPT(C_m □ K_2) = Π_OPT(M_m) = m for m ≥ 3 (prisms and Möbius ladders, n = 2m vertices;
  [BCCMW] Theorem 6.6, p. 24); rings of cliques give asymptotically n/2 ([BCCMW] Proposition 5.4, p. 15).
- 2025 Caltech SURF abstract (P. Mondol, mentor M. Gherman): the conjecture holds for minimum degree ≥ 5; the known
  upper bounds for minimum degree 3 and 4 were improved (bounds not stated in the abstract; no report or paper
  found as of 30 Nov 2026); also upper and some lower bounds for 3-regular circulant graphs and grid graphs.

So for δ = 3 the bound in print is ⌈2n/3⌉ and the question is open.

## 3. What this repository claims and how claims are encoded

For each class below, every graph in the class is listed with a solvable distribution whose size is at most ⌈n/2⌉.
Graphs whose listed size equals ⌈n/2⌉ are claimed **tight** (Π_OPT(G) = ⌈n/2⌉: no distribution of ⌈n/2⌉ − 1 pebbles
is solvable); graphs whose listed size is ⌈n/2⌉ − 1 or less are claimed **below**.

Classes (counts from OEIS; isomorphism classes of graphs):
- `d3`: connected graphs with minimum degree ≥ 3 on n = 4, …, 10 vertices: 1, 3, 19, 150, 2589, 84242, 5203110.
  (OEIS A007111 counts graphs with minimum degree ≥ 3, connected or not: 1, 3, 19, 150, 2590, 84245, 5203135; the
  disconnected ones are 2K4 at n = 8, K4 ∪ G5 at n = 9 (3 graphs) and at n = 10 K4 ∪ G6 (19) and G5 ∪ G5' (6).)
- `cubic`: connected 3-regular graphs on n = 4, 6, …, 20 vertices: 1, 2, 5, 19, 85, 509, 4060, 41301, 510489
  (OEIS A002851).

Two further classes were added after the census above, with the same file format and the same checks:
- `cubicg5`: connected 3-regular graphs of girth at least 5 (no triangle and no 4-cycle) on n = 22 vertices: 90938
  (OEIS A014372, which gives 1, 2, 9, 49, 455, 5783 for n = 10, …, 20; those graphs are already inside the `cubic`
  files).
- `quartic`: connected 4-regular graphs on n = 5, …, 14 vertices: 1, 1, 2, 6, 16, 59, 265, 1544, 10778, 88168
  (OEIS A006820).

**Result files.** One text file per class and n, optionally gzip-compressed (`.gz`), one graph per line,
tab-separated columns:
1. the graph in graph6 format (below);
2. the verdict, `below` or `tight`;
3. the size s of the listed distribution (an integer);
4. the distribution D as a comma-separated list `v:c` of the vertices with c ≥ 1 pebbles (vertices numbered
   0, …, n−1 as in the graph6 string; vertices not listed have 0 pebbles);
5. any further columns are comments and are ignored.

**graph6** (from B. McKay, *Description of graph6, sparse6 and digraph6 encodings*, nauty 2.9.3 `formats.txt`): for
0 ≤ n ≤ 62, the first byte is n + 63. Write the upper triangle of the adjacency matrix as a bit vector x of length
n(n−1)/2 in the order (0,1),(0,2),(1,2),(0,3),(1,3),(2,3),…,(n−2,n−1); pad x on the right with 0s to a multiple of 6;
split into groups of 6 bits; add 63 to each group read as a big-endian binary number; one byte per group. Example from
the spec: n = 5 with edges 0–2, 0–4, 1–3, 3–4 is the bytes 68 81 99, i.e. the string `DQc`.

## 4. What `verify.py` must check (exact integer arithmetic throughout)

For each result file given on the command line:
1. Each line parses; the graph is simple, has the stated n (from the file name or a `--n` argument), is connected,
   and has minimum degree ≥ 3 (`d3`), every degree exactly 3 (`cubic`), every degree 3 and no cycle of length 3
   or 4 (`cubicg5`), or every degree exactly 4 (`quartic`).
2. The graphs in a file are pairwise non-isomorphic, and their number equals the OEIS count above, so the file is the
   whole class. (Non-isomorphism may be checked with canonical labels from nauty's `labelg` if installed; if it is not,
   say so and check only that the graph6 strings are distinct.)
3. The listed D is a distribution (nonnegative integers, vertices in range) of the stated size s, and
   s ≤ ⌈n/2⌉; `below` lines have s ≤ ⌈n/2⌉ − 1 and `tight` lines have s = ⌈n/2⌉.
4. **D is solvable**: for every vertex r, the checker itself finds an explicit pebbling sequence from D that puts a
   pebble on r, and replays it move by move from D, checking that every move goes along an edge from a vertex with at
   least 2 pebbles. (The files carry no move lists; finding them is the checker's job.)
5. **Tight lines** (optional, `--lower`): the checker shows by its own exhaustive search that no distribution of
   ⌈n/2⌉ − 1 pebbles on that graph is solvable. This may be slow; a `--max-lower N` option limiting how many tight
   graphs are checked, or a random sample, is acceptable, and the output must say how many were checked.
6. Print per file: graphs read, `below` and `tight` counts, and PASS/FAIL with the first failure.

The checker must not import the repository's search code (`src/`). It may use only the Python standard library
(nauty's `labelg` optional, called as an external program).

## 5. Families used for validation (known values)

Paths and cycles: ⌈2n/3⌉ ([BCCMW] Thm 4.5). Ladders P_m □ K_2: m, except 3 for m = 2 and 6 for m = 5; prisms
C_m □ K_2 and Möbius ladders M_m (the 2m-cycle with the m chords joining opposite vertices): m for m ≥ 3 ([BCCMW]
Thm 6.6). Two elementary values not in the sources: K_n: 2 for n ≥ 2 (two pebbles on one vertex reach every vertex;
one pebble reaches only its own vertex). Petersen graph: 4 (four pebbles on one vertex reach everything within
distance 2, which is the whole graph; three pebbles reach at most N[u] ∪ N[w] for an edge uw, or N[u] plus one more
vertex, at most 6 of the 10 vertices).
