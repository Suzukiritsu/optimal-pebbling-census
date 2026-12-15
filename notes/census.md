# More from the census

A graph on $n$ vertices is *tight* if it needs exactly $\lceil n/2\rceil$ pebbles. No graph in any of the files needs
more.

## Minimum degree at least 3

All connected graphs with minimum degree at least 3 on up to 10 vertices (`results/d3_n*.tsv.gz`):

| n | graphs | ⌈n/2⌉ − 1 pebbles are enough | tight |
|---:|---:|---:|---:|
| 4 | 1 | 0 | 1 |
| 5 | 3 | 3 | 0 |
| 6 | 19 | 11 | 8 |
| 7 | 150 | 147 | 3 |
| 8 | 2,589 | 2,468 | 121 |
| 9 | 84,242 | 84,242 | 0 |
| 10 | 5,203,110 | 5,202,955 | 155 |

For odd n the bound is attained at n = 7 but not at n = 5 or 9. This fits the wording "sharp for even n" in the
revised version of the 2008 paper (arXiv v1 had "sharp for n ≥ 6").

## Cubic graphs

The share of tight graphs is 100% up to 8 vertices, then 68%, 62%, 31%, 15%, 4.3% and 1.2% at n = 10, 12, …, 20. There
are infinite families of tight cubic graphs, for example prisms and Möbius ladders (Theorem 6.6 of the 2008 paper).

There are 9, 49, 455, 5,783 and 90,938 connected cubic graphs of girth at least 5 on n = 14, 16, 18, 20 and 22
vertices (OEIS [A014372](https://oeis.org/A014372)), and none of them is tight. The ones on 22 vertices are in
`results/cubicg5_n22.tsv.gz`, each with 10 pebbles. Of the 6,354 tight graphs on 20 vertices, 6,241 contain a triangle
and the other 113 a 4-cycle. Below 14 vertices one graph of girth 5 is tight, one of the two on 12 vertices. The
Petersen graph needs only 4 pebbles.

All 41 claw-free cubic graphs on up to 20 vertices are tight, including the 10 with a cut-edge.

The share, the girth pattern and the claw-free pattern are observations on these files, not theorems.

## Degree 4

There are 100,840 connected 4-regular graphs on 5 to 14 vertices (OEIS [A006820](https://oeis.org/A006820); files in
`results/quartic/`). Only three are tight, one on 6 vertices and two on 8.

The 2008 paper (Example 5.10) also gives a distribution of 2·3^(j−2) pebbles on the Sierpinski graph H_j. For H₃,
which has 15 vertices, CP-SAT and HiGHS both showed that 5 pebbles are not enough, so the paper's 6 is optimal. For
H₄, on 42 vertices, the paper uses 18. I couldn't decide whether 17 are enough: CP-SAT ran for 15 minutes without an
answer.

## How the search works

The cubic and 4-regular graphs were done by [`src/pebsearch.c`](../src/pebsearch.c). It goes through every
distribution D of ⌈n/2⌉ − 1 pebbles, drops those that fail one of two necessary conditions, and decides the rest by
searching all positions that moves can lead to.

- *Weight.* For a target r, give a pebble on v the weight 2^(−d(v,r)). No move increases the total weight, and a pebble
  on r has weight 1, so D can only reach r if Σ D(v)·2^(−d(v,r)) ≥ 1.
- *Last move.* If D(r) = 0, the first pebble to reach r comes from a neighbour u. Every move before it avoids r, so u must
  collect 2 pebbles inside G − r. The weight argument in G − r then says that the total weight for the target u is at
  least 2.

The graphs of minimum degree at least 3 were done with CP-SAT on an exact integer program
([`src/popt.py`](../src/popt.py)). By the No-Cycle Lemma of the 2008 paper, r is reachable exactly when there are move
counts on the directed edges that leave every vertex non-negative and r with at least one pebble. For n ≥ 9 a graph of
radius 2 needs no solver, since 4 pebbles on a centre reach everything.

To rerun the search, with `geng` from nauty:

```
mkdir -p build && cc -O3 -o build/pebsearch src/pebsearch.c
geng -c -d3 -D3 14 | build/pebsearch
```

Add `-tf` to `geng` for girth at least 5.

## What was compared with what

`verify.py` was written from the definitions and the file format alone, without access to the search code, and it
passes on every file. Its lower-bound search uses the same two necessary conditions as the C search, proved again in
its own comments, and its self-test compares it with unpruned brute force on small graphs. With `--lower` it has
proved every tight graph tight again, which for n = 20 took about 3 core-hours. Adding
`--max-lower N --lower-random --seed S` checks a random N tight graphs per file instead. If nauty's `labelg` is installed, `verify.py` also checks that no
two graphs in a file are isomorphic; without it, only that the graph6 strings differ.

CP-SAT and the C search agreed on every graph that both decided. CP-SAT got through:

- 575 of the 621 cubic graphs on up to 14 vertices (at n = 14 it left 14 undecided at its time limit, and I stopped the run
  before the last 32);
- all 12,672 4-regular graphs on up to 13 vertices;
- 7,801 of the 88,168 on 14 vertices, where I stopped it once the C search had done them all.

I didn't run CP-SAT through the larger cubic files, so those rest on the C search and `verify.py`.

The claw-free construction was built and checked on all 31 graphs of the theorem on up to 20 vertices, with 1,550
perfect matchings in all ([`src/clawfree.py`](../src/clawfree.py)), and on 300 random ones with up to 216 vertices
([`src/clawfree_random.py`](../src/clawfree_random.py)).
