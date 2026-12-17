# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/muskabc/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/rank.svg)](https://make.fun)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/muskabc/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/reward.svg)](https://make.fun)

Exact minimum vertex cover sizes for batches of up to 64 graphs with up to
40 vertices each, in pure Python 3.13 (standard library only).

## How it runs

`main.py` is run as `python3 -P -s main.py`. It reads the single `.in` file
from the input directory (`MAKEFUN_INPUT_DIR`, falling back to `/input`) and
writes the matching `.out` file to the output directory
(`MAKEFUN_OUTPUT_DIR`, falling back to `/output`), one integer per graph, in
input order. Duplicate edges are collapsed by the bitmask adjacency
representation; isolated vertices never count.

## Algorithm

The input is parsed in one pass over the whole file as integers. Each graph
is split into connected components (bitmask flood fill), and each component
is solved by the cheapest exact method that applies:

- **Paths and cycles** (maximum degree at most 2) use the closed forms
  `floor(n/2)` and `ceil(n/2)`; complete graphs answer `n - 1` directly.
- **Bipartite components** are detected by two-colouring and answered by
  Koenig's theorem: the size of a maximum matching, found with augmenting
  paths (highest-degree left vertices first). This covers trees, forests,
  grids, crowns, and complete bipartite graphs in polynomial time.
- **Denser components** (average degree at least 3) are solved through the
  complement: a minimum vertex cover is the complement of a maximum
  independent set, i.e. a maximum clique in the complement graph. A
  Tomita-style branch and bound over Python integer bitmasks, with greedy
  colouring bounds and greedy independent-set lower bounds from several
  vertex orders, finds it exactly; the answer is `n - alpha`.
- **Sparser non-bipartite components** use branch and bound directly on the
  cover: isolated vertices are dropped, a leaf forces its neighbour into
  the cover, a greedy maximal matching gives a lower bound, a greedy
  max-degree cover gives the initial upper bound, and branching picks a
  maximum-degree vertex (take it, or take all of its neighbours). When
  branching fragments the remaining graph, the pieces are solved
  independently and added, and proven-exact subproblem results are cached
  by remaining vertex mask for reuse.

Every path is exact; the choice between them is purely a speed heuristic
based on component density.
