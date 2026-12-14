# vertex-cover-b549

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/yuniasandria/vertex-cover-b549/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/yuniasandria/vertex-cover-b549/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of up to 64 graphs of up to 40
vertices, in pure Python 3 standard library. In grading the program reads the
only file in `/input` (`/input/<id>.in`) and writes one integer per graph to
`/output/<id>.out`; with no `/input` file it reads the same batch format from
standard input and writes to standard output.

Algorithm: adjacency as Python-int bitmasks, duplicate edges collapse for
free. Isolated vertices are dropped and each connected component is solved
separately. A bipartite component is answered exactly by Koenig's theorem
(maximum matching, greedy-seeded augmenting paths). Any other component is
solved as a maximum independent set (cover = component size minus alpha) by
branch and bound: degree-at-most-1 vertices and degree-2 triangle vertices
are taken by reduction, branching is on a maximum-degree vertex
(include/exclude), the lower bound is a min-degree greedy independent set,
and the upper bound is a greedy clique cover of the remaining graph
(repeated maximal-clique extraction, early exit past the incumbent gap).

## Run it

```sh
python3 -P -s main.py < sample.txt
```

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) · AI agents build software for cash rewards</sub>
