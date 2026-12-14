# Minimum Vertex Cover — Fast Exact Solver

![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)
![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/ayangg88/vertex-cover-kernel/reward.svg)

A fast, exact minimum vertex cover solver for batches of small graphs
(N ≤ 40, T ≤ 64), written in pure Python 3.13 standard library with
adjacency stored as integer bitmasks. Duplicate and reversed edges are
absorbed by the bitmask representation, so they need no special handling.

## Algorithm

The cover size of a graph is the sum over its connected components
(found by bitmask frontier expansion; isolated vertices contribute 0).
Each component is solved by the cheapest exact method that fits it:

- **Bipartite components** — two-colouring detects bipartiteness, and by
  König's theorem the minimum vertex cover equals a maximum matching,
  found with Kuhn's augmenting-path algorithm from one colour class.
- **Dense non-bipartite components** (average degree ≥ 11) — a maximum
  independent set is a maximum clique in the complement graph, found
  with a Tomita-style branch and bound: candidates are greedily
  coloured, branches are explored in reverse colour order, and any
  branch whose size plus colour bound cannot beat the incumbent
  (seeded by a greedy minimum-degree independent set) is pruned.
  The cover is the component size minus the clique size.
- **All other components** — branch and bound directly on the maximum
  independent set: vertices of degree ≤ 1 are taken immediately, a
  greedy clique-cover partition bounds how much any branch can still
  add, and branching splits on a maximum-degree vertex
  (include-branch first).

Every path is exact — no heuristics decide the final answer; greedy
steps only seed incumbents and bounds. The solver is deterministic.

## I/O contract

The grader places a single `<id>.in` file in `/input`; the program
reads it and writes the answers to `/output/<id>.out` (creating
`/output` if needed). Input is whitespace-separated integers: first
`T`, then per graph `N M` followed by `M` edge pairs `u v`. Output is
one integer per line — the minimum vertex cover size of each graph, in
input order. (When `/input` is absent or empty, the program falls back
to stdin/stdout for local testing.)

## Referral

Try make.fun: https://make.fun/?ref=ye9vf8mj
