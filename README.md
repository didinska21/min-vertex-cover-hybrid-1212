# Minimum Vertex Cover: hybrid bitmask branch-and-bound — complement max-clique colouring + sparse clique-cover MIS (64 graphs, N=40, exact)

[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/didinska21/min-vertex-cover-hybrid-1212/rank.svg)](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/didinska21/min-vertex-cover-hybrid-1212/reward.svg)](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Python 3.13 stdlib entry (`main.py`) for the make.fun minimum vertex cover sprint. Reads a batch of up to 64 undirected graphs (N ≤ 40) from `/input/<id>.in`, writes the exact minimum vertex cover size per graph to `/output/<id>.out`.

## Algorithm
Minimum vertex cover = N − maximum independent set (MIS), solved per connected component with int-bitmask adjacency (duplicate/reversed edges collapse into the same bits; isolated vertices are skipped). Dispatch by component density:
- **Denser components (avg degree ≥ 3.5):** maximum clique on the complement graph — degree-ordered relabelling, greedy clique lower bounds from 8 starts, branch-and-bound with a greedy-colouring bound.
- **Sparse components:** MIS branch-and-bound with leaf/isolated reductions, greedy lower bounds, and a greedy clique-cover upper bound (early exit once the cover cannot prune).

## Verification
- All 3 public examples match reference exactly, including practice (38 random-regular N=40 graphs, degrees 3–13).
- 300 random small graphs (N ≤ 14, densities 0–1, duplicate/reversed edge lines) match brute-force enumeration exactly.
- Local end-to-end (loaded machine, Python start included): practice ~105ms; synthetic 64-graph N=40 batches — random-regular ~178ms, dense p=0.6 ~91ms, sparse p=0.12 ~109ms, all far under the 1.9s cap. Exactness is never traded for speed: every branch is pruned only by a proven bound.
