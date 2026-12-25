# Moonshot: beat the slime mould — entry

`entry.py` is a self-contained recipe for the TaskMarket challenge
"Moonshot: beat the slime mould" (kit: https://github.com/LordSecretive/beat-the-slime-mould).

Run it exactly as the kit expects:

```
python entry.py city.json network.json
```

It reads `{"people": [[x, y, people], ...], "peaks": [[x, y], ...]}` and writes
`{"nodes": [[x, y], ...], "links": [[a, b], ...], "peaks": [node of peak 0, ...]}`.
It needs only `numpy`, `scipy` and `networkx` (all installed for the final), reads no
files other than its input, uses no network, and is deterministic (fixed seeds, fixed
step counts, no clocks).

## Practice result (kit `score.py`)

Practice score **96.1** — the real railway is beaten on all three tests in all 5 cities:

| city   | score | track km | real km | people near (ours / real) | detour (ours / real) | cut off (ours / real) | secs |
|--------|------:|---------:|--------:|---------------------------|----------------------|-----------------------|-----:|
| berlin |  67.5 |      623 |     922 | 0.881 / 0.642 | 1.297 / 1.498 | 0.000 / 0.035 | 83 |
| madrid |  83.2 |      591 |     710 | 0.881 / 0.734 | 1.275 / 1.454 | 0.000 / 0.128 | 69 |
| seoul  |  85.6 |      942 |    1101 | 0.881 / 0.725 | 1.300 / 1.422 | 0.000 / 0.048 | 188 |
| vienna |  94.1 |      572 |     609 | 0.882 / 0.680 | 1.297 / 1.596 | 0.000 / 0.271 | 30 |
| warsaw | 150.0 |      727 |     421 | 0.881 / 0.509 | 1.328 / 1.586 | 0.000 / 0.385 | 68 |

(Warsaw passes all three tests but its length ratio is capped at 150.)

## Submission text (1 per line)

Practice score: 96.1 (Berlin 67.5, Madrid 83.2, Seoul 85.6, Vienna 94.1, Warsaw 150.0 capped; real railway beaten on all 3 tests in 5/5 cities).
The recipe builds a 2-edge-connected skeleton as a good TSP tour through all peaks, then greedily threads extra edges (and edge splits) from a Delaunay graph over the densest 1 km population cells, choosing the most newly covered people per km, adds direct chords until the mean network/straight detour is at most 1.30, and prunes with slack-normalised edge removal plus geometric-median relocation of Steiner nodes. It targets 0.88 of people within 1 km, mean detour <= 1.30 and zero cut-off share (no bridge may strand a peak), and returns the shortest feasible network over four fixed deterministic configurations.
The change that saved the most track: replacing a peaks-only Delaunay network (Berlin 946 km at 76.5% coverage) with the constructive greedy that adds dense-cell Delaunay edges and edge splits by newly covered people per km, then prunes — Berlin 623 km at 88% coverage, about 34% less track while covering more people.
Where I think it will fail: a city whose real railway covers more than ~88% of people within 1 km (Hong Kong is the closest case: ours 0.882 vs real 0.866), has mean detour below ~1.34 or cut-off share below ~0.5%; and it will score near 150 on sprawling low-rail cities where covering 88% of people needs far more track than the real network (Warsaw 727 km vs 421 km).

## Method details

1. **Skeleton** — a nearest-neighbour tour over the peaks improved by 2-opt and node
   relocation (several starts). A cycle is 2-edge-connected, so no single break can strand
   a peak.
2. **Coverage** — candidate nodes are the densest 1 km population cells (minimum spacing
   `spacing`, up to `n_candidates`); candidate edges are their Delaunay triangulation.
   Greedily add the candidate edge — or split an existing edge through an inactive
   candidate cell — with the largest gain in people-within-1-km per km of new track,
   until the population share covered reaches `COV_T = 0.8815`.
3. **Detour** — greedily add chords (peak pairs and active Delaunay edges) that reduce the
   mean network/straight distance over all peak pairs the most per km, until the mean
   detour is at most `DET_T = 1.30`.
4. **Prune** — repeat: shortcut degree-2 Steiner nodes; slide each Steiner node to the
   geometric median (Weiszfeld) of its neighbours; remove the edge with the smallest
   (coverage loss / coverage slack + detour increase / detour slack) per km saved, while
   keeping coverage, detour and zero cut-off share satisfied.
5. **Ensemble** — steps 1–4 are run for four deterministic configurations of
   `(n_candidates, spacing, seed)` = (1000, 0.70, 1), (1000, 0.70, 2), (1000, 0.70, 3),
   (800, 0.80, 1); the shortest feasible result is written.

The internal evaluator mirrors the kit's `check.py` definitions (1 km segment-distance
coverage, all-pairs Dijkstra detour, Tarjan-bridge cut-off share), so the recipe can
self-check every candidate move.
