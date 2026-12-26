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
step counts, no clocks). Its configurations are run two at a time in two worker
processes (the 2-processor budget); if a process pool cannot start it runs them
sequentially with the same answer.

## Practice result (kit `score.py`)

Practice score **84.6** — the real railway is beaten on all three tests in all 5 cities:

| city   | score | track km | real km | people near (ours / real) | detour (ours / real) | cut off (ours / real) | secs |
|--------|------:|---------:|--------:|---------------------------|----------------------|-----------------------|-----:|
| berlin |  57.8 |      533 |     922 | 0.878 / 0.642 | 1.354 / 1.498 | 0.000 / 0.035 | 171 |
| madrid |  71.8 |      510 |     710 | 0.878 / 0.734 | 1.325 / 1.454 | 0.000 / 0.128 | 82 |
| seoul  |  68.9 |      758 |    1101 | 0.878 / 0.725 | 1.351 / 1.422 | 0.000 / 0.048 | 449 |
| vienna |  80.3 |      488 |     609 | 0.878 / 0.680 | 1.351 / 1.596 | 0.000 / 0.271 | 90 |
| warsaw | 144.4 |      608 |     421 | 0.878 / 0.509 | 1.334 / 1.586 | 0.000 / 0.385 | 158 |

## Submission text (1 per line)

Practice score: 84.6 (Berlin 57.8, Madrid 71.8, Seoul 68.9, Vienna 80.3, Warsaw 144.4; real railway beaten on all 3 tests in 5/5 cities).
The recipe builds a 2-edge-connected skeleton as a good TSP tour through all peaks, then greedily adds edges from a radius-augmented Delaunay graph over the densest 1 km population cells (and bends existing edges through nearby cells) by newly covered people per km, adds direct chords — including between interior points of existing edges, which splits an edge at its best junction — until the mean peak-pair detour is at most 1.35, and prunes with slack-normalised edge removal while sliding each Steiner node toward the geometric median of its neighbours by binary-search line search as far as coverage allows. It targets 0.878 of people within 1 km (checked at a conservative 0.9975 km radius so the kit's 0.05 km-sampled scorer always agrees), mean detour <= 1.35 and zero cut-off share, and returns the shortest feasible network over six fixed deterministic configurations, which are evaluated two at a time in two worker processes (the 2-processor budget).
The change that saved the most track: two more deterministic configurations of the same recipe with TSP seed 6 — (1800 candidates, 0.45 km spacing, seed 6) and (2000, 0.42, seed 6) — plus exact speedups (cheaper vectorised edge-coverage masks, batched candidate masks, compressing the network to its used nodes before pruning, and skipping re-tests of edges a monotone feasibility argument already rules out): Warsaw 614 -> 608 km, Berlin 537 -> 533, Madrid 514 -> 510; Vienna 488 and Seoul 758 unchanged.
Where I think it will fail: a city whose real railway covers more than ~87.8% of people within 1 km (Hong Kong is the closest case: ours 0.878 vs real 0.866), or has mean detour below ~1.38 or cut-off share below ~0.5% (Tokyo's real detour 1.398 leaves only 0.044 margin); a city whose real network has a very low mean detour (Bogotá 1.06 fails); sprawling low-rail cities where 87.8% coverage needs far more track than the real line (Warsaw 608 km vs 421 km, Lagos 487 vs 70); and the slowest cities approach the 600 s limit (Seoul 758 km on two processors; Delhi 29M people is the slowest extra city).

## Method details

1. **Skeleton** — a nearest-neighbour tour over the peaks improved by 2-opt and node
   relocation (several starts). A cycle is 2-edge-connected, so no single break can strand
   a peak.
2. **Coverage** — candidate nodes are the densest 1 km population cells (minimum spacing
   `spacing`, up to `n_candidates`); candidate edges are their Delaunay triangulation plus
   every pair of nodes within `radius = 3 km`. Greedily add the candidate edge — or bend
   an existing edge through an inactive candidate cell near it — with the largest gain in
   people-within-1-km per km of new track, until the population share covered reaches
   `COV_T = 0.878`. The coverage test uses a conservative radius of 0.9975 km instead of
   1.0 km so a cell counted here is always within 1 km of the kit's 0.05 km track samples.
3. **Detour** — greedily add chords that reduce the mean network/straight distance over
   all peak pairs the most per km, until the mean detour is at most `DET_T = 1.35`. Chord
   candidates are peak pairs, active candidate edges, and pairs of interior points on
   existing edges (such a chord splits an edge at its best junction).
4. **Prune** — repeat: shortcut degree-2 Steiner nodes; slide every Steiner node toward
   the geometric median (Weiszfeld) of its neighbours by binary-search line search as far
   as coverage (and, for degree >= 3 nodes, detour) still allows; remove the edge with the
   smallest (coverage loss / coverage slack + detour increase / detour slack) per km
   saved, while keeping coverage, detour and zero cut-off share satisfied. Alternate
   relocation and removal twice.
5. **Ensemble** — steps 1–4 are run for six deterministic configurations of
   `(n_candidates, spacing, radius, seed)` = (1500, 0.55, 3.0, 2), (1800, 0.45, 3.0, 1),
   (1800, 0.45, 3.0, 2), (1800, 0.45, 3.0, 3), (1800, 0.45, 3.0, 6) and (2000, 0.42, 3.0, 6),
   two at a time in two worker processes (the 2-processor budget); the shortest feasible result
   is written (ties keep the earlier configuration).

The internal evaluator mirrors the kit's `check.py` definitions (1 km segment-distance
coverage, all-pairs Dijkstra detour, Tarjan-bridge cut-off share), so the recipe can
self-check every candidate move.

## Calibration on extra cities (not used by entry.py)

Constraints are unchanged since the iteration that first passed 22/23 extra cities built
with the kit's `city.py`/`city_any.py` (London, Paris, Tokyo, New York, Hong Kong, Osaka,
Taipei, Singapore, Toronto, Sydney, Melbourne, Buenos Aires, Istanbul, Mumbai, Delhi,
Shanghai, Jakarta, Bangkok, Cairo, São Paulo, Mexico City, Bogotá, Lagos) — every
configuration self-enforces COV_T = 0.878, DET_T = 1.35 and cut-off 0 on all peaks. The
only inherent failure is Bogotá (real mean detour 1.06, below the 1.35 target). Re-run
with this iteration's entry (`tmp/it7/res_extra7.jsonl`): 22/23 pass; the 10 hidden-like
cities (3–13M people, >=20 counted peaks) all pass with mean score **71.1** (71.3 in
iteration 6, 71.9 in iteration 4, 73.1 in iteration 3). Closest margins: Hong Kong coverage +0.012
(0.878 vs 0.866), Tokyo detour +0.044 (1.354 vs 1.398) and Tokyo cut-off +0.005.
No extra city is longer than in iteration 6 (Hong Kong 300.5 -> 291.7 km, Tokyo 888 -> 872,
Mumbai 375 -> 360, Paris 633 -> 626, New York 646 -> 641).
