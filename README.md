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

Practice score **90.1** — the real railway is beaten on all three tests in all 5 cities:

| city   | score | track km | real km | people near (ours / real) | detour (ours / real) | cut off (ours / real) | secs |
|--------|------:|---------:|--------:|---------------------------|----------------------|-----------------------|-----:|
| berlin |  62.1 |      572 |     922 | 0.881 / 0.642 | 1.305 / 1.498 | 0.000 / 0.035 | 230 |
| madrid |  75.7 |      538 |     710 | 0.881 / 0.734 | 1.259 / 1.454 | 0.000 / 0.128 | 156 |
| seoul  |  74.4 |      818 |    1101 | 0.881 / 0.725 | 1.299 / 1.422 | 0.000 / 0.048 | 248 |
| vienna |  88.3 |      537 |     609 | 0.881 / 0.680 | 1.298 / 1.596 | 0.000 / 0.271 | 74 |
| warsaw | 150.0 |      639 |     421 | 0.881 / 0.509 | 1.247 / 1.586 | 0.000 / 0.385 | 164 |

(Warsaw passes all three tests but its length ratio is capped at 150.)

## Submission text (1 per line)

Practice score: 90.1 (Berlin 62.1, Madrid 75.7, Seoul 74.4, Vienna 88.3, Warsaw 150.0 capped; real railway beaten on all 3 tests in 5/5 cities).
The recipe builds a 2-edge-connected skeleton as a good TSP tour through all peaks, then greedily adds edges from a radius-augmented Delaunay graph over the densest 1 km population cells (and bends existing edges through nearby cells) by newly covered people per km, adds direct chords until the mean peak-pair detour is at most 1.30, and prunes with slack-normalised edge removal while sliding each Steiner node toward the geometric median of its neighbours by binary-search line search as far as coverage allows. It targets 0.8815 of people within 1 km (checked at a conservative 0.9975 km radius so the kit's 0.05 km-sampled scorer always agrees), mean detour <= 1.30 and zero cut-off share, and returns the shortest feasible network over two fixed deterministic configurations.
The change that saved the most track: replacing the all-or-nothing geometric-median move with a binary-search line-search slide of every Steiner node toward its neighbours' geometric median, and widening the candidate edge set from Delaunay-only to all pairs within 3 km — together about 8-13% less track (Berlin 623 -> 572 km, Madrid 591 -> 537 km, Seoul 942 -> 818 km, Vienna 572 -> 537 km, Warsaw 727 -> 639 km).
Where I think it will fail: a city whose real railway covers more than ~88% of people within 1 km (Hong Kong is the closest case: ours 0.882 vs real 0.866), or has mean detour below ~1.34 or cut-off share below ~0.5%; on extremely sprawling megacities whose candidate cells cannot reach 88% coverage (Bangkok 0.836, Jakarta 0.771) and on sprawling low-rail cities where 88% coverage needs far more track than the real line (Warsaw 639 km vs 421 km).

## Method details

1. **Skeleton** — a nearest-neighbour tour over the peaks improved by 2-opt and node
   relocation (several starts). A cycle is 2-edge-connected, so no single break can strand
   a peak.
2. **Coverage** — candidate nodes are the densest 1 km population cells (minimum spacing
   `spacing`, up to `n_candidates`); candidate edges are their Delaunay triangulation plus
   every pair of nodes within `radius = 3 km`. Greedily add the candidate edge — or bend
   an existing edge through an inactive candidate cell near it — with the largest gain in
   people-within-1-km per km of new track, until the population share covered reaches
   `COV_T = 0.8815`. The coverage test uses a conservative radius of 0.9975 km instead of
   1.0 km so a cell counted here is always within 1 km of the kit's 0.05 km track samples.
3. **Detour** — greedily add chords (peak pairs and active candidate edges) that reduce the
   mean network/straight distance over all peak pairs the most per km, until the mean
   detour is at most `DET_T = 1.30`.
4. **Prune** — repeat: shortcut degree-2 Steiner nodes; slide every Steiner node toward
   the geometric median (Weiszfeld) of its neighbours by binary-search line search as far
   as coverage (and, for degree >= 3 nodes, detour) still allows; remove the edge with the
   smallest (coverage loss / coverage slack + detour increase / detour slack) per km
   saved, while keeping coverage, detour and zero cut-off share satisfied. Alternate
   relocation and removal twice.
5. **Ensemble** — steps 1–4 are run for two deterministic configurations of
   `(n_candidates, spacing, radius, seed)` = (800, 0.80, 3.0, 1) and (1000, 0.70, 3.0, 1);
   the shortest feasible result is written.

The internal evaluator mirrors the kit's `check.py` definitions (1 km segment-distance
coverage, all-pairs Dijkstra detour, Tarjan-bridge cut-off share), so the recipe can
self-check every candidate move.

## Calibration on extra cities (not used by entry.py)

On 23 extra cities built with the kit's `city.py`/`city_any.py` (London, Paris, Tokyo,
New York, Hong Kong, Osaka, Taipei, Singapore, Toronto, Sydney, Melbourne, Buenos Aires,
Istanbul, Mumbai, Delhi, Shanghai, Jakarta, Bangkok, Cairo, São Paulo, Mexico City, Bogotá,
Lagos) the entry passes 22/23 (only Bogotá fails: its real network has mean detour 1.06,
below the 1.30 self-imposed target); the 10 hidden-like cities (3–13M people, >=20 counted
peaks) all pass with mean score 76.2 (previous entry: 84.0), and Hong Kong passes with
coverage 0.8815 vs real 0.8660.
