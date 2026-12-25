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

Practice score **86.3** — the real railway is beaten on all three tests in all 5 cities:

| city   | score | track km | real km | people near (ours / real) | detour (ours / real) | cut off (ours / real) | secs |
|--------|------:|---------:|--------:|---------------------------|----------------------|-----------------------|-----:|
| berlin |  58.9 |      543 |     922 | 0.878 / 0.642 | 1.344 / 1.498 | 0.000 / 0.035 | 177 |
| madrid |  72.3 |      513 |     710 | 0.878 / 0.734 | 1.336 / 1.454 | 0.000 / 0.128 | 137 |
| seoul  |  71.7 |      789 |    1101 | 0.878 / 0.725 | 1.345 / 1.422 | 0.000 / 0.048 | 300 |
| vienna |  82.0 |      499 |     609 | 0.878 / 0.680 | 1.338 / 1.596 | 0.000 / 0.271 | 145 |
| warsaw | 146.7 |      618 |     421 | 0.878 / 0.509 | 1.292 / 1.586 | 0.000 / 0.385 | 164 |

## Submission text (1 per line)

Practice score: 86.3 (Berlin 58.9, Madrid 72.3, Seoul 71.7, Vienna 82.0, Warsaw 146.7; real railway beaten on all 3 tests in 5/5 cities).
The recipe builds a 2-edge-connected skeleton as a good TSP tour through all peaks, then greedily adds edges from a radius-augmented Delaunay graph over the densest 1 km population cells (and bends existing edges through nearby cells) by newly covered people per km, adds direct chords — now also between interior points of existing edges, which splits an edge at its best junction — until the mean peak-pair detour is at most 1.35, and prunes with slack-normalised edge removal while sliding each Steiner node toward the geometric median of its neighbours by binary-search line search as far as coverage allows. It targets 0.878 of people within 1 km (checked at a conservative 0.9975 km radius so the kit's 0.05 km-sampled scorer always agrees), mean detour <= 1.35 and zero cut-off share, and returns the shortest feasible network over two fixed deterministic configurations.
The change that saved the most track: allowing detour chords to end at interior points of existing edges (splitting an edge at the best junction) and running the same algorithm with denser candidate sets (1200 candidates at 0.60 km spacing and 1500 at 0.50 km, up from 800/0.80 and 1000/0.70) — cutting every practice city again (Berlin 555 -> 543 km, Madrid 522 -> 513, Seoul 790 -> 789, Vienna 513 -> 499, Warsaw 623 -> 618).
Where I think it will fail: a city whose real railway covers more than ~87.8% of people within 1 km (Hong Kong is the closest case: ours 0.878 vs real 0.866), or has mean detour below ~1.38 or cut-off share below ~0.5% (Tokyo's real detour 1.398 leaves only 0.044 margin); a city whose real network has a very low mean detour (Bogotá 1.06 fails); sprawling low-rail cities where 87.8% coverage needs far more track than the real line (Warsaw 618 km vs 421 km, Lagos 487 vs 70); and the slowest cities approach the 600 s limit (Delhi 528 s on a 12-core machine under load).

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
5. **Ensemble** — steps 1–4 are run for two deterministic configurations of
   `(n_candidates, spacing, radius, seed)` = (1200, 0.60, 3.0, 1) and (1500, 0.50, 3.0, 1);
   the shortest feasible result is written.

The internal evaluator mirrors the kit's `check.py` definitions (1 km segment-distance
coverage, all-pairs Dijkstra detour, Tarjan-bridge cut-off share), so the recipe can
self-check every candidate move.

## Calibration on extra cities (not used by entry.py)

On 23 extra cities built with the kit's `city.py`/`city_any.py` (London, Paris, Tokyo,
New York, Hong Kong, Osaka, Taipei, Singapore, Toronto, Sydney, Melbourne, Buenos Aires,
Istanbul, Mumbai, Delhi, Shanghai, Jakarta, Bangkok, Cairo, São Paulo, Mexico City, Bogotá,
Lagos) the entry passes 22/23 (only Bogotá fails: its real network has mean detour 1.06,
below the 1.35 self-imposed target); the 10 hidden-like cities (3–13M people, >=20 counted
peaks) all pass with mean score 71.9 (previous entry: 73.1; two entries ago: 76.2), and
Hong Kong passes with coverage 0.8780 vs real 0.8660. Jakarta now reaches the coverage
target (0.878, was 0.771). The closest margins across all passing extra cities are
Hong Kong coverage (+0.012), Tokyo detour (1.353 vs real 1.398, +0.044) and Tokyo cut-off
(+0.005); all 23 were re-scored with the kit `check.py`.
