# Moonshot: beat the slime mould — entry

`entry.py` is a self-contained recipe for the TaskMarket challenge
"Moonshot: beat the slime mould" (kit: https://github.com/LordSecretive/beat-the-slime-mould).

Run it exactly as the kit expects:

```
python entry.py city.json network.json
```

It reads `{"people": [[x, y, people], ...], "peaks": [[x, y], ...]}` and writes
`{"nodes": [[x, y], ...], "links": [[a, b], ...], "peaks": [node of peak 0, ...]}`.
It needs only `numpy` and `scipy` (both installed for the final), reads no
files other than its input, uses no network, and is deterministic (fixed seeds, fixed
step counts, no clocks). Its configurations are run two at a time in two worker
processes (the 2-processor budget); if a process pool cannot start it runs them
sequentially with the same answer.

## Practice result (kit `score.py`)

Practice score **81.5** — the real railway is beaten on all three tests in all 5 cities:

| city   | score | track km | real km | people near (ours / real) | detour (ours / real) | cut off (ours / real) | secs |
|--------|------:|---------:|--------:|---------------------------|----------------------|-----------------------|-----:|
| berlin |  54.9 |      506 |     922 | 0.878 / 0.642 | 1.357 / 1.498 | 0.000 / 0.035 | 232 |
| madrid |  70.2 |      498 |     710 | 0.878 / 0.734 | 1.368 / 1.454 | 0.000 / 0.128 | 151 |
| seoul  |  67.4 |      742 |    1101 | 0.878 / 0.725 | 1.375 / 1.422 | 0.000 / 0.048 | 381 |
| vienna |  77.0 |      469 |     609 | 0.878 / 0.680 | 1.358 / 1.596 | 0.000 / 0.271 | 130 |
| warsaw | 138.1 |      582 |     421 | 0.878 / 0.509 | 1.350 / 1.586 | 0.000 / 0.385 | 252 |

## Submission text (1 per line)

Practice score: 81.5 (Berlin 54.9, Madrid 70.2, Seoul 67.4, Vienna 77.0, Warsaw 138.1; real railway beaten on all 3 tests in 5/5 cities).
The recipe builds a 2-edge-connected skeleton as a short TSP tour through all peaks, then greedily adds edges from a radius-augmented Delaunay graph over the densest 1 km population cells (and bends existing edges through nearby cells) by newly covered people per km, adds direct chords — including between interior points of existing edges, which splits an edge at its best junction — until the mean peak-pair detour is at most 1.37, and prunes with slack-normalised edge removal while sliding each Steiner node toward the point that shortens its links the most by binary-search line search as far as coverage allows — straight toward the neighbours' geometric median, and, when that ray is blocked by the coverage wall, along the descent direction rotated by +-45 and +-90 degrees at two step scales, keeping the feasible move that shortens the node's total neighbour distance the most. It targets 0.878 of people within 1 km (checked at a conservative 0.9975 km radius so the kit's 0.05 km-sampled scorer always agrees), mean detour <= 1.37 over all peak pairs and zero cut-off share, and returns the shortest feasible network over six fixed deterministic configurations, which are evaluated two at a time in two worker processes (the 2-processor budget).
The change that saved the most track: making the constrained Steiner-node relocation two-dimensional (iteration 14) — the final network sits exactly on the coverage wall (0.8780), so every straight slide toward the geometric median is cut short, and trying the rotated descent directions finds feasible sideways moves: Berlin 513 -> 506 km, Madrid 504 -> 498, Seoul 754 -> 742, Vienna 471 -> 469, Warsaw 585 -> 582 (practice 82.3 -> 81.5; all 23 extra cities shorter, hidden-like mean 69.5). Second: loosening the internal detour target DET_T from 1.35 to 1.37 (iteration 13: Berlin 518 -> 513, Madrid 509 -> 504, Vienna 474 -> 471, Warsaw 587 -> 585). Earlier iterations saved the rest by sweeping the deterministic pool of short peak tours (nearest neighbour from every peak start, each polished by 2-opt + Or-opt + node relocation, then double-bridge kicks) over many ranks and screening the candidate-node density at each city's winning rank — Warsaw 603 -> 595 -> 585 -> 582 km with rank 9 at 1800/0.45 then 4000/0.32, Berlin 529 -> 520 -> 513 -> 506 km with rank 55 at 1800/0.45 then 2600/0.38, Vienna 481 -> 480 -> 475.0 -> 474.2 -> 471.4 -> 468.6 km with rank 34 at 2000/0.42 then 2400/0.40 and a 12 km detour-chord gap, Madrid 510 -> 509 -> 504 -> 498 km with rank 6 at 1800/0.45, Seoul 758 -> 756 -> 754 -> 742 km with rank 2.
Where I think it will fail: a city whose real railway covers more than ~87.8% of people within 1 km (Hong Kong is the closest case: ours 0.878 vs real 0.866), or has mean detour below ~1.40 or cut-off share below ~0.5% (Tokyo's real detour 1.398 leaves only 0.028 margin); a city whose real network has a very low mean detour (Bogotá 1.06 fails); sprawling low-rail cities where 87.8% coverage needs far more track than the real line (Warsaw 582 km vs 421, Lagos 470 vs 70); and the slowest cities approach the 600 s limit (Seoul 742 km on two processors, 381 s here; a 29M-person city was the slowest extra in earlier iterations).

## Method details

1. **Skeleton** — a tour over the peaks (a cycle is 2-edge-connected, so no single break can
   strand a peak). Tours come from a deterministic pool: a nearest-neighbour tour from every
   peak start, each polished by 2-opt + Or-opt (segments of 1–3 nodes) + node relocation
   until no move improves it, then 400 double-bridge kicks; distinct tours are ranked by
   length. A configuration either takes a ranked pool tour or its own seed TSP tour.
2. **Coverage** — candidate nodes are the densest 1 km population cells (minimum spacing
   `spacing`, up to `n_candidates`); candidate edges are their Delaunay triangulation plus
   every pair of nodes within `radius = 3 km`. Greedily add the candidate edge — or bend
   an existing edge through an inactive candidate cell near it — with the largest gain in
   people-within-1-km per km of new track, until the population share covered reaches
   `COV_T = 0.878`. The coverage test uses a conservative radius of 0.9975 km instead of
   1.0 km so a cell counted here is always within 1 km of the kit's 0.05 km track samples.
3. **Detour** — greedily add chords that reduce the mean network/straight distance over
   all peak pairs the most per km, until the mean detour is at most `DET_T = 1.37`. Chord
   candidates are peak pairs, active candidate edges, and pairs of interior points on
   existing edges (such a chord splits an edge at its best junction). An optional per-config
   `gap_km` (default 4.0) caps how far apart the two edges of an interior chord may be;
   the Vienna configuration uses 12 km.
4. **Prune** — repeat: shortcut degree-2 Steiner nodes; slide every Steiner node toward
   the geometric median (Weiszfeld) of its neighbours by binary-search line search as far
   as coverage (and, for degree >= 3 nodes, detour) still allows — and, when that straight
   ray is blocked by the coverage wall, also try the steepest-descent direction rotated by
   +-45 and +-90 degrees at two step scales (0.5 and 1.0 of the median distance), keeping
   the feasible move that shortens the node's total neighbour distance the most; remove the
   edge with the smallest (coverage loss / coverage slack + detour increase / detour slack)
   per km saved, while keeping coverage, detour and zero cut-off share satisfied. Alternate
   relocation and removal twice.
5. **Ensemble** — steps 1–4 are run for six deterministic configurations of
   `(n_candidates, spacing, radius, seed, pool tour rank[, gap])`:
   (2600, 0.38, 3.0, 1, rank 55), (2400, 0.40, 3.0, 2, rank 34, gap 12), (1800, 0.45, 3.0, 1, rank 2),
   (1800, 0.45, 3.0, 6, rank 6), (4000, 0.32, 3.0, 2, rank 9), (1800, 0.45, 3.0, 1, own tour),
   two at a time in two worker processes (the 2-processor budget); the shortest feasible result
   is written (ties keep the earlier configuration). The tour pool costs ~5 s per city and a
   rank is clamped to the pool size (the pool holds 33–96 distinct tours on the practice cities,
   so small cities fall back to their longest-ranked tour for ranks past the end). Winners:
   rank 55 at 2600/0.38 for Berlin (506 km), rank 34 at 2400/0.40 with gap 12 for Vienna
   (469 km), rank 2 at 1800/0.45 for Seoul (742 km), rank 6 at 1800/0.45 for Madrid
   (498 km), rank 9 at 4000/0.32 for Warsaw (582 km); the seed-1 own tour is the sixth
   (backup) configuration.

The internal evaluator mirrors the kit's `check.py` definitions (1 km segment-distance
coverage, all-pairs Dijkstra detour, Tarjan-bridge cut-off share), so the recipe can
self-check every candidate move.

## Calibration on extra cities (not used by entry.py)

Constraints: every configuration self-enforces COV_T = 0.878, DET_T = 1.37 and cut-off 0 on
all peaks. The only inherent failure is Bogotá (real mean detour 1.06, below the 1.37 target,
plus real coverage 0.096).

Re-run of all 23 extra cities with this entry (`tmp/it14/res_extra14.jsonl`): **22/23 pass**
(only Bogotá fails); the 10 hidden-like cities (3–13M people, >=20 counted peaks) all pass
with mean score **69.5** (70.25 in iteration 13, 70.7 in iteration 12, 70.8 in iteration 11,
71.0 in iteration 9). Closest margins: Hong Kong coverage +0.012 (0.878 vs 0.866), Tokyo
detour +0.028 (1.369 vs 1.398) and Tokyo cut-off +0.005 (0 vs 0.0046). Every one of the 23
cities is shorter than in iteration 13 (129 km less track in total): London −11.9 km
(45.1 → 44.3), Tokyo −9.0 (43.4 → 42.9), Osaka −9.1 (54.1 → 53.4), Mexico City −8.8
(97.7 → 96.3), New York −8.2 (40.2 → 39.7), Paris −7.8 (30.4 → 30.1), Delhi −7.4
(74.2 → 73.5), Toronto −7.2 (59.8 → 58.9), Shanghai −6.8 (77.7 → 77.0), São Paulo −6.2
(146.6 → 145.2), Bogotá −5.7 (still fails), Buenos Aires −5.6 (121.7 → 120.5), Melbourne
−5.2, Istanbul −5.2 (81.5 → 80.6), Sydney −4.6 (93.1 → 92.1), Taipei −4.4 (110.6 → 109.5),
Jakarta −3.9, Cairo −3.6, Bangkok −3.4, Lagos −2.2, Mumbai −1.6, Hong Kong −1.3
(40.6 → 40.4), Singapore −0.3 (64.7 → 64.6).
Slowest extras under 7-way load on this box: Tokyo 1132 s, Delhi 1043 s, Bangkok 953 s,
London 833 s, Paris 803 s, Jakarta 787 s (cities outside the hidden range or at its top
edge); in the official run Seoul took 381 s on two worker processes (316 s in iteration 13).
