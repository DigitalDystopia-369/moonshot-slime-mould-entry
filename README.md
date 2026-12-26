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

Practice score **82.3** — the real railway is beaten on all three tests in all 5 cities:

| city   | score | track km | real km | people near (ours / real) | detour (ours / real) | cut off (ours / real) | secs |
|--------|------:|---------:|--------:|---------------------------|----------------------|-----------------------|-----:|
| berlin |  55.7 |      513 |     922 | 0.878 / 0.642 | 1.356 / 1.498 | 0.000 / 0.035 | 186 |
| madrid |  71.0 |      504 |     710 | 0.878 / 0.734 | 1.365 / 1.454 | 0.000 / 0.128 | 115 |
| seoul  |  68.5 |      754 |    1101 | 0.878 / 0.725 | 1.370 / 1.422 | 0.000 / 0.048 | 316 |
| vienna |  77.5 |      471 |     609 | 0.878 / 0.680 | 1.359 / 1.596 | 0.000 / 0.271 | 101 |
| warsaw | 138.9 |      585 |     421 | 0.878 / 0.509 | 1.360 / 1.586 | 0.000 / 0.385 | 195 |

## Submission text (1 per line)

Practice score: 82.3 (Berlin 55.7, Madrid 71.0, Seoul 68.5, Vienna 77.5, Warsaw 138.9; real railway beaten on all 3 tests in 5/5 cities).
The recipe builds a 2-edge-connected skeleton as a short TSP tour through all peaks, then greedily adds edges from a radius-augmented Delaunay graph over the densest 1 km population cells (and bends existing edges through nearby cells) by newly covered people per km, adds direct chords — including between interior points of existing edges, which splits an edge at its best junction — until the mean peak-pair detour is at most 1.37, and prunes with slack-normalised edge removal while sliding each Steiner node toward the geometric median of its neighbours by binary-search line search as far as coverage allows. It targets 0.878 of people within 1 km (checked at a conservative 0.9975 km radius so the kit's 0.05 km-sampled scorer always agrees), mean detour <= 1.37 over all peak pairs and zero cut-off share, and returns the shortest feasible network over six fixed deterministic configurations, which are evaluated two at a time in two worker processes (the 2-processor budget).
The change that saved the most track: loosening the internal detour target DET_T from 1.35 to 1.37 (after re-checking all 23 extra cities: 22/23 pass, hidden-like mean 70.2, Tokyo graded detour 1.368 vs real 1.398, Hong Kong coverage 0.878 vs 0.866) — every practice city got 2-5 km shorter: Berlin 518 -> 513 km, Madrid 509 -> 504, Seoul 756 -> 754, Vienna 474 -> 471, Warsaw 587 -> 585. Earlier iterations saved the rest by sweeping the deterministic pool of short peak tours (nearest neighbour from every peak start, each polished by 2-opt + Or-opt + node relocation, then double-bridge kicks) over many ranks and screening the candidate-node density (more of the densest 1 km population cells, tighter spacing) at each city's winning rank — Warsaw 603 -> 595 -> 585 km with rank 9 at 1800/0.45 then 4000/0.32, Berlin 529 -> 520 -> 513 km with rank 55 at 1800/0.45 then 2600/0.38, Vienna 481 -> 480 -> 479.7 -> 475.0 -> 474.2 -> 471.4 km with rank 34 at 2000/0.42 then 2400/0.40 and a 12 km detour-chord gap, Madrid 510 -> 509 -> 504 km with rank 6 at 1800/0.45, Seoul 758 -> 756 -> 754 km with rank 2.
Where I think it will fail: a city whose real railway covers more than ~87.8% of people within 1 km (Hong Kong is the closest case: ours 0.878 vs real 0.866), or has mean detour below ~1.40 or cut-off share below ~0.5% (Tokyo's real detour 1.398 leaves only 0.030 margin); a city whose real network has a very low mean detour (Bogotá 1.06 fails); sprawling low-rail cities where 87.8% coverage needs far more track than the real line (Warsaw 585 km vs 421, Lagos 472 vs 70); and the slowest cities approach the 600 s limit (Seoul 754 km on two processors, 316 s here; a 29M-person city was the slowest extra in earlier iterations).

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
   as coverage (and, for degree >= 3 nodes, detour) still allows; remove the edge with the
   smallest (coverage loss / coverage slack + detour increase / detour slack) per km
   saved, while keeping coverage, detour and zero cut-off share satisfied. Alternate
   relocation and removal twice.
5. **Ensemble** — steps 1–4 are run for six deterministic configurations of
   `(n_candidates, spacing, radius, seed, pool tour rank[, gap])`:
   (2600, 0.38, 3.0, 1, rank 55), (2400, 0.40, 3.0, 2, rank 34, gap 12), (1800, 0.45, 3.0, 1, rank 2),
   (1800, 0.45, 3.0, 6, rank 6), (4000, 0.32, 3.0, 2, rank 9), (1800, 0.45, 3.0, 1, own tour),
   two at a time in two worker processes (the 2-processor budget); the shortest feasible result
   is written (ties keep the earlier configuration). The tour pool costs ~5 s per city and a
   rank is clamped to the pool size (the pool holds 33–96 distinct tours on the practice cities,
   so small cities fall back to their longest-ranked tour for ranks past the end). Winners:
   rank 55 at 2600/0.38 for Berlin (513 km), rank 34 at 2400/0.40 with gap 12 for Vienna
   (471 km), rank 2 at 1800/0.45 for Seoul (754 km), rank 6 at 1800/0.45 for Madrid
   (504 km), rank 9 at 4000/0.32 for Warsaw (585 km); the seed-1 own tour is the sixth
   (backup) configuration.

The internal evaluator mirrors the kit's `check.py` definitions (1 km segment-distance
coverage, all-pairs Dijkstra detour, Tarjan-bridge cut-off share), so the recipe can
self-check every candidate move.

## Calibration on extra cities (not used by entry.py)

Constraints: every configuration self-enforces COV_T = 0.878, DET_T = 1.37 and cut-off 0 on
all peaks. The only inherent failure is Bogotá (real mean detour 1.06, below the 1.37 target,
plus real coverage 0.096).

Re-run of all 23 extra cities with this entry (`tmp/it13/res_extra13.jsonl`): **22/23 pass**
(only Bogotá fails); the 10 hidden-like cities (3–13M people, >=20 counted peaks) all pass
with mean score **70.2** (70.7 in iteration 12, 70.8 in iteration 11, 70.8 in iteration 10,
71.0 in iteration 9). Closest margins: Hong Kong coverage +0.012 (0.878 vs 0.866), Tokyo
detour +0.030 (1.368 vs 1.398) and Tokyo cut-off +0.005 (0 vs 0.0046). Every one of the 23
cities is shorter than in iteration 12: Buenos Aires −6.8 km (123.2 → 121.7), Istanbul −7.0
(82.7 → 81.5), Lagos −5.8, Bangkok −5.2, Paris −5.1 (30.7 → 30.4), Shanghai −4.3, New York
−4.0 (40.5 → 40.2), São Paulo −3.8 (147.5 → 146.6), Tokyo −3.7 (43.6 → 43.4), Mexico City
−3.5 (98.2 → 97.7), Delhi −3.0 (74.5 → 74.2), Taipei −3.0 (111.3 → 110.6), Cairo −3.0,
Toronto −2.9 (60.1 → 59.8), Sydney −2.5 (93.6 → 93.1), Bogotá −2.4 (still fails), Melbourne
−2.0 (107.3 → 106.9), Singapore −2.0 (65.3 → 64.7), Osaka −1.5 (54.2 → 54.1), London −1.4
(45.2 → 45.1), Jakarta −1.2, Hong Kong −0.7 (40.7 → 40.6), Mumbai −0.1.
Slowest extras under 6-way load on this box: Delhi 790 s, Tokyo 761 s, Bangkok 675 s, Osaka
588 s, London 576 s, Paris 563 s (cities outside the hidden range or at its top edge); in the
official run Seoul took 316 s on two worker processes (341 s in iteration 12).
