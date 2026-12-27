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

Practice score **80.9** — the real railway is beaten on all three tests in all 5 cities:

| city   | score | track km | real km | people near (ours / real) | detour (ours / real) | cut off (ours / real) | secs |
|--------|------:|---------:|--------:|---------------------------|----------------------|-----------------------|-----:|
| berlin |  54.3 |      501 |     922 | 0.878 / 0.642 | 1.357 / 1.498 | 0.000 / 0.035 | 291 |
| madrid |  69.8 |      496 |     710 | 0.878 / 0.734 | 1.366 / 1.454 | 0.000 / 0.128 | 193 |
| seoul  |  66.9 |      737 |    1101 | 0.878 / 0.725 | 1.373 / 1.422 | 0.000 / 0.048 | 492 |
| vienna |  76.8 |      467 |     609 | 0.878 / 0.680 | 1.358 / 1.596 | 0.000 / 0.271 | 165 |
| warsaw | 136.5 |      575 |     421 | 0.878 / 0.509 | 1.366 / 1.586 | 0.000 / 0.385 | 316 |

## Submission text (1 per line)

Practice score: 80.9 (Berlin 54.3, Madrid 69.8, Seoul 66.9, Vienna 76.8, Warsaw 136.5; real railway beaten on all 3 tests in 5/5 cities).
The recipe builds a 2-edge-connected skeleton as a short TSP tour through all peaks, then greedily adds edges from a radius-augmented Delaunay graph over the densest 1 km population cells (and bends existing edges through nearby cells) by newly covered people per km, adds direct chords — including between interior points of existing edges, which splits an edge at its best junction — until the mean peak-pair detour is at most 1.37, and prunes with slack-normalised edge removal while sliding each Steiner node toward the point that shortens its links the most by binary-search line search as far as coverage allows — straight toward the neighbours' geometric median, and, when that ray is blocked by the coverage wall, along the descent direction rotated by +-11.25 degrees through +-90 degrees (16 directions, full step), keeping the feasible move that shortens the node's total neighbour distance the most (skipped when the straight move already reaches the unconstrained minimum). Finally, a chord exchange: an edge that carries no uniquely covered cell but whose removal would push the mean detour above 1.37 is replaced one-for-one by the shortest candidate chord between existing nodes that keeps coverage, detour and zero cut-off feasible, tried after each relocation round and again after the last prune, with a prune after every exchange (each swap unlocks further removals). It targets 0.878 of people within 1 km (checked at a conservative 0.9975 km radius so the kit's 0.05 km-sampled scorer always agrees), mean detour <= 1.37 over all peak pairs and zero cut-off share, and returns the shortest feasible network over six fixed deterministic configurations, which are evaluated two at a time in two worker processes (the 2-processor budget).
The change that saved the most track: the detour-chord exchange (iteration 16) — the final network is pinned on both walls (coverage 0.8780 and mean detour <= 1.37) and 52–138 km of it is detour-only track carrying no uniquely covered cell; every such edge whose removal would push the mean detour above 1.37 is swapped one-for-one for a shorter feasible chord between existing nodes (with a prune after each swap, which unlocks further removals): Berlin 502 -> 501 km, Madrid 497 -> 496, Seoul 739 -> 737, Vienna 468 -> 467, Warsaw 577 -> 575 (practice 81.1 -> 80.9; 22/23 extra cities pass, hidden-like mean 69.1). Before that, a finer angular fan for the constrained Steiner-node relocation (iteration 15) — the final network sits exactly on the coverage wall (0.8780), so every straight slide toward the geometric median is cut short; trying the descent direction rotated in 11.25-degree steps (16 directions) and keeping the feasible move that shortens the node's total neighbour distance the most finds more sideways moves than iteration 14's two diagonal directions (and the fan is skipped whenever the straight move already reaches the unconstrained L1 minimum): Berlin 506 -> 502 km, Madrid 498 -> 497, Seoul 742 -> 739, Vienna 469 -> 468, Warsaw 582 -> 577 (practice 81.5 -> 81.1; 22/23 extra cities pass, hidden-like mean 69.1). Before that, making the relocation two-dimensional (iteration 14: Berlin 513 -> 506, Madrid 504 -> 498, Seoul 754 -> 742, Vienna 471 -> 469, Warsaw 585 -> 582; 82.3 -> 81.5) and loosening the internal detour target DET_T from 1.35 to 1.37 (iteration 13: Berlin 518 -> 513, Madrid 509 -> 504, Vienna 474 -> 471, Warsaw 587 -> 585). Earlier iterations saved the rest by sweeping the deterministic pool of short peak tours (nearest neighbour from every peak start, each polished by 2-opt + Or-opt + node relocation, then double-bridge kicks) over many ranks and screening the candidate-node density at each city's winning rank — Warsaw 603 -> 595 -> 585 -> 582 -> 577 km with rank 9 at 1800/0.45 then 4000/0.32, Berlin 529 -> 520 -> 513 -> 506 -> 502 km with rank 55 at 1800/0.45 then 2600/0.38, Vienna 481 -> 480 -> 475.0 -> 474.2 -> 471.4 -> 468.6 -> 467.6 km with rank 34 at 2000/0.42 then 2400/0.40 and a 12 km detour-chord gap, Madrid 510 -> 509 -> 504 -> 498 -> 497 km with rank 6 at 1800/0.45, Seoul 758 -> 756 -> 754 -> 742 -> 739 km with rank 2.
Where I think it will fail: a city whose real railway covers more than ~87.8% of people within 1 km (Hong Kong is the closest case: ours 0.878 vs real 0.866), or has mean detour below ~1.40 or cut-off share below ~0.5% (Tokyo's real detour 1.398 leaves only 0.028 margin); a city whose real network has a very low mean detour (Bogotá 1.06 fails); sprawling low-rail cities where 87.8% coverage needs far more track than the real line (Warsaw 575 km vs 421, Lagos 465 vs 70); and the slowest cities approach the 600 s limit (Seoul 737 km on two processors, 492 s here; a 29M-person city was the slowest extra in earlier iterations).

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
   +-11.25, +-22.5, +-33.75, +-45, +-56.25, +-67.5, +-78.75 and +-90 degrees (16 directions,
   full step), keeping the feasible move that shortens the node's total neighbour distance
   the most (the fan is skipped when the straight move reaches the unconstrained L1 minimum);
   remove the
   edge with the smallest (coverage loss / coverage slack + detour increase / detour slack)
   per km saved, while keeping coverage, detour and zero cut-off share satisfied. Alternate
   relocation and removal twice.
5. **Chord exchange** — after each relocation+prune round (and again after the last one):
   every edge that carries no uniquely covered cell but whose removal would push the mean
   detour above `DET_T` (a detour-blocked edge) is tried for a one-for-one swap with the
   shortest candidate chord `f` joining two existing nodes for which the exact mean detour
   of `E - e + f` stays <= `DET_T`; swaps are tried best-first and accepted only when the
   full feasibility test (coverage, detour, cut-off) holds, then a prune picks up the
   removals the swap unlocked. Repeats until no swap improves.
6. **Ensemble** — steps 1–4 are run for six deterministic configurations of
   `(n_candidates, spacing, radius, seed, pool tour rank[, gap])`:
   (2600, 0.38, 3.0, 1, rank 55), (2400, 0.40, 3.0, 2, rank 34, gap 12), (1800, 0.45, 3.0, 1, rank 2),
   (1800, 0.45, 3.0, 6, rank 6), (4000, 0.32, 3.0, 2, rank 9), (1800, 0.45, 3.0, 1, own tour),
   two at a time in two worker processes (the 2-processor budget); the shortest feasible result
   is written (ties keep the earlier configuration). The tour pool costs ~5 s per city and a
   rank is clamped to the pool size (the pool holds 33–96 distinct tours on the practice cities,
   so small cities fall back to their longest-ranked tour for ranks past the end). Winners:
   rank 55 at 2600/0.38 for Berlin (501 km), rank 34 at 2400/0.40 with gap 12 for Vienna
   (467 km), rank 2 at 1800/0.45 for Seoul (737 km), rank 6 at 1800/0.45 for Madrid
   (496 km), rank 9 at 4000/0.32 for Warsaw (575 km); the seed-1 own tour is the sixth
   (backup) configuration.

The internal evaluator mirrors the kit's `check.py` definitions (1 km segment-distance
coverage, all-pairs Dijkstra detour, Tarjan-bridge cut-off share), so the recipe can
self-check every candidate move.

## Calibration on extra cities (not used by entry.py)

Constraints: every configuration self-enforces COV_T = 0.878, DET_T = 1.37 and cut-off 0 on
all peaks. The only inherent failure is Bogotá (real mean detour 1.06, below the 1.37 target,
plus real coverage 0.096).

Re-run of all 23 extra cities with this entry (`tmp/it15/res_extra15.jsonl`): **22/23 pass**
(only Bogotá fails); the 10 hidden-like cities (3–13M people, >=20 counted peaks) all pass
with mean score **69.1** (69.48 in iteration 14, 70.25 in iteration 13, 70.7 in iteration 12,
70.8 in iteration 11, 71.0 in iteration 9). Closest margins: Hong Kong coverage +0.012
(0.8781 vs 0.866), Tokyo detour +0.031 (1.366 vs 1.398) and Tokyo cut-off +0.005 (0 vs 0.0046).
Every one of the 23 cities is shorter except Singapore (+0.5 km, 204.5 → 205.0), −65.8 km in
total: Tokyo −8.6 (42.9 → 42.5), London −7.8 (44.3 → 43.8), New York −5.4 (39.7 → 39.4),
Lagos −4.5, Melbourne −4.2 (105.9 → 105.1), Istanbul −4.0 (80.6 → 79.9), Delhi −3.6,
Osaka −3.5 (53.4 → 53.1), Paris −3.3 (30.1 → 29.9), Toronto −3.1 (58.9 → 58.5),
Shanghai −3.0 (77.0 → 76.6), Buenos Aires −2.4 (120.5 → 120.0), São Paulo −2.4
(145.2 → 144.6), Mexico City −2.2 (96.3 → 96.0), Bangkok −1.8, Cairo −1.8, Taipei −1.2
(109.5 → 109.2), Sydney −1.1 (92.1 → 91.9), Mumbai −0.9 (57.5 → 57.4), Jakarta −0.7,
Bogotá −0.6 (still fails), Hong Kong −0.2 (40.4), plus Singapore +0.5.
Slowest extras under 9-way load on this box: Tokyo 1810 s, Delhi 1609 s, Osaka 1452 s,
Bangkok 1425 s, Shanghai 1383 s, London 1375 s (cities outside the hidden range or at its
top edge); in the official run Seoul took 458 s on two worker processes (381 s in
iteration 14).
