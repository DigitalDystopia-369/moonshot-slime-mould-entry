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

Practice score **83.2** — the real railway is beaten on all three tests in all 5 cities:

| city   | score | track km | real km | people near (ours / real) | detour (ours / real) | cut off (ours / real) | secs |
|--------|------:|---------:|--------:|---------------------------|----------------------|-----------------------|-----:|
| berlin |  56.4 |      520 |     922 | 0.878 / 0.642 | 1.351 / 1.498 | 0.000 / 0.035 | 192 |
| madrid |  71.6 |      509 |     710 | 0.878 / 0.734 | 1.335 / 1.454 | 0.000 / 0.128 | 114 |
| seoul  |  68.7 |      756 |    1101 | 0.878 / 0.725 | 1.353 / 1.422 | 0.000 / 0.048 | 328 |
| vienna |  78.0 |      475 |     609 | 0.878 / 0.680 | 1.348 / 1.596 | 0.000 / 0.271 | 102 |
| warsaw | 141.2 |      595 |     421 | 0.878 / 0.509 | 1.325 / 1.586 | 0.000 / 0.385 | 184 |

## Submission text (1 per line)

Practice score: 83.2 (Berlin 56.4, Madrid 71.6, Seoul 68.7, Vienna 78.0, Warsaw 141.2; real railway beaten on all 3 tests in 5/5 cities).
The recipe builds a 2-edge-connected skeleton as a short TSP tour through all peaks, then greedily adds edges from a radius-augmented Delaunay graph over the densest 1 km population cells (and bends existing edges through nearby cells) by newly covered people per km, adds direct chords — including between interior points of existing edges, which splits an edge at its best junction — until the mean peak-pair detour is at most 1.35, and prunes with slack-normalised edge removal while sliding each Steiner node toward the geometric median of its neighbours by binary-search line search as far as coverage allows. It targets 0.878 of people within 1 km (checked at a conservative 0.9975 km radius so the kit's 0.05 km-sampled scorer always agrees), mean detour <= 1.35 and zero cut-off share, and returns the shortest feasible network over six fixed deterministic configurations, which are evaluated two at a time in two worker processes (the 2-processor budget).
The change that saved the most track: sweeping the deterministic pool of short peak tours (nearest neighbour from every peak start, each polished by 2-opt + Or-opt + node relocation, then double-bridge kicks) over many ranks and densities instead of using only the shortest tour, and letting the detour chord step join interior points of edges up to 12 km apart for the Vienna configuration — Berlin 529 -> 520 km with pool rank 55, Madrid 510 -> 509 km with rank 6 at 1800/0.45, Seoul 758 -> 756 km with rank 2, Vienna 481 -> 480 -> 479.7 -> 475.0 km with rank 34 at 2000/0.42 and a 12 km chord gap, and Warsaw 603 -> 595 km with rank 9.
Where I think it will fail: a city whose real railway covers more than ~87.8% of people within 1 km (Hong Kong is the closest case: ours 0.878 vs real 0.866), or has mean detour below ~1.38 or cut-off share below ~0.5% (Tokyo's real detour 1.398 leaves only 0.044 margin); a city whose real network has a very low mean detour (Bogotá 1.06 fails); sprawling low-rail cities where 87.8% coverage needs far more track than the real line (Warsaw 595 km vs 421, Lagos 479 vs 70); and the slowest cities approach the 600 s limit (Seoul 756 km on two processors, 328 s here and 403 s in the previous iteration; a 29M-person city was the slowest extra in earlier iterations).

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
   all peak pairs the most per km, until the mean detour is at most `DET_T = 1.35`. Chord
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
   (1800, 0.45, 3.0, 1, rank 55), (2000, 0.42, 3.0, 2, rank 34, gap 12), (1800, 0.45, 3.0, 1, rank 2),
   (1800, 0.45, 3.0, 6, rank 6), (1800, 0.45, 3.0, 2, rank 9), (1800, 0.45, 3.0, 1, own tour),
   two at a time in two worker processes (the 2-processor budget); the shortest feasible result
   is written (ties keep the earlier configuration). The tour pool costs ~5 s per city and a
   rank is clamped to the pool size (the pool holds 33–96 distinct tours on the practice cities,
   so small cities fall back to their longest-ranked tour for ranks past the end). Winners:
   rank 55 for Berlin (520.0 km), rank 34 at 2000/0.42 with gap 12 for Vienna (475.0 km),
   rank 2 for Seoul (755.7 km), rank 6 at 1800/0.45 for Madrid (508.8 km), rank 9 for Warsaw
   (594.7 km); the seed-1 own tour is the sixth (backup) configuration.

The internal evaluator mirrors the kit's `check.py` definitions (1 km segment-distance
coverage, all-pairs Dijkstra detour, Tarjan-bridge cut-off share), so the recipe can
self-check every candidate move.

## Calibration on extra cities (not used by entry.py)

Constraints are unchanged since the iteration that first passed 22/23 extra cities built
with the kit's `city.py`/`city_any.py` (London, Paris, Tokyo, New York, Hong Kong, Osaka,
Taipei, Singapore, Toronto, Sydney, Melbourne, Buenos Aires, Istanbul, Mumbai, Delhi,
Shanghai, Jakarta, Bangkok, Cairo, São Paulo, Mexico City, Bogotá, Lagos) — every
configuration self-enforces COV_T = 0.878, DET_T = 1.35 and cut-off 0 on all peaks. The
only inherent failure is Bogotá (real mean detour 1.06, below the 1.35 target).

Re-run of all 23 extra cities with this entry (`tmp/it10/res_extra10.jsonl`): **22/23 pass**
(only Bogotá fails); the 10 hidden-like cities (3–13M people, >=20 counted peaks) all pass
with mean score **70.8** (71.0 in iteration 9, 71.2 in iteration 8, 71.3 in iteration 6).
Closest margins: Hong Kong coverage +0.012 (0.878 vs 0.866), Tokyo detour +0.045
(1.353 vs 1.398) and Tokyo cut-off +0.005 (0 vs 0.0046). Compared with iteration 9 shorter:
Osaka −11.6 km, Sydney −5.5, Bangkok −4.3, Toronto −3.9, Hong Kong −2.1, Mexico City −2.0,
São Paulo −1.5, Buenos Aires −1.2; longer: Mumbai +8.6, Tokyo +5.9, New York +4.1,
Paris +1.9, Cairo +1.9, Shanghai +0.8, Istanbul +0.6, Jakarta +0.6, Delhi +0.5, Lagos +0.3;
London, Melbourne, Taipei, Singapore and Bogotá are identical.
Slowest extras under 5-way load on this 12-core box: Tokyo 675 s, Delhi 645 s, Bangkok 526 s
(cities outside the hidden range or at its top edge); in the official run Seoul took 317 s on
two worker processes (403 s in iteration 9).
