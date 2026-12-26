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

Practice score **83.7** — the real railway is beaten on all three tests in all 5 cities:

| city   | score | track km | real km | people near (ours / real) | detour (ours / real) | cut off (ours / real) | secs |
|--------|------:|---------:|--------:|---------------------------|----------------------|-----------------------|-----:|
| berlin |  57.4 |      529 |     922 | 0.878 / 0.642 | 1.326 / 1.498 | 0.000 / 0.035 | 147 |
| madrid |  71.8 |      510 |     710 | 0.878 / 0.734 | 1.325 / 1.454 | 0.000 / 0.128 | 87 |
| seoul  |  68.9 |      758 |    1101 | 0.878 / 0.725 | 1.351 / 1.422 | 0.000 / 0.048 | 403 |
| vienna |  79.0 |      481 |     609 | 0.878 / 0.680 | 1.341 / 1.596 | 0.000 / 0.271 | 100 |
| warsaw | 141.2 |      595 |     421 | 0.878 / 0.509 | 1.325 / 1.586 | 0.000 / 0.385 | 157 |

## Submission text (1 per line)

Practice score: 83.7 (Berlin 57.4, Madrid 71.8, Seoul 68.9, Vienna 79.0, Warsaw 141.2; real railway beaten on all 3 tests in 5/5 cities).
The recipe builds a 2-edge-connected skeleton as a short TSP tour through all peaks, then greedily adds edges from a radius-augmented Delaunay graph over the densest 1 km population cells (and bends existing edges through nearby cells) by newly covered people per km, adds direct chords — including between interior points of existing edges, which splits an edge at its best junction — until the mean peak-pair detour is at most 1.35, and prunes with slack-normalised edge removal while sliding each Steiner node toward the geometric median of its neighbours by binary-search line search as far as coverage allows. It targets 0.878 of people within 1 km (checked at a conservative 0.9975 km radius so the kit's 0.05 km-sampled scorer always agrees), mean detour <= 1.35 and zero cut-off share, and returns the shortest feasible network over six fixed deterministic configurations, which are evaluated two at a time in two worker processes (the 2-processor budget).
The change that saved the most track: widening the search over the deterministic pool of short peak tours (nearest neighbour from every peak start, each polished by 2-opt + Or-opt + node relocation, then double-bridge kicks) and letting configurations take deeper pool ranks (clamped to each city's pool size) instead of only the shortest ones — Warsaw 603 -> 595 km (143.1 -> 141.2), Vienna 481 -> 480.6 km; Berlin 529, Madrid 510 and Seoul 758 keep their earlier best configurations.
Where I think it will fail: a city whose real railway covers more than ~87.8% of people within 1 km (Hong Kong is the closest case: ours 0.878 vs real 0.866), or has mean detour below ~1.38 or cut-off share below ~0.5% (Tokyo's real detour 1.398 leaves only 0.044 margin); a city whose real network has a very low mean detour (Bogotá 1.06 fails); sprawling low-rail cities where 87.8% coverage needs far more track than the real line (Warsaw 595 km vs 421, Lagos 487 vs 70); and the slowest cities approach the 600 s limit (Seoul 758 km on two processors, 403 s here; a 29M-person city was the slowest extra in earlier iterations).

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
   existing edges (such a chord splits an edge at its best junction).
4. **Prune** — repeat: shortcut degree-2 Steiner nodes; slide every Steiner node toward
   the geometric median (Weiszfeld) of its neighbours by binary-search line search as far
   as coverage (and, for degree >= 3 nodes, detour) still allows; remove the edge with the
   smallest (coverage loss / coverage slack + detour increase / detour slack) per km
   saved, while keeping coverage, detour and zero cut-off share satisfied. Alternate
   relocation and removal twice.
5. **Ensemble** — steps 1–4 are run for six deterministic configurations of
   `(n_candidates, spacing, radius, seed, pool tour rank)`:
   (1800, 0.45, 3.0, 2, rank 1), (1800, 0.45, 3.0, 2, rank 34), (1800, 0.45, 3.0, 1, own tour),
   (1800, 0.45, 3.0, 2, rank 9), (1800, 0.45, 3.0, 1, rank 0), (2000, 0.42, 3.0, 6, own tour),
   two at a time in two worker processes (the 2-processor budget); the shortest feasible result
   is written (ties keep the earlier configuration). The tour pool costs ~5 s per city and a
   rank is clamped to the pool size (the pool holds 33–96 distinct tours on the practice cities,
   so small cities fall back to their longest-ranked tour for ranks past the end). Winners:
   rank 34 and rank 1 for Vienna (480.6 / 481.0 km), rank 9 and rank 1 for Warsaw (594.7 /
   602.8 km), rank 0 for Berlin (529.1 km), the seed-1 tour for Seoul (758.2 km) and the
   seed-6 tour for Madrid (510.4 km).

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

Re-run of all 23 extra cities with this entry (`tmp/it9/res_extra9.jsonl`): **22/23 pass**
(only Bogotá fails); the 10 hidden-like cities (3–13M people, >=20 counted peaks) all pass
with mean score **71.0** (71.2 in iteration 8, 71.1 in iteration 7, 71.3 in iteration 6).
Closest margins are unchanged from iteration 8: Hong Kong coverage +0.012 (0.878 vs 0.866),
Tokyo detour +0.044 (1.354 vs 1.398) and Tokyo cut-off +0.005 — Hong Kong (291.7 km) and
Tokyo (872.0 km) give identical results. Deeper pool ranks shortened London
−12.7 km, Lagos −6.2, Melbourne −3.5, São Paulo −1.3 and Singapore −0.9; Toronto +2.9 km
(still passes with detour 1.346) and Shanghai +0.4 km; the other 16 cities are identical.
Slowest extras under 5-way load on this 12-core box: Tokyo 648 s, Jakarta 566 s (cities
outside the hidden range or at its top edge); in the official run Seoul took 403 s on two
worker processes (429 s in iteration 8).
