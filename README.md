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

Practice score **80.8** — the real railway is beaten on all three tests in all 5 cities:

| city   | score | track km | real km | people near (ours / real) | detour (ours / real) | cut off (ours / real) | secs |
|--------|------:|---------:|--------:|---------------------------|----------------------|-----------------------|-----:|
| berlin |  54.3 |      501 |     922 | 0.878 / 0.642 | 1.358 / 1.498 | 0.000 / 0.035 | 350 |
| madrid |  69.8 |      496 |     710 | 0.878 / 0.734 | 1.367 / 1.454 | 0.000 / 0.128 | 214 |
| seoul  |  66.8 |      736 |    1101 | 0.878 / 0.725 | 1.374 / 1.422 | 0.000 / 0.048 | 540 |
| vienna |  76.8 |      467 |     609 | 0.878 / 0.680 | 1.358 / 1.596 | 0.000 / 0.271 | 180 |
| warsaw | 136.4 |      574 |     421 | 0.878 / 0.509 | 1.365 / 1.586 | 0.000 / 0.385 | 350 |

## Submission text (1 per line)

Practice score: 80.8 (Berlin 54.3, Madrid 69.8, Seoul 66.8, Vienna 76.8, Warsaw 136.4; real railway beaten on all 3 tests in 5/5 cities).
The recipe builds a 2-edge-connected skeleton as a short TSP tour through all peaks, then greedily adds edges from a radius-augmented Delaunay graph over the densest 1 km population cells (and bends existing edges through nearby cells) by newly covered people per km, adds direct chords — including between interior points of existing edges, which splits an edge at its best junction — until the mean peak-pair detour is at most 1.37, and prunes with slack-normalised edge removal while sliding each Steiner node toward the point that shortens its links the most by binary-search line search as far as coverage allows — straight toward the neighbours' geometric median, and, when that ray is blocked by the coverage wall, along the descent direction rotated by +-11.25 degrees through +-90 degrees (16 directions, full step), keeping the feasible move that shortens the node's total neighbour distance the most (skipped when the straight move already reaches the unconstrained minimum). Finally, a chord exchange: an edge that carries no uniquely covered cell but whose removal would push the mean detour above 1.37 is replaced one-for-one by the shortest candidate chord between existing nodes that keeps coverage, detour and zero cut-off feasible, tried after each relocation round and again after the last prune, with a prune after every exchange (each swap unlocks further removals), and one last relocation -> prune -> chord exchange -> prune round is applied to the winning network. It targets 0.878 of people within 1 km (checked at a conservative 0.9975 km radius so the kit's 0.05 km-sampled scorer always agrees), mean detour <= 1.37 over all peak pairs and zero cut-off share, and returns the shortest feasible network over six fixed deterministic configurations, which are evaluated two at a time in two worker processes (the 2-processor budget).
The change that saved the most track: one last relocation / prune / chord-exchange round on the winning network (iteration 17) — the loop inside each configuration ends with a chord exchange followed by a prune, and the relocation pass after that final exchange still slides Steiner nodes and unlocks a few more edge removals: Berlin 501.2 -> 500.9 km, Madrid 496.2 -> 496.2, Seoul 736.6 -> 735.8, Vienna 467.2 -> 467.2, Warsaw 575.0 -> 574.4 (practice 80.9 -> 80.8; 22/23 extra cities pass, hidden-like mean 69.07). Before that, the detour-chord exchange (iteration 16) — the final network is pinned on both walls (coverage 0.8780 and mean detour <= 1.37) and 52–138 km of it is detour-only track carrying no uniquely covered cell; every such edge whose removal would push the mean detour above 1.37 is swapped one-for-one for a shorter feasible chord between existing nodes (with a prune after each swap, which unlocks further removals): Berlin 502 -> 501 km, Madrid 497 -> 496, Seoul 739 -> 737, Vienna 468 -> 467, Warsaw 577 -> 575 (practice 81.1 -> 80.9; 22/23 extra cities pass, hidden-like mean 69.1). Before that, a finer angular fan for the constrained Steiner-node relocation (iteration 15) — the final network sits exactly on the coverage wall (0.8780), so every straight slide toward the geometric median is cut short; trying the descent direction rotated in 11.25-degree steps (16 directions) and keeping the feasible move that shortens the node's total neighbour distance the most finds more sideways moves than iteration 14's two diagonal directions (and the fan is skipped whenever the straight move already reaches the unconstrained L1 minimum): Berlin 506 -> 502 km, Madrid 498 -> 497, Seoul 742 -> 739, Vienna 469 -> 468, Warsaw 582 -> 577 (practice 81.5 -> 81.1; 22/23 extra cities pass, hidden-like mean 69.1). Before that, making the relocation two-dimensional (iteration 14: Berlin 513 -> 506, Madrid 504 -> 498, Seoul 754 -> 742, Vienna 471 -> 469, Warsaw 585 -> 582; 82.3 -> 81.5) and loosening the internal detour target DET_T from 1.35 to 1.37 (iteration 13: Berlin 518 -> 513, Madrid 509 -> 504, Vienna 474 -> 471, Warsaw 587 -> 585). Earlier iterations saved the rest by sweeping the deterministic pool of short peak tours (nearest neighbour from every peak start, each polished by 2-opt + Or-opt + node relocation, then double-bridge kicks) over many ranks and screening the candidate-node density at each city's winning rank — Warsaw 603 -> 595 -> 585 -> 582 -> 577 km with rank 9 at 1800/0.45 then 4000/0.32, Berlin 529 -> 520 -> 513 -> 506 -> 502 km with rank 55 at 1800/0.45 then 2600/0.38, Vienna 481 -> 480 -> 475.0 -> 474.2 -> 471.4 -> 468.6 -> 467.6 km with rank 34 at 2000/0.42 then 2400/0.40 and a 12 km detour-chord gap, Madrid 510 -> 509 -> 504 -> 498 -> 497 km with rank 6 at 1800/0.45, Seoul 758 -> 756 -> 754 -> 742 -> 739 km with rank 2.
Where I think it will fail: a city whose real railway covers more than ~87.8% of people within 1 km (Hong Kong is the closest case: ours 0.878 vs real 0.866), or has mean detour below ~1.40 or cut-off share below ~0.5% (Tokyo's real detour 1.398 leaves only 0.027 margin); a city whose real network has a very low mean detour (Bogotá 1.06 fails); sprawling low-rail cities where 87.8% coverage needs far more track than the real line (Warsaw 574 km vs 421, Lagos 465 vs 70); and the slowest cities approach the 600 s limit (Seoul 736 km on two processors, 540 s here; a 29M-person city was the slowest extra in earlier iterations).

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
6. **Final round** — after the shortest feasible result of the six configurations is
   compressed, it gets one more `refine_reloc -> prune -> chord_exchange -> prune` round
   (radius 3.0); it is kept only when it is feasible and strictly shorter (iteration 17).
7. **Ensemble** — steps 1–4 are run for six deterministic configurations of
   `(n_candidates, spacing, radius, seed, pool tour rank[, gap])`:
   (2600, 0.38, 3.0, 1, rank 55), (2400, 0.40, 3.0, 2, rank 34, gap 12), (1800, 0.45, 3.0, 1, rank 2),
   (1800, 0.45, 3.0, 6, rank 6), (4000, 0.32, 3.0, 2, rank 9), (1800, 0.45, 3.0, 1, own tour),
   two at a time in two worker processes (the 2-processor budget); the shortest feasible result
   is written (ties keep the earlier configuration). The tour pool costs ~5 s per city and a
   rank is clamped to the pool size (the pool holds 33–96 distinct tours on the practice cities,
   so small cities fall back to their longest-ranked tour for ranks past the end). Winners:
   rank 55 at 2600/0.38 for Berlin (501 km), rank 34 at 2400/0.40 with gap 12 for Vienna
   (467 km), rank 2 at 1800/0.45 for Seoul (736 km), rank 6 at 1800/0.45 for Madrid
   (496 km), rank 9 at 4000/0.32 for Warsaw (574 km); the seed-1 own tour is the sixth
   (backup) configuration.

The internal evaluator mirrors the kit's `check.py` definitions (1 km segment-distance
coverage, all-pairs Dijkstra detour, Tarjan-bridge cut-off share), so the recipe can
self-check every candidate move.

## Calibration on extra cities (not used by entry.py)

Constraints: every configuration self-enforces COV_T = 0.878, DET_T = 1.37 and cut-off 0 on
all peaks. The only inherent failure is Bogotá (real mean detour 1.06, below the 1.37 target,
plus real coverage 0.096).

Re-run of all 23 extra cities with this entry (`tmp/it17/res_extra17.jsonl`, 8 workers, 2317 s):
**22/23 pass** (only Bogotá fails: det 1.4431 vs real 1.0585); the 10 hidden-like cities
(3–13M people, >=20 counted peaks: London, Paris, New York, Toronto, Sydney, Melbourne,
Buenos Aires, Hong Kong, Osaka, Taipei) all pass with mean score **69.07** (it16 69.08,
it15 69.13, it14 69.48, it13 70.25, it12 70.7, it11 70.8, it9 71.0), max 120.0 (Buenos Aires).
Closest margins: Hong Kong coverage +0.012 (0.8781 vs 0.8660), Tokyo detour +0.027
(1.3703 vs 1.3975, cut 0 vs 0.0046). Changed lengths vs it16: Toronto −0.8 km (472.4 → 471.6),
London −0.1 (664.4 → 664.3), Buenos Aires −0.1, Taipei −0.1, everything else equal within
0.05 km; −1.1 km in total. Slowest under 8-way load (16 worker processes on 12 cores):
Tokyo 1634 s, Delhi 1542 s, Osaka 1473 s, Bangkok 1368 s, Shanghai 1349 s, Paris 1206 s
(cities outside the hidden range or at its top edge); in the official practice run Seoul took
540 s on two worker processes (492 s in iteration 16).
