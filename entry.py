"""Beat the slime mould - entry.py.

Reads city.json (people + peaks), writes network.json (nodes, links, peaks).

Recipe
------
1. Span all peaks with a short 2-edge-connected skeleton: an improved nearest-neighbour
   2-opt/relocate TSP tour over the peaks (a cycle is bridgeless, so no peak can be cut off).
2. Cover people: candidate nodes are the densest 1 km population cells (spread by a minimum
   spacing); candidate edges are their Delaunay triangulation. Greedily add the edge (or split
   an existing edge through a candidate cell) with the most newly covered people per km of
   track, until the population share within 1 km of track reaches COV_T.
3. Direct trips: greedily add straight chords between active nodes that reduce the mean
   network/straight detour over all peak pairs the most per km, until detour <= DET_T.
4. Prune: repeatedly (a) shortcut degree-2 Steiner nodes, (b) slide Steiner nodes to the
   geometric median of their neighbours, (c) remove the edge with the smallest
   slack-normalised harm per km saved while keeping all constraints.
5. Run several deterministic candidate configurations (spacing/seed) and keep the shortest
   feasible network.

All arithmetic is deterministic (fixed seeds, fixed step counts, no clocks).
"""
import sys, json, math
import numpy as np
from scipy.spatial import Delaunay
from scipy.spatial.distance import cdist
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra

COV_T = 0.8815     # target share of people within 1 km of track
DET_T = 1.30       # target mean detour over all peak pairs
CUT_T = 0.0        # target cut-off share (no bridge may strand a peak)
EPS = 1e-9

CONFIGS = [
    # (n_candidates, spacing_km, seed, use_splits)
    (1000, 0.70, 1, True),
    (1000, 0.70, 2, True),
    (1000, 0.70, 3, True),
    (800, 0.80, 1, True),
]


# ----------------------------------------------------------------------------------------------
# fast evaluator (same definitions as the kit's check.py)
# ----------------------------------------------------------------------------------------------
class Net:
    def __init__(self, X, P):
        self.X = np.asarray(X, float)
        self.px = self.X[:, :2]
        self.pw = self.X[:, 2]
        self.tot = float(self.pw.sum())
        self.P = np.asarray(P, float)
        self.pk = len(self.P)
        self.pdist = cdist(self.P, self.P)
        self._mcache = {}

    def mask(self, Q, a, b):
        key = (int(a), int(b)) if a < b else (int(b), int(a))
        m = self._mcache.get(key)
        if m is None:
            p, q = Q[key[0]], Q[key[1]]
            ab = q - p
            L2 = float(ab @ ab)
            if L2 < 1e-12:
                m = ((self.px - p) ** 2).sum(1) <= 1.0
            else:
                t = np.clip(((self.px - p) @ ab) / L2, 0.0, 1.0)
                proj = p + t[:, None] * ab
                m = ((self.px - proj) ** 2).sum(1) <= 1.0
            self._mcache[key] = m
        return m

    def invalidate(self, s):
        for k in list(self._mcache):
            if s in k:
                del self._mcache[k]

    def counts(self, Q, E):
        c = np.zeros(len(self.px), np.int16)
        for a, b in E:
            c += self.mask(Q, a, b)
        return c

    def cov(self, counts):
        return float(self.pw[counts > 0].sum() / self.tot)

    def metrics(self, Q, E, detp, counts=None):
        """length, people_near, mean_detour, cut_off_share (component of node 0 only)."""
        n = len(Q)
        adj = [[] for _ in range(n)]
        for k, (a, b) in enumerate(E):
            adj[a].append((b, k)); adj[b].append((a, k))
        seen = bytearray(n); seen[0] = 1
        stack = [0]; order = [0]
        while stack:
            u = stack.pop()
            for v, k in adj[u]:
                if not seen[v]:
                    seen[v] = 1; stack.append(v); order.append(v)
        keep = [k for k, (a, b) in enumerate(E) if seen[a] and seen[b]]
        if len(keep) != len(E):
            E = [E[k] for k in keep]
            counts = None
            adj = [[] for _ in range(n)]
            for k, (a, b) in enumerate(E):
                adj[a].append((b, k)); adj[b].append((a, k))
        m = len(E)
        lengths = np.array([math.hypot(Q[a, 0] - Q[b, 0], Q[a, 1] - Q[b, 1]) for a, b in E])
        length = float(lengths.sum()) if m else 0.0
        if counts is None and m:
            counts = self.counts(Q, E)
        cov = self.cov(counts) if m else 0.0
        rows, cols = [], []
        for a, b in E:
            rows += [a, b]; cols += [b, a]
        G = csr_matrix((np.repeat(lengths, 2), (rows, cols)), shape=(n, n))
        dist = dijkstra(G, directed=False, indices=detp)
        det = 0.0; cnt = 0
        for i in range(len(detp)):
            for j in range(i + 1, len(detp)):
                det += dist[i, detp[j]] / self.pdist[detp[i], detp[j]]
                cnt += 1
        mean_detour = det / cnt
        cut = self._cut(n, E, lengths, detp, adj, order)
        return {"length_km": length, "people_near": cov, "mean_detour": mean_detour, "cut_off_share": cut}

    def _cut(self, n, E, lengths, detp, adj, order):
        disc = [-1] * n; low = [0] * n
        t = [0]; bridges = []
        sys.setrecursionlimit(max(100000, 4 * n))

        def dfs(u, pe):
            disc[u] = low[u] = t[0]; t[0] += 1
            for v, k in adj[u]:
                if k == pe:
                    continue
                if disc[v] >= 0:
                    if disc[v] < low[u]:
                        low[u] = disc[v]
                else:
                    dfs(v, k)
                    if low[v] < low[u]:
                        low[u] = low[v]
                    if low[v] > disc[u]:
                        bridges.append(k)

        for u in order:
            if disc[u] < 0:
                dfs(u, -1)
        if not bridges:
            return 0.0
        bset = set(bridges)
        part = [-1] * n
        nc = 0
        for u in order:
            if part[u] < 0:
                part[u] = nc; st = [u]
                while st:
                    x = st.pop()
                    for v, k in adj[x]:
                        if k in bset:
                            continue
                        if part[v] < 0:
                            part[v] = nc; st.append(v)
                nc += 1
        held = [0] * nc
        for p in detp:
            held[part[p]] += 1
        T = [[] for _ in range(nc)]
        for k in bridges:
            a, b = E[k]
            pa, pb = part[a], part[b]
            if pa != pb:
                T[pa].append((pb, lengths[k])); T[pb].append((pa, lengths[k]))
        vis = [False] * nc; lowsum = 0.0
        for root in range(nc):
            if vis[root] or not T[root]:
                continue
            vis[root] = True
            total = 0
            par = {root: -1}; pedge = {root: 0.0}
            st = [root]; ord2 = []
            while st:
                u = st.pop(); ord2.append(u); total += held[u]
                for v, km in T[u]:
                    if v != par[u] and not vis[v]:
                        vis[v] = True; par[v] = u; pedge[v] = km; st.append(v)
            below = {u: held[u] for u in ord2}
            for u in reversed(ord2):
                if par[u] != -1:
                    below[par[u]] += below[u]
                    if 0 < below[u] < total:
                        lowsum += pedge[u]
        total_len = float(lengths.sum())
        return lowsum / total_len if total_len > 0 else 1.0


# ----------------------------------------------------------------------------------------------
# TSP over peaks (cycle = 2-edge-connected skeleton)
# ----------------------------------------------------------------------------------------------
def _two_opt(D, tour):
    n = len(tour); improved = True
    while improved:
        improved = False
        for i in range(n - 1):
            a, b = tour[i], tour[i + 1]
            for j in range(i + 2, n):
                if i == 0 and j == n - 1:
                    continue
                c, d = tour[j], tour[(j + 1) % n]
                if D[a, c] + D[b, d] < D[a, b] + D[c, d] - 1e-9:
                    tour[i + 1:j + 1] = reversed(tour[i + 1:j + 1])
                    improved = True
                    a, b = tour[i], tour[i + 1]
    return tour


def _relocate(D, tour):
    n = len(tour); improved = True
    while improved:
        improved = False
        for i in range(n):
            a = tour[i]; prev = tour[(i - 1) % n]; nxt = tour[(i + 1) % n]
            rem = D[prev, a] + D[a, nxt] - D[prev, nxt]
            rest = tour[:i] + tour[i + 1:]
            m = len(rest); best = None
            for j in range(m):
                u = rest[j]; v = rest[(j + 1) % m]
                add = D[u, a] + D[a, v] - D[u, v]
                if add < rem - 1e-9 and (best is None or add < best[0]):
                    best = (add, j)
            if best is not None:
                j = best[1]
                tour = rest[:j + 1] + [a] + rest[j + 1:]
                improved = True
                break
    return tour


def tsp_tour(P, seed=1, restarts=6):
    n = len(P)
    if n == 1:
        return [0]
    D = cdist(P, P)
    rng = np.random.default_rng(seed)
    starts = [0] + [int(x) for x in rng.permutation(n)[:restarts - 1]]
    best = None
    for s in starts:
        unv = set(range(n)); unv.discard(s); tour = [s]; cur = s
        while unv:
            nxt = min(unv, key=lambda j: D[cur, j])
            tour.append(nxt); unv.discard(nxt); cur = nxt
        tour = _two_opt(D, tour)
        while True:
            L0 = sum(D[tour[i], tour[(i + 1) % n]] for i in range(n))
            tour = _relocate(D, tour)
            tour = _two_opt(D, tour)
            L1 = sum(D[tour[i], tour[(i + 1) % n]] for i in range(n))
            if L1 >= L0 - 1e-9:
                break
        L = sum(D[tour[i], tour[(i + 1) % n]] for i in range(n))
        if best is None or L < best[0] - 1e-9:
            best = (L, list(tour))
    return best[1]


# ----------------------------------------------------------------------------------------------
# candidate nodes / edges
# ----------------------------------------------------------------------------------------------
def pick_steiner(X, P, ncand, spacing):
    order = np.argsort(-X[:, 2], kind="stable")
    pts = [np.asarray(p, float) for p in P]
    out = []
    for i in order:
        if len(out) >= ncand:
            break
        p = X[i, :2]
        dmin = min(np.hypot(pts[k][0] - p[0], pts[k][1] - p[1]) for k in range(len(pts)))
        if dmin < spacing:
            continue
        out.append(p); pts.append(p)
    return np.array(out) if out else np.zeros((0, 2))


def delaunay_edges(Q):
    tri = Delaunay(Q)
    return sorted({(min(int(a), int(b)), max(int(a), int(b)))
                   for t in tri.simplices for a, b in ((t[0], t[1]), (t[1], t[2]), (t[0], t[2]))})


# ----------------------------------------------------------------------------------------------
# construction
# ----------------------------------------------------------------------------------------------
def build_network(net, Q, pk, cov_t, det_t, ncand_edges, seed, use_splits):
    P = Q[:pk]
    X = net.X
    t0 = 0.0
    # 1) TSP tour over peaks
    tour = tsp_tour(P, seed=seed)
    E = set()
    for i in range(len(tour)):
        a, b = tour[i], tour[(i + 1) % len(tour)]
        if a != b:
            E.add((min(a, b), max(a, b)))
    active = set(range(pk))
    cnts = np.zeros(len(X), np.int16)
    for e in E:
        cnts += net.mask(Q, e[0], e[1])
    covered = cnts > 0
    cov = net.cov(cnts)
    # 2) greedy coverage additions
    inc_edges = {}
    for e in ncand_edges:
        inc_edges.setdefault(e[0], []).append(e[1])
        inc_edges.setdefault(e[1], []).append(e[0])
    while cov < cov_t:
        unc = ~covered
        covpop = float(net.pw[covered].sum())
        best = None
        for e in ncand_edges:
            a, b = e
            if e in E:
                continue
            if a not in active and b not in active:
                continue
            gain = float(net.pw[net.mask(Q, a, b) & unc].sum())
            if gain <= 0:
                continue
            L = math.hypot(Q[a, 0] - Q[b, 0], Q[a, 1] - Q[b, 1])
            sc = gain / L
            if best is None or sc > best[0]:
                best = (sc, ("add", e), gain, L)
        if use_splits:
            for s in range(pk, len(Q)):
                if s in active:
                    continue
                an = [v for v in inc_edges.get(s, []) if v in active]
                if len(an) < 2:
                    continue
                for ii in range(len(an)):
                    for jj in range(ii + 1, len(an)):
                        a, b = an[ii], an[jj]
                        key_ab = (min(a, b), max(a, b))
                        if key_ab not in E:
                            continue
                        e1 = (min(a, s), max(a, s)); e2 = (min(s, b), max(s, b))
                        c2 = cnts - net.mask(Q, key_ab[0], key_ab[1]) + net.mask(Q, e1[0], e1[1]) + net.mask(Q, e2[0], e2[1])
                        gain = float(net.pw[c2 > 0].sum()) - covpop
                        if gain <= 0:
                            continue
                        dL = (math.hypot(Q[a, 0] - Q[s, 0], Q[a, 1] - Q[s, 1]) +
                              math.hypot(Q[s, 0] - Q[b, 0], Q[s, 1] - Q[b, 1]) -
                              math.hypot(Q[a, 0] - Q[b, 0], Q[a, 1] - Q[b, 1]))
                        if dL <= 1e-9:
                            continue
                        sc = gain / dL
                        if best is None or sc > best[0]:
                            best = (sc, ("split", (a, s, b, key_ab, e1, e2, c2)), gain, dL)
        if best is None:
            break
        sc, mv, gain, dL = best
        if mv[0] == "add":
            e = mv[1]
            E.add(e); cnts = cnts + net.mask(Q, e[0], e[1])
            active.add(e[0]); active.add(e[1])
        else:
            a, s, b, key_ab, e1, e2, c2 = mv[1]
            E.discard(key_ab); E.add(e1); E.add(e2)
            cnts = c2; active.add(s)
        covered = cnts > 0
        cov = net.cov(cnts)
    # 3) detour chords
    detp = list(range(pk))
    straight = net.pdist
    iu = np.triu_indices(pk, 1)
    straight_pairs = straight[iu]
    ssum = float(straight_pairs.sum())
    E = sorted(E)

    def metric_dist(Ecur):
        lengths = np.array([math.hypot(Q[a, 0] - Q[b, 0], Q[a, 1] - Q[b, 1]) for a, b in Ecur])
        rows, cols = [], []
        for a, b in Ecur:
            rows += [a, b]; cols += [b, a]
        n = len(Q)
        G = csr_matrix((np.repeat(lengths, 2), (rows, cols)), shape=(n, n))
        return dijkstra(G, directed=False, indices=detp)

    D = metric_dist(E)
    det = float(np.mean(D[:, detp][iu] / straight_pairs))
    chord_cands = set((a, b) for a in range(pk) for b in range(a + 1, pk))
    for (a, b) in ncand_edges:
        if a in active and b in active:
            chord_cands.add((a, b))
    chord_cands = sorted(chord_cands)
    poly = 0
    while det > det_t - 1e-4 and poly < 160:
        best = None
        Eset = set(E)
        baseM = D[:, detp]
        for (a, b) in chord_cands:
            if (a, b) in Eset:
                continue
            L = math.hypot(Q[a, 0] - Q[b, 0], Q[a, 1] - Q[b, 1])
            newM = np.minimum(baseM, np.minimum(D[:, a][:, None] + L + D[detp, b][None, :],
                                                D[:, b][:, None] + L + D[detp, a][None, :]))
            gain = float(np.maximum(0.0, baseM[iu] - newM[iu]).sum() / ssum)
            sc = gain / L
            if gain > 0 and (best is None or sc > best[0]):
                best = (sc, (a, b), gain, L)
        if best is None:
            break
        _, e, gain, L = best
        E = sorted(E + [e])
        D = metric_dist(E)
        det = float(np.mean(D[:, detp][iu] / straight_pairs))
        poly += 1
    return Q, E


# ----------------------------------------------------------------------------------------------
# pruning: shortcut, relocate, remove
# ----------------------------------------------------------------------------------------------
def feasible(st, cov_t, det_t, cut_t):
    return (st["people_near"] >= cov_t - 1e-9 and st["mean_detour"] <= det_t + 1e-9
            and st["cut_off_share"] <= cut_t + 1e-9)


def prune(net, Q, E, pk, cov_t, det_t, cut_t, max_rounds=30):
    detp = list(range(pk))
    counts = net.counts(Q, E)
    st = net.metrics(Q, E, detp, counts)

    def build_adj():
        adj = [[] for _ in range(len(Q))]
        for a, b in E:
            adj[a].append(b); adj[b].append(a)
        return adj

    for rnd in range(max_rounds):
        changed = False
        # ---- shortcut degree-2 Steiner nodes ----
        while True:
            adj = build_adj()
            deg2 = [s for s in range(pk, len(Q)) if len(adj[s]) == 2]
            did = False
            for s in deg2:
                a, b = adj[s]
                if (math.hypot(Q[a, 0] - Q[s, 0], Q[a, 1] - Q[s, 1]) +
                        math.hypot(Q[s, 0] - Q[b, 0], Q[s, 1] - Q[b, 1]) -
                        math.hypot(Q[a, 0] - Q[b, 0], Q[a, 1] - Q[b, 1])) < 1e-4:
                    continue
                E2 = [e for e in E if s not in e]
                counts2 = counts - net.mask(Q, s, a) - net.mask(Q, s, b)
                key = (min(a, b), max(a, b))
                if key not in E2:
                    E2.append(key)
                    counts2 = counts2 + net.mask(Q, key[0], key[1])
                s2 = net.metrics(Q, E2, detp, counts2)
                if s2["length_km"] < st["length_km"] - 1e-4 and feasible(s2, cov_t, det_t, cut_t):
                    E = E2; counts = counts2; st = s2; changed = True; did = True
                    break
            if not did:
                break
        # ---- relocate Steiner nodes to geometric median of neighbours ----
        adj = build_adj()
        for s in range(pk, len(Q)):
            nbrs = adj[s]
            if not nbrs:
                continue
            pts = Q[nbrs]
            x = Q[s].copy()
            for _ in range(15):
                d = np.maximum(np.hypot(*(pts - x).T), 1e-6)
                x = (pts / d[:, None]).sum(0) / (1.0 / d).sum()
            if math.hypot(x[0] - Q[s, 0], x[1] - Q[s, 1]) < 1e-4:
                continue
            Q2 = Q.copy(); Q2[s] = x
            oldm = [net.mask(Q, s, nb) for nb in nbrs]
            net.invalidate(s)
            newm = [net.mask(Q2, s, nb) for nb in nbrs]
            counts2 = counts.copy()
            for mm in oldm:
                counts2 -= mm
            for mm in newm:
                counts2 += mm
            s2 = net.metrics(Q2, E, detp, counts2)
            if s2["length_km"] < st["length_km"] - 1e-4 and feasible(s2, cov_t, det_t, cut_t):
                Q = Q2; counts = counts2; st = s2; changed = True
            else:
                net.invalidate(s)
        # ---- removal pass ----
        one = counts == 1
        masks = [net.mask(Q, a, b) for a, b in E]
        dCov = np.array([float(net.pw[one & m].sum() / net.tot) for m in masks])
        lengths = np.array([math.hypot(Q[a, 0] - Q[b, 0], Q[a, 1] - Q[b, 1]) for a, b in E])
        slack_c = max(st["people_near"] - cov_t, 1e-9)
        slack_d = max(det_t - st["mean_detour"], 1e-9)
        det_now = st["mean_detour"]
        cand = []
        for k in range(len(E)):
            counts2 = counts - masks[k]
            if net.cov(counts2) < cov_t - 1e-9:
                continue
            E2 = E[:k] + E[k + 1:]
            s2 = net.metrics(Q, E2, detp, counts2)
            if not feasible(s2, cov_t, det_t, cut_t):
                continue
            dDet = max(0.0, s2["mean_detour"] - det_now)
            harm = dCov[k] / slack_c + dDet / slack_d
            cand.append((harm / (lengths[k] + 1e-9), k))
        cand.sort(key=lambda x: (x[0], x[1]))
        dead = set(); E0 = list(E)
        for _, k in cand:
            E2 = [e for j, e in enumerate(E0) if j not in dead and j != k]
            counts2 = counts - masks[k]
            s2 = net.metrics(Q, E2, detp, counts2)
            if feasible(s2, cov_t, det_t, cut_t):
                dead.add(k); counts = counts2; st = s2; changed = True
        E = [e for j, e in enumerate(E0) if j not in dead]
        # drop edges that got detached from the peak component
        adj2 = [[] for _ in range(len(Q))]
        for a, b in E:
            adj2[a].append(b); adj2[b].append(a)
        seen = bytearray(len(Q)); seen[0] = 1; stack = [0]
        while stack:
            u = stack.pop()
            for v in adj2[u]:
                if not seen[v]:
                    seen[v] = 1; stack.append(v)
        E3 = [(a, b) for a, b in E if seen[a] and seen[b]]
        if len(E3) != len(E):
            E = E3
            counts = net.counts(Q, E)
            st = net.metrics(Q, E, detp, counts)
        if not changed:
            break
    return Q, E, st


# ----------------------------------------------------------------------------------------------
def compress(Q, E, pk):
    """Keep peaks and nodes used by E; remap indices. Peaks stay 0..pk-1 in order."""
    used = set(range(pk))
    for a, b in E:
        used.add(int(a)); used.add(int(b))
    order = sorted(used)
    remap = {old: new for new, old in enumerate(order)}
    Q2 = Q[order]
    E2 = sorted({(min(remap[int(a)], remap[int(b)]), max(remap[int(a)], remap[int(b)])) for a, b in E if a != b})
    return Q2, E2


def solve(people, peaks):
    X = np.asarray(people, float)
    P = np.asarray(peaks, float)
    pk = len(P)
    best = None  # (feasible, length, Q, E, st)
    for (ncand, spacing, seed, splits) in CONFIGS:
        net = Net(X, P)
        S = pick_steiner(X, P, ncand, spacing)
        Q = np.vstack([P, S]) if len(S) else P.copy()
        cand_edges = delaunay_edges(Q)
        Q, E = build_network(net, Q, pk, COV_T, DET_T, cand_edges, seed, splits)
        Q, E, st = prune(net, Q, E, pk, COV_T, DET_T, CUT_T)
        ok = feasible(st, COV_T, DET_T, CUT_T)
        key = (0 if ok else 1, st["length_km"])
        if best is None or key < best[0]:
            best = (key, Q.copy(), list(E), st, ok)
    _, Q, E, st, ok = best
    if not ok:
        # fallback: try to at least satisfy cut-off and coverage by adding a dense-cover loop?
        pass
    Q, E = compress(Q, E, pk)
    return Q, E


def main():
    if len(sys.argv) != 3:
        sys.exit("usage: python entry.py city.json network.json")
    city = json.load(open(sys.argv[1]))
    people = city["people"]
    peaks = city["peaks"]
    Q, E = solve(people, peaks)
    out = {
        "nodes": [[round(float(x), 4), round(float(y), 4)] if i >= len(peaks) else [float(x), float(y)]
                  for i, (x, y) in enumerate(Q)],
        "links": [[int(a), int(b)] for a, b in E],
        "peaks": list(range(len(peaks))),
    }
    json.dump(out, open(sys.argv[2], "w"))


if __name__ == "__main__":
    main()
