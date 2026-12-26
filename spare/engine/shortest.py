"""Shortest closed covering walk of a block (HiGHS with connectivity cuts on demand) and length-preserving local moves."""
from __future__ import annotations
import collections, time
import networkx as nx
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csc_matrix
from . import euler, metrics


def exact_aoi(g, walk) -> float:
    return metrics.longrun_cost(walk, g.is_poi)


def doubled_bfs_tree_walk(g):
    par = {0: None}; order = [0]
    for u in order:
        for v in g.adj[u]:
            if v not in par:
                par[v] = u; order.append(v)
    eid = {(a, b): e for e, (a, b) in enumerate(g.edges)}
    eid.update({(b, a): e for e, (a, b) in enumerate(g.edges)})
    mult = [0] * g.E
    for v, u in par.items():
        if u is not None:
            mult[eid[(u, v)]] = 2
    return euler.euler_circuit(g, mult, g.poi_ids[0])


def join_components(sg, coords_global, mv):
    V = sg.V
    mult = [int(x) for x in mv]
    loc_coords = [tuple(coords_global[sg.verts[i]]) for i in range(V)]
    c2loc = {c: i for i, c in enumerate(loc_coords)}
    eid = {(min(u, v), max(u, v)): e for e, (u, v) in enumerate(sg.edges)}
    Gfull = nx.Graph(); Gfull.add_nodes_from(range(V)); Gfull.add_edges_from(sg.edges)

    plaqs = []
    for i, (x, y) in enumerate(loc_coords):
        if (x + 1, y) in c2loc and (x, y + 1) in c2loc and (x + 1, y + 1) in c2loc:
            a, b, c, d = i, c2loc[(x + 1, y)], c2loc[(x + 1, y + 1)], c2loc[(x, y + 1)]
            es = [eid.get((min(u, v), max(u, v))) for (u, v) in ((a, b), (b, c), (c, d), (d, a))]
            if None not in es:
                plaqs.append(((a, b, c, d), es))

    while True:
        Gsub = nx.Graph(); Gsub.add_nodes_from(range(V))
        for e, (u, v) in enumerate(sg.edges):
            if mult[e] > 0:
                Gsub.add_edge(u, v)
        comps = list(nx.connected_components(Gsub))
        if len(comps) <= 1:
            return mult
        cid = {}
        for idx, comp in enumerate(comps):
            for v in comp:
                cid[v] = idx
        merged = False
        for (a, b, c, d), (e0, e1, e2, e3) in plaqs:
            if mult[e0] >= 1 and mult[e2] >= 1 and cid[a] != cid[c] and mult[e1] <= 1 and mult[e3] <= 1:
                mult[e0] -= 1; mult[e2] -= 1; mult[e1] += 1; mult[e3] += 1
                merged = True; break
            if mult[e1] >= 1 and mult[e3] >= 1 and cid[b] != cid[d] and mult[e0] <= 1 and mult[e2] <= 1:
                mult[e1] -= 1; mult[e3] -= 1; mult[e0] += 1; mult[e2] += 1
                merged = True; break
        if merged:
            continue
        best_e = None
        for e, (u, v) in enumerate(sg.edges):
            if cid[u] != cid[v]:
                best_e = e; break
        if best_e is not None:
            mult[best_e] = min(2, mult[best_e] + 2)
        else:
            path = nx.shortest_path(Gfull, next(iter(comps[0])), next(iter(comps[1])))
            for i in range(len(path) - 1):
                u, v = path[i], path[i + 1]
                mult[eid[(min(u, v), max(u, v))]] += 2


def shortest_block_walk(sg, coords_global, time_s=10.0, fixed_L=None,
                                node_bonus=None, edge_penalty=None, max_rounds=60):
    t0 = time.time()
    V, E = sg.V, sg.E
    inc = [[] for _ in range(V)]
    for e, (u, v) in enumerate(sg.edges):
        inc[u].append(e); inc[v].append(e)

    B0 = [i for i in range(V) if (coords_global[sg.verts[i]][0] + coords_global[sg.verts[i]][1]) % 2 == 0]
    B1 = [i for i in range(V) if (coords_global[sg.verts[i]][0] + coords_global[sg.verts[i]][1]) % 2 == 1]
    L_parity_lb = 2 * max(len(B0), len(B1))

    off_a = 0; off_b = E; off_z = 2 * E
    nvar = 2 * E + V
    lb = np.zeros(nvar); ub = np.ones(nvar)
    lb[off_z:] = 1.0
    for v in range(V):
        ub[off_z + v] = float(len(inc[v]))
    integrality = np.ones(nvar)

    c = np.zeros(nvar)
    if fixed_L is None:
        c[off_a:off_a + E] = 1.0
        c[off_b:off_b + E] = 1.0
    if node_bonus is not None:
        scale = 1.0 if fixed_L is not None else 1e-4
        for v in range(V):
            c[off_z + v] -= scale * float(node_bonus[v])
    if edge_penalty is not None:
        scale = 1.0 if fixed_L is not None else 1e-4
        for e in range(E):
            c[off_b + e] += scale * float(edge_penalty[e])

    rows, cols, vals, rlb, rub = [], [], [], [], []
    def add_row(entries, lo, hi):
        r = len(rlb)
        for col, val in entries:
            rows.append(r); cols.append(col); vals.append(val)
        rlb.append(lo); rub.append(hi)

    for e in range(E):
        add_row([(off_b + e, 1.0), (off_a + e, -1.0)], -np.inf, 0.0)
    for v in range(V):
        ent = [(off_a + e, 1.0) for e in inc[v]] + [(off_b + e, 1.0) for e in inc[v]] + [(off_z + v, -2.0)]
        add_row(ent, 0.0, 0.0)
    add_row([(off_z + v, 1.0) for v in B0] + [(off_z + v, -1.0) for v in B1], 0.0, 0.0)
    if fixed_L is not None:
        add_row([(off_a + e, 1.0) for e in range(E)] + [(off_b + e, 1.0) for e in range(E)], float(fixed_L), float(fixed_L))
    else:
        add_row([(off_a + e, 1.0) for e in range(E)] + [(off_b + e, 1.0) for e in range(E)], float(L_parity_lb), np.inf)

    best_mult, best_L, best_lb, opt = None, 10**9, float(L_parity_lb), False
    seen_cuts = set()
    for rnd in range(max_rounds):
        rem = time_s - (time.time() - t0)
        if rem < 0.08:
            break
        mat = csc_matrix((vals, (rows, cols)), shape=(len(rlb), nvar))
        res = milp(c=c, integrality=integrality, bounds=Bounds(lb, ub),
                   constraints=LinearConstraint(mat, rlb, rub),
                   options={"time_limit": min(rem, 4.0), "presolve": True})
        if res.x is None:
            break
        x = np.rint(res.x).astype(int)
        mv = x[off_a:off_a + E] + x[off_b:off_b + E]
        if fixed_L is None and hasattr(res, "mip_dual_bound") and res.mip_dual_bound is not None:
            best_lb = max(best_lb, float(res.mip_dual_bound))

        Gsub = nx.Graph(); Gsub.add_nodes_from(range(V))
        for e, (u, v) in enumerate(sg.edges):
            if mv[e] > 0:
                Gsub.add_edge(u, v)
        comps = list(nx.connected_components(Gsub))
        if len(comps) == 1:
            Lcur = int(mv.sum())
            if fixed_L is not None or Lcur < best_L:
                best_mult, best_L = [int(m) for m in mv], Lcur
            opt = bool(res.success)
            return best_mult, best_L, best_lb, opt, rnd + 1, time.time() - t0

        if fixed_L is None:
            pm = join_components(sg, coords_global, mv)
            pL = sum(pm)
            if pL < best_L:
                best_mult, best_L = pm, pL
            if best_L <= int(np.ceil(best_lb - 1e-6)):
                return best_mult, best_L, best_lb, True, rnd + 1, time.time() - t0

        for comp in comps:
            key = frozenset(comp) if len(comp) <= V // 2 else frozenset(set(range(V)) - comp)
            if key in seen_cuts:
                continue
            seen_cuts.add(key)
            cut_e = [e for e, (u, v) in enumerate(sg.edges) if (u in comp) != (v in comp)]
            add_row([(off_a + e, 1.0) for e in cut_e] + [(off_b + e, 1.0) for e in cut_e], 2.0, np.inf)
            add_row([(off_a + e, 1.0) for e in cut_e], 1.0, np.inf)

    return best_mult, best_L, best_lb, opt, max_rounds, time.time() - t0


def precompute_squares(g):
    coords = [tuple(c) for c in g.coords]
    c2i = {c: i for i, c in enumerate(coords)}
    squares = []
    for i, (x, y) in enumerate(coords):
        if (x + 1, y) in c2i and (x, y + 1) in c2i and (x + 1, y + 1) in c2i:
            squares.append((i, c2i[(x + 1, y)], c2i[(x + 1, y + 1)], c2i[(x, y + 1)]))
    return coords, c2i, squares


def local_moves(g, walk, max_passes=12, deadline=None, sq_cache=None):
    w = list(walk); L = len(w)
    best_c = exact_aoi(g, w)
    coords, c2i, squares = sq_cache if sq_cache is not None else precompute_squares(g)
    moves_acc = 0

    for _ in range(max_passes):
        if deadline and time.time() > deadline:
            break
        improved = False
        cnt = [0] * g.V
        dir_pos = {}
        for t in range(L):
            u, v = w[t], w[(t + 1) % L]
            cnt[u] += 1
            dir_pos.setdefault((u, v), []).append(t)

        for t in range(L):
            u, b, c_v = w[t], w[(t + 1) % L], w[(t + 2) % L]
            if cnt[b] < 2 or u == c_v:
                continue
            xu, yu = coords[u]; xb, yb = coords[b]; xc, yc = coords[c_v]
            d = c2i.get((xu + xc - xb, yu + yc - yb))
            if d is None or d == b:
                continue
            pos_b = (t + 1) % L
            old_v = w[pos_b]
            w[pos_b] = d
            nc = exact_aoi(g, w)
            if nc < best_c - 1e-7:
                best_c = nc; cnt[old_v] -= 1; cnt[d] += 1; moves_acc += 1; improved = True
            else:
                w[pos_b] = old_v

        for (a, b, c_v, d) in squares:
            if deadline and time.time() > deadline:
                break
            for (u1, v1, u2, v2) in ((a, b, c_v, d), (b, a, d, c_v), (b, c_v, d, a), (c_v, b, a, d)):
                p1s = dir_pos.get((u1, v1))
                p2s = dir_pos.get((u2, v2))
                if not p1s or not p2s:
                    continue
                for t1 in p1s:
                    for t2 in p2s:
                        if t1 == t2:
                            continue
                        i, j = (t1, t2) if t1 < t2 else (t2, t1)
                        if j - i <= 2 or j - i >= L - 2:
                            continue
                        w_i, w_ip1, w_j, w_jp1 = w[i], w[i + 1], w[j], w[(j + 1) % L]
                        if (abs(coords[w_i][0] - coords[w_j][0]) + abs(coords[w_i][1] - coords[w_j][1]) == 1 and
                                abs(coords[w_ip1][0] - coords[w_jp1][0]) + abs(coords[w_ip1][1] - coords[w_jp1][1]) == 1):
                            cand = w[:i + 1] + w[j:i:-1] + w[j + 1:]
                            nc = exact_aoi(g, cand)
                            if nc < best_c - 1e-7:
                                w = cand; best_c = nc; moves_acc += 1; improved = True
                                break
                    if improved:
                        break
                if improved:
                    break
            if improved:
                break

        if not improved:
            occ = {}
            for idx, v in enumerate(w):
                occ.setdefault(v, []).append(idx)
            for v, pos in occ.items():
                if len(pos) < 2:
                    continue
                for ia in range(len(pos)):
                    for ib in range(ia + 1, len(pos)):
                        i, j = pos[ia], pos[ib]
                        if j - i <= 2 or j - i >= L - 2:
                            continue
                        cand = w[:i + 1] + w[j - 1:i:-1] + w[j:]
                        nc = exact_aoi(g, cand)
                        if nc < best_c - 1e-7:
                            w = cand; best_c = nc; moves_acc += 1; improved = True
                            break
                    if improved:
                        break
                if improved:
                    break

        if not improved:
            break
    return w, best_c, moves_acc


def articulation_weighted_centrality(g):
    G = nx.Graph(); G.add_nodes_from(range(g.V)); G.add_edges_from(g.edges)
    bc = nx.betweenness_centrality(G)
    cuts = set(nx.articulation_points(G))
    split_score = np.zeros(g.V)
    for c in cuts:
        H = G.copy(); H.remove_node(c)
        sizes = [len(comp) for comp in nx.connected_components(H)]
        tot = sum(sizes)
        split_score[c] = (tot * tot - sum(s * s for s in sizes)) / max(1.0, 0.5 * tot * tot)
    prop = np.array(split_score)
    for _ in range(2):
        nxt = prop.copy()
        for v in range(g.V):
            if g.adj[v]:
                nxt[v] = max(prop[v], 0.75 * max(prop[u] for u in g.adj[v]))
        prop = nxt
    return np.array([bc[v] for v in range(g.V)]) + 0.35 * prop


def uneven_gap_patch(g, walk, block_sets, rng, max_nodes=24):
    L = len(walk)
    pos = [[] for _ in range(g.V)]
    for t, v in enumerate(walk):
        pos[v].append(t)
    disp = []
    for v in range(g.V):
        ps = pos[v]; m = len(ps)
        if m >= 2:
            gaps = [((ps[(i + 1) % m] - ps[i]) % L) or L for i in range(m)]
            s2 = sum(x * x for x in gaps)
            ed = (s2 - (L * L) / m) / (2.0 * L)
            if ed > 1e-6:
                disp.append((ed, v))
    if not disp:
        v0 = walk[rng.randrange(L)]
    else:
        disp.sort(reverse=True)
        top_k = disp[:min(12, len(disp))]
        tot_w = sum(x[0] for x in top_k)
        r = rng.random() * tot_w
        acc = 0.0; v0 = top_k[0][1]
        for ed, v in top_k:
            acc += ed
            if acc >= r:
                v0 = v; break
    pref = set()
    for bs in block_sets:
        if v0 in bs and len(bs) > 2:
            pref |= bs
    q = collections.deque([v0])
    seen = {v0}
    patch = [v0]
    while q and len(patch) < max_nodes:
        u = q.popleft()
        nbrs = sorted(g.adj[u], key=lambda x: (0 if x in pref else 1, x))
        for nb in nbrs:
            if nb not in seen:
                seen.add(nb)
                patch.append(nb)
                if len(patch) >= max_nodes:
                    break
                q.append(nb)
    return patch
