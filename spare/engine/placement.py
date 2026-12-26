"""Placement of added visits: block program (CP-SAT), diverse shortest subgraphs, and the construction phase."""
from __future__ import annotations
import collections, time
import networkx as nx
import numpy as np
from ortools.sat.python import cp_model
from . import euler, metrics, shortest, subgrid


def bfs_sub(sg, root: int):
    d = [-1] * sg.V
    d[root] = 0
    q = collections.deque([root])
    while q:
        u = q.popleft()
        for v in sg.adj[u]:
            if d[v] < 0:
                d[v] = d[u] + 1
                q.append(v)
    return d


def project_on_block(g, walk, block_set):
    L = len(walk)
    start = None
    for t in range(L):
        if walk[t] in block_set and walk[(t + 1) % L] in block_set:
            start = t
            break
    if start is None:
        return None, None
    rw = walk[start:] + walk[:start]
    wB = []
    ext_by_art = {}
    t = 0
    while t < L:
        u = rw[t]
        v = rw[(t + 1) % L]
        if u in block_set and v in block_set:
            wB.append(u)
            t += 1
        elif u in block_set and v not in block_set:
            a = u
            seg = [a]
            t += 1
            while t < L and rw[t] not in block_set:
                seg.append(rw[t])
                t += 1
            if rw[t % L] != a:
                return None, None
            ext_by_art.setdefault(a, []).append(seg)
        else:
            return None, None
    if len(wB) + sum(len(seg) for segs in ext_by_art.values() for seg in segs) != L:
        return None, None
    return wB, ext_by_art


def block_program(g, block_set, wB_hint, ext_by_art, L_global: int,
                                time_s: float = 5.0, det_limit: float = 0.0):
    sg = subgrid.SubGrid(g, sorted(block_set))
    V = sg.V
    L_B = len(wB_hint)
    if L_B <= V or (L_B % 2 != 0):
        return None, "HAMILTONIAN", 0.0, (0, 0)

    t0 = time.time()
    v2i = {v: i for i, v in enumerate(sg.verts)}
    art_w = {v2i[a]: sum(len(seg) for seg in segs) for a, segs in ext_by_art.items()}
    root = max(art_w.keys(), key=lambda i: art_w[i]) if art_w else 0

    h_idx = [v2i[v] for v in wB_hint]
    rpos = h_idx.index(root)
    h_idx = h_idx[rpos:] + h_idx[:rpos]
    dist_r = bfs_sub(sg, root)

    col = [dist_r[v] % 2 for v in range(V)]
    B0 = [v for v in range(V) if col[v] == 0]
    B1 = [v for v in range(V) if col[v] == 1]
    q0 = (L_B // 2) - len(B0)
    q1 = (L_B // 2) - len(B1)
    if q0 < 0 or q1 < 0:
        return None, "PARITY_INFEAS", 0.0, (q0, q1)

    model = cp_model.CpModel()
    x = {}
    for t in range(L_B):
        for v in range(V):
            if t == 0:
                if v == root:
                    x[(0, v)] = model.NewConstant(1)
            else:
                d = dist_r[v]
                if d <= t and d <= (L_B - t) and ((t - d) % 2 == 0):
                    x[(t, v)] = model.NewBoolVar(f"x_{t}_{v}")

    for t in range(1, L_B):
        model.AddExactlyOne([x[(t, v)] for v in range(V) if (t, v) in x])

    for t in range(L_B):
        tn = (t + 1) % L_B
        for v in range(V):
            if (t, v) not in x:
                continue
            nbrs = [x[(tn, u)] for u in sg.adj[v] if (tn, u) in x]
            if not nbrs:
                model.Add(x[(t, v)] == 0)
            else:
                model.Add(sum(nbrs) >= x[(t, v)])

    occ_vars = [[] for _ in range(V)]
    for (t, v), var in x.items():
        occ_vars[v].append((t, var))

    rev_vars = {}
    for _, Bset, qc in ((0, B0, q0), (1, B1, q1)):
        if qc == 0:
            for v in Bset:
                model.AddExactlyOne([var for _, var in occ_vars[v]])
        else:
            rlist = []
            for v in Bset:
                cnt_v = sum(var for _, var in occ_vars[v])
                model.Add(cnt_v >= 1)
                model.Add(cnt_v <= 1 + qc)
                rv = model.NewBoolVar(f"rev_{v}")
                model.Add(cnt_v >= 2).OnlyEnforceIf(rv)
                model.Add(cnt_v == 1).OnlyEnforceIf(rv.Not())
                rev_vars[v] = rv
                rlist.append(rv)
            model.Add(sum(rlist) <= qc)
            model.Add(sum(rlist) >= 1)

    ext_after_expr = [[] for _ in range(L_B)]
    splice_vars = {}
    art_own_ext_at_t = {ai: [0] * L_B for ai in art_w}
    for a, segs in ext_by_art.items():
        ai = v2i[a]
        for j, seg in enumerate(segs):
            elen = len(seg)
            if ai == root and j == 0:
                ext_after_expr[0].append(elen)
                art_own_ext_at_t[ai][0] = art_own_ext_at_t[ai][0] + elen
                splice_vars[(a, j)] = [(0, None)]
            else:
                svars = []
                for t, xv in occ_vars[ai]:
                    s = model.NewBoolVar(f"spl_{ai}_{j}_{t}")
                    model.Add(s <= xv)
                    ext_after_expr[t].append(elen * s)
                    art_own_ext_at_t[ai][t] = art_own_ext_at_t[ai][t] + elen * s
                    svars.append((t, s))
                model.AddExactlyOne([s for _, s in svars])
                splice_vars[(a, j)] = svars

    T = [model.NewIntVar(0, L_global, f"T_{t}") for t in range(L_B + 1)]
    model.Add(T[0] == 0)
    for t in range(L_B):
        ext_t = sum(ext_after_expr[t]) if ext_after_expr[t] else 0
        model.Add(T[t + 1] == T[t] + 1 + ext_t)
    model.Add(T[L_B] == L_global)

    bonus_terms = []
    for v, rv in rev_vars.items():
        Ev = art_w.get(v, 0)
        L_rem = L_global - Ev
        if L_rem <= 1:
            continue
        if Ev == 0:
            Tv = T
        else:
            Tv = [model.NewIntVar(0, L_rem, f"Ta_{v}_{t}") for t in range(L_B)]
            pref = 0
            for t in range(L_B):
                model.Add(Tv[t] == T[t] - pref)
                pref = pref + art_own_ext_at_t[v][t]

        fT = model.NewIntVar(0, L_rem, f"fT_{v}")
        lT = model.NewIntVar(0, L_rem, f"lT_{v}")
        span = model.NewIntVar(0, L_rem, f"sp_{v}")
        model.Add(span == lT - fT)
        model.Add(span == 0).OnlyEnforceIf(rv.Not())
        model.Add(fT == 0).OnlyEnforceIf(rv.Not())
        model.Add(lT == 0).OnlyEnforceIf(rv.Not())
        is_f, is_l = [], []
        for t, xv in occ_vars[v]:
            model.Add(fT <= Tv[t]).OnlyEnforceIf([xv, rv])
            model.Add(lT >= Tv[t]).OnlyEnforceIf([xv, rv])
            bf = model.NewBoolVar(f"bf_{v}_{t}")
            bl = model.NewBoolVar(f"bl_{v}_{t}")
            model.Add(bf <= xv)
            model.Add(bf <= rv)
            model.Add(bl <= xv)
            model.Add(bl <= rv)
            model.Add(fT == Tv[t]).OnlyEnforceIf(bf)
            model.Add(lT == Tv[t]).OnlyEnforceIf(bl)
            is_f.append(bf)
            is_l.append(bl)
        model.Add(sum(is_f) == rv)
        model.Add(sum(is_l) == rv)

        rem = model.NewIntVar(0, L_rem, f"rm_{v}")
        model.Add(rem == L_rem - span)
        prod = model.NewIntVar(0, (L_rem * L_rem) // 4 + 1, f"pr_{v}")
        model.AddMultiplicationEquality(prod, [span, rem])
        bonus_terms.append(prod)

    if bonus_terms:
        model.Maximize(sum(bonus_terms))

    for t in range(1, L_B):
        hv = h_idx[t]
        for v in range(V):
            if (t, v) in x:
                model.AddHint(x[(t, v)], 1 if v == hv else 0)

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = max(0.1, float(time_s))
    solver.parameters.num_search_workers = 1
    solver.parameters.random_seed = 0
    if det_limit > 0:
        solver.parameters.max_deterministic_time = float(det_limit)
    status = solver.Solve(model)
    dt = time.time() - t0
    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        wB_new = [sg.verts[root]]
        for t in range(1, L_B):
            wB_new.append(sg.verts[next(v for v in range(V) if (t, v) in x and solver.Value(x[(t, v)]) == 1)])
        attach_at = [[] for _ in range(L_B)]
        for (a, j), svars in splice_vars.items():
            seg = ext_by_art[a][j]
            if svars[0][1] is None:
                attach_at[0].append(seg)
            else:
                t_sel = next(t for t, s in svars if solver.Value(s) == 1)
                attach_at[t_sel].append(seg)
        w_global = []
        for t in range(L_B):
            for seg in attach_at[t]:
                w_global.extend(seg)
            w_global.append(wB_new[t])
        return w_global, solver.StatusName(status), dt, (q0, q1)
    return None, solver.StatusName(status), dt, (q0, q1)


def diverse_subgraphs(sg, coords_global, fixed_L, base_bonus, time_s=4.0, k_diverse=3):
    from scipy.optimize import milp, Bounds, LinearConstraint
    from scipy.sparse import csc_matrix
    t0 = time.time()
    V, E = sg.V, sg.E
    inc = [[] for _ in range(V)]
    for e, (u, v) in enumerate(sg.edges):
        inc[u].append(e); inc[v].append(e)
    B0 = [i for i in range(V) if (coords_global[sg.verts[i]][0] + coords_global[sg.verts[i]][1]) % 2 == 0]
    B1 = [i for i in range(V) if (coords_global[sg.verts[i]][0] + coords_global[sg.verts[i]][1]) % 2 == 1]
    q0 = (fixed_L // 2) - len(B0)
    q1 = (fixed_L // 2) - len(B1)
    if q0 < 0 or q1 < 0:
        return []

    off_a = 0; off_b = E; off_z = 2 * E
    nvar = 2 * E + V
    lb = np.zeros(nvar); ub = np.ones(nvar)
    lb[off_z:] = 1.0
    for v in range(V):
        qc = q0 if v in B0 else q1
        ub[off_z + v] = float(min(len(inc[v]), 1 + qc))
    integrality = np.ones(nvar)

    base_rows, base_cols, base_vals, base_rlb, base_rub = [], [], [], [], []
    def add_row(rr, cc, vv, lo_l, hi_l, entries, lo, hi):
        r = len(lo_l)
        for col, val in entries:
            rr.append(r); cc.append(col); vv.append(val)
        lo_l.append(lo); hi_l.append(hi)

    for e in range(E):
        add_row(base_rows, base_cols, base_vals, base_rlb, base_rub, [(off_b + e, 1.0), (off_a + e, -1.0)], -np.inf, 0.0)
    for v in range(V):
        ent = [(off_a + e, 1.0) for e in inc[v]] + [(off_b + e, 1.0) for e in inc[v]] + [(off_z + v, -2.0)]
        add_row(base_rows, base_cols, base_vals, base_rlb, base_rub, ent, 0.0, 0.0)
    add_row(base_rows, base_cols, base_vals, base_rlb, base_rub,
            [(off_z + v, 1.0) for v in B0] + [(off_z + v, -1.0) for v in B1], 0.0, 0.0)
    add_row(base_rows, base_cols, base_vals, base_rlb, base_rub,
            [(off_a + e, 1.0) for e in range(E)] + [(off_b + e, 1.0) for e in range(E)], float(fixed_L), float(fixed_L))

    solutions = []
    banned_sets = []
    seen_cuts = set()
    cut_rows, cut_cols, cut_vals, cut_rlb, cut_rub = list(base_rows), list(base_cols), list(base_vals), list(base_rlb), list(base_rub)

    for rep in range(k_diverse):
        rem_all = time_s - (time.time() - t0)
        if rem_all < 0.25:
            break
        per_lim = rem_all / max(1, k_diverse - rep)
        pen_dbl = 0.65 if rep < 2 else 0.25

        c = np.zeros(nvar)
        for v in range(V):
            if ub[off_z + v] > 1.0:
                c[off_z + v] = -float(base_bonus[v])
        c[off_b:off_b + E] = pen_dbl

        t_rep0 = time.time()
        sol_x = None
        for _ in range(20):
            rem = per_lim - (time.time() - t_rep0)
            if rem < 0.08:
                break
            mat = csc_matrix((cut_vals, (cut_rows, cut_cols)), shape=(len(cut_rlb), nvar))
            res = milp(c=c, integrality=integrality, bounds=Bounds(lb, ub),
                       constraints=LinearConstraint(mat, cut_rlb, cut_rub),
                       options={"time_limit": min(rem, 2.5), "presolve": True})
            if res.x is None:
                break
            xv = np.rint(res.x).astype(int)
            mv = xv[off_a:off_a + E] + xv[off_b:off_b + E]
            if int(mv.sum()) != fixed_L:
                break
            Gsub = nx.Graph(); Gsub.add_nodes_from(range(V))
            for e, (u, v) in enumerate(sg.edges):
                if mv[e] > 0:
                    Gsub.add_edge(u, v)
            comps = list(nx.connected_components(Gsub))
            if len(comps) == 1:
                sol_x = [int(m) for m in mv]
                break
            pm = shortest.join_components(sg, coords_global, mv)
            if sum(pm) == fixed_L:
                sol_x = pm
                break
            for comp in comps:
                key = frozenset(comp) if len(comp) <= V // 2 else frozenset(set(range(V)) - comp)
                if key in seen_cuts:
                    continue
                seen_cuts.add(key)
                cut_e = [e for e, (u, v) in enumerate(sg.edges) if (u in comp) != (v in comp)]
                add_row(cut_rows, cut_cols, cut_vals, cut_rlb, cut_rub,
                        [(off_a + e, 1.0) for e in cut_e] + [(off_b + e, 1.0) for e in cut_e], 2.0, np.inf)
                add_row(cut_rows, cut_cols, cut_vals, cut_rlb, cut_rub,
                        [(off_a + e, 1.0) for e in cut_e], 1.0, np.inf)
        if sol_x is not None:
            solutions.append(sol_x)
            deg = [0] * V
            for e, c_e in enumerate(sol_x):
                if c_e > 0:
                    u, v = sg.edges[e]
                    deg[u] += c_e; deg[v] += c_e
            revs = [v for v in range(V) if deg[v] >= 4]
            if revs:
                rhs = sum(deg[v] // 2 for v in revs) - 1
                add_row(cut_rows, cut_cols, cut_vals, cut_rlb, cut_rub,
                        [(off_z + v, 1.0) for v in revs], -np.inf, float(rhs))
        else:
            break
    return solutions


def construct(g, mode: str, deadline: float, time_s: float = 28.0):
    t0 = time.time()
    t_end = min(deadline - 2.0, t0 + time_s)
    w_tree = shortest.doubled_bfs_tree_walk(g)
    c_tree = shortest.exact_aoi(g, w_tree)

    G = nx.Graph()
    G.add_nodes_from(range(g.V))
    G.add_edges_from(g.edges)
    eid = {(a, b): e for e, (a, b) in enumerate(g.edges)}
    eid.update({(b, a): e for e, (a, b) in enumerate(g.edges)})
    mult1 = [0] * g.E
    blocks = list(nx.biconnected_components(G))
    big = sorted([b for b in blocks if len(b) > 2], key=len)
    bridges = [b for b in blocks if len(b) == 2]
    for b in bridges:
        u, v = tuple(b)
        mult1[eid[(u, v)]] = 2

    block_L = {}
    bstats = []
    tot_big = sum(len(b) for b in big) or 1
    p1_end = t0 + 0.45 * max(4.0, t_end - t0)
    for idx, b in enumerate(big):
        sg = subgrid.SubGrid(g, sorted(b))
        share = max(2.0, (p1_end - time.time()) * len(b) / max(1, tot_big))
        tot_big -= len(b)
        res, L, lb, opt, rnds, dt = shortest.shortest_block_walk(sg, g.coords, time_s=share)
        if res is None:
            res = subgrid.bfs_tree_hint(sg)
            L = sum(res)
            lb = float(len(b))
            opt = False
        bstats.append((len(b), bool(opt), int(L), round(float(lb), 1), int(rnds), round(dt, 2)))
        block_L[idx] = int(L)
        for e, (a, c) in enumerate(sg.edges):
            mult1[eid[(sg.verts[a], sg.verts[c])]] = res[e]

    w_p1 = euler.euler_circuit(g, mult1, g.poi_ids[0])
    c_p1 = shortest.exact_aoi(g, w_p1)
    L0_lb = sum(int(-(-s[3] // 1)) for s in bstats) + 2 * len(bridges)
    all_opt = all(s[1] for s in bstats)

    best_w, best_c = (w_p1, c_p1) if c_p1 <= c_tree else (w_tree, c_tree)
    handed = "p1_highs_lmin" if c_p1 <= c_tree else "tree_fallback"
    sq_cache = shortest.precompute_squares(g)
    mv_tot = 0

    use_decomp = mode in ("full", "block_program_only")
    use_milp_plaq = mode in ("full", "diverse_subgraphs_only")

    if use_milp_plaq and time.time() < t_end - 0.5:
        wp, cp, mv = shortest.local_moves(
            g, best_w, max_passes=14, deadline=min(t_end, time.time() + 2.0), sq_cache=sq_cache
        )
        mv_tot += mv
        if cp < best_c - 1e-7:
            best_w, best_c = wp, cp
            handed = "p3_plaq_init"

        min_b_milp = 42 if use_decomp else 6
        aw_bc = shortest.articulation_weighted_centrality(g)
        giant_idxs = [idx for idx, b in enumerate(big) if block_L[idx] > len(b) and len(b) >= min_b_milp]
        if giant_idxs and time.time() < t_end - 1.0:
            mult_cur = list(mult1)
            for idx in giant_idxs:
                rem_g = min(5.5, (t_end - time.time()) * 0.45)
                if rem_g < 0.4:
                    break
                b = big[idx]
                sg = subgrid.SubGrid(g, sorted(b))
                arts_b = set(v for v in b if any(u not in b for u in g.adj[v]))
                L_tot = len(best_w)
                first_t = {}
                for ti, vv in enumerate(best_w):
                    first_t.setdefault(vv, ti)
                sep = np.zeros(g.V)
                for vv in b:
                    tv = first_t[vv]; ms = 0.0
                    for uu in g.adj[vv]:
                        if uu in b:
                            dt_uv = abs(first_t[uu] - tv); dt_uv = min(dt_uv, L_tot - dt_uv)
                            ms = max(ms, dt_uv * (L_tot - dt_uv) / float(L_tot * L_tot))
                    sep[vv] = ms
                nb = [(0.55 * float(aw_bc[sg.verts[i]]) + 1.20 * float(sep[sg.verts[i]])) * (0.12 if sg.verts[i] in arts_b else 1.0)
                      + 0.03 * len(sg.adj[i]) for i in range(sg.V)]
                sols = diverse_subgraphs(sg, g.coords, block_L[idx], nb, time_s=rem_g, k_diverse=4)
                for sol_x in sols:
                    mult_try = list(mult_cur)
                    for e, (a, c) in enumerate(sg.edges):
                        mult_try[eid[(sg.verts[a], sg.verts[c])]] = sol_x[e]
                    wt = euler.euler_circuit(g, mult_try, g.poi_ids[0])
                    ct = shortest.exact_aoi(g, wt)
                    if time.time() < t_end - 0.3:
                        wt, ct, mv = shortest.local_moves(
                            g, wt, max_passes=14, deadline=min(t_end, time.time() + 1.2), sq_cache=sq_cache
                        )
                        mv_tot += mv
                    if ct < best_c - 1e-7:
                        best_w, best_c, mult_cur = wt, ct, mult_try
                        handed = "p2_diverse_milp_plaq"

    nonham_blocks = []
    proven_opt_cnt = 0
    decomp_gains = 0
    L_glob = len(best_w)
    for idx, b in enumerate(big):
        bset = set(b)
        wB, ext = project_on_block(g, best_w, bset)
        if wB is None:
            continue
        is_nh = len(wB) > len(bset)
        if not is_nh:
            continue
        rec = {"idx": idx, "verts": bset, "size": len(bset), "L_B": len(wB), "proven_opt": False}
        if use_decomp and len(bset) <= 85 and time.time() < t_end - 0.3:
            per_t = min(7.0 if len(bset) <= 55 else 3.5, max(0.3, t_end - time.time()))
            w_cand, st, dt, _ = block_program(g, bset, wB, ext, L_glob, time_s=per_t)
            if st == "OPTIMAL":
                rec["proven_opt"] = True
                proven_opt_cnt += 1
            if w_cand is not None:
                c_cand = shortest.exact_aoi(g, w_cand)
                if c_cand < best_c - 1e-7:
                    best_w, best_c = w_cand, c_cand
                    decomp_gains += 1
                    handed = "p2_block_exact_cpsat"
        nonham_blocks.append(rec)

    if use_milp_plaq and decomp_gains > 0 and time.time() < t_end - 0.3:
        wp, cp, mv = shortest.local_moves(
            g, best_w, max_passes=10, deadline=t_end, sq_cache=sq_cache
        )
        mv_tot += mv
        if cp < best_c - 1e-7:
            best_w, best_c = wp, cp

    ci = {
        "mode": mode, "L0": len(best_w), "L0_lower_bound": L0_lb,
        "all_blocks_exact_opt": all_opt, "blocks": bstats,
        "bridges": len(bridges), "p1_cost": c_p1, "tree_fallback_cost": c_tree,
        "n_nonham_blocks": len(nonham_blocks),
        "n_nonham_proven_opt_con": proven_opt_cnt,
        "decomp_gains_con": decomp_gains,
        "plaquette_moves_construct": mv_tot, "handed_on": handed,
        "t_construct_inner": round(time.time() - t0, 2),
    }
    return best_w, ci, nonham_blocks, sq_cache
