"""Driver of the evaluated planner. The control flow and all parameter values are those of the reported runs."""
from __future__ import annotations
import random, time
from . import detsched, fullmap, metrics, placement, region, shortest, window

DEFAULTS = {
    "reserve_s": 20, "strata_max_vars": 8000, "max_strata": 3, "det_stratum": 20.0, "det_sub": 1.0, "work_search": 400000,
    "max_attempts": 20000, "len_options": [-2, 0], "Wmin": 12, "Wmax": 40, "region_side": 6, "block": 20, "seed": 0,
    "mode": "full", "schedule": "wall_prefix", "construct_s": 28.0, "plaq_sweep_every": 200, "patch_max_nodes": 22,
    "stage3_deep_block_s": 35.0,
}


def solve(g, params, t_entry, cap_s):
    p = dict(DEFAULTS)
    p.update(params)
    mode = p["mode"]
    assert mode in ("full", "block_program_only", "diverse_subgraphs_only", "length_only"), f"unknown mode {mode}"
    detsched.STATS.clear()
    is_connected = g.V == g.P
    deadline = t_entry + cap_s - p["reserve_s"]
    info = {
        "mode": mode, "budget_s": cap_s, "internal_deadline_s": cap_s - p["reserve_s"],
        "solver_versions": detsched.VERSION,
    }

    if not is_connected:
        raise ValueError("the planner covers connected maps in which every cell is a point of interest")

    walk, ci, nonham_blocks, sq_cache = placement.construct(
        g, mode=mode, deadline=deadline, time_s=p["construct_s"]
    )
    info["construct"] = ci
    root = g.poi_ids[0]
    walk = fullmap.rotate_to(walk, root)
    cost = metrics.longrun_cost(walk, g.is_poi)
    info["t_construct"] = round(time.time() - t_entry, 2)
    info["cost_construct"] = cost

    strata = []
    if g.V * len(walk) // 2 <= p["strata_max_vars"]:
        dist_root = g.bfs(root)
        hint, L = walk, len(walk)
        for _ in range(p["max_strata"]):
            if time.time() > deadline - 1:
                break
            r = fullmap.solve_stratum(g, L, root, hint, deadline - time.time(), dist_root, det=p["det_stratum"])
            if r is None or r["walk"] is None:
                break
            c = metrics.longrun_cost(r["walk"], g.is_poi)
            strata.append({"L": L, "status": r["status"], "cost": c, "bound_over_L": r["bound"] / L})
            if c < cost - 1e-12:
                walk, cost = r["walk"], c
            hint = fullmap.lengthen(g, r["walk"])
            L += 2
    info["strata"] = strata
    info["cost_strata"] = cost
    info["t_strata"] = round(time.time() - t_entry, 2)

    use_decomp = mode in ("full", "block_program_only")
    use_active_filter = mode in ("full", "diverse_subgraphs_only")
    use_periodic_plaq = mode in ("full", "diverse_subgraphs_only")

    acc_deep_blk = 0
    trace = []
    if use_decomp and nonham_blocks:
        unproved_med = [rec for rec in nonham_blocks if (not rec["proven_opt"]) and rec["size"] <= 95]
        for rec in sorted(unproved_med, key=lambda r: r["size"]):
            rem = deadline - 15.0 - time.time()
            if rem < 5.0:
                break
            wB, ext = placement.project_on_block(g, walk, rec["verts"])
            if wB is None or len(wB) <= len(rec["verts"]):
                continue
            t_lim = min(p["stage3_deep_block_s"], rem * 0.45)
            w_cand, st, dt, _ = placement.block_program(
                g, rec["verts"], wB, ext, len(walk), time_s=t_lim
            )
            if st == "OPTIMAL":
                rec["proven_opt"] = True
            if w_cand is not None:
                c_cand = metrics.longrun_cost(w_cand, g.is_poi)
                if c_cand < cost - 1e-9:
                    walk, cost = fullmap.rotate_to(w_cand, root), c_cand
                    acc_deep_blk += 1
                    trace.append((round(time.time() - t_entry, 2), 0, len(walk), cost, f"deep_blk({rec['size']},{st[:3]})"))

    unproved_blocks = [rec["verts"] for rec in nonham_blocks if not rec["proven_opt"]]
    active_verts = set().union(*unproved_blocks) if unproved_blocks else set()
    all_nonham_certified_opt = (len(unproved_blocks) == 0)

    rng = random.Random(p["seed"])
    det_used = 0.0
    i = 0
    acc_w = acc_r = acc_p = acc_plaq = 0
    stop = "schedule_complete"
    side = p["region_side"]
    work = 0
    prefix = p["schedule"] == "wall_prefix"

    while (prefix or work < p["work_search"]) and i < p["max_attempts"]:
        if time.time() > deadline - 1:
            stop = "wall_deadline"
            break

        if use_periodic_plaq and i > 0 and (i % p["plaq_sweep_every"] == 0):
            wp, cp, mv = shortest.local_moves(
                g, walk, max_passes=6, deadline=min(deadline - 1.0, time.time() + 1.5), sq_cache=sq_cache
            )
            if cp < cost - 1e-9:
                walk, cost = fullmap.rotate_to(wp, root), cp
                acc_plaq += max(1, mv)
                trace.append((round(time.time() - t_entry, 2), i, len(walk), cost, "plaq"))

        n0 = len(detsched.STATS)
        snap = (walk, cost, acc_w, acc_r, acc_p, len(trace))
        L = len(walk)

        active_ts = [t for t, v in enumerate(walk) if v in active_verts] if (use_active_filter and active_verts) else None

        if (i // p["block"]) % 2 == 0:
            W_hi = min(p["Wmax"] + (8 if active_ts else 0), L - 2)
            W = rng.randrange(p["Wmin"], W_hi + 1, 2) if L > p["Wmin"] + 2 else max(2, L - 2)
            if active_ts and (rng.random() < 0.85):
                t_center = active_ts[rng.randrange(len(active_ts))]
                t0 = (t_center - W // 2) % L
            else:
                t0 = rng.randrange(L)
            len_opts = [0, 2] if (use_active_filter and ci["all_blocks_exact_opt"] and L <= ci["L0_lower_bound"]) else p["len_options"]
            for W2 in [W + d for d in len_opts if W + d >= 2]:
                window.LAST_NVARS = 0
                nw = window.window_problem(g, walk, t0, W, W2, max(0.5, deadline - time.time()), det=p["det_sub"])
                work += window.LAST_NVARS + 50
                if nw is not None:
                    c = metrics.longrun_cost(nw, g.is_poi)
                    if c < cost - 1e-9:
                        walk, cost = nw, c
                        acc_w += 1
                        trace.append((round(time.time() - t_entry, 2), i, len(walk), cost, "win"))
                        break
        else:
            if use_active_filter and unproved_blocks and (i % 2 == 0):
                R = shortest.uneven_gap_patch(
                    g, walk, unproved_blocks, rng, max_nodes=p["patch_max_nodes"]
                )
                tag = "bpatch"
            else:
                if active_ts and (rng.random() < 0.85):
                    v_anc = walk[active_ts[rng.randrange(len(active_ts))]]
                else:
                    v_anc = walk[rng.randrange(L)]
                cx, cy = g.coords[v_anc]
                r_side = (side + 1) if active_ts else side
                x0, y0 = cx - rng.randrange(r_side), cy - rng.randrange(r_side)
                R = [g.id[(x, y)] for x in range(x0, x0 + r_side) for y in range(y0, y0 + r_side) if (x, y) in g.id]
                tag = "reg"
            region.LAST_NVARS = 0
            nw = region.region_problem(g, walk, R, max(0.5, deadline - time.time()), det=p["det_sub"])
            work += region.LAST_NVARS + 50
            if nw is not None:
                c = metrics.longrun_cost(nw, g.is_poi)
                if c < cost - 1e-9:
                    walk, cost = nw, c
                    if tag == "bpatch":
                        acc_p += 1
                    else:
                        acc_r += 1
                    trace.append((round(time.time() - t_entry, 2), i, len(walk), cost, tag))

        det_used += sum(r["det"] for r in detsched.STATS[n0:])
        if prefix and any(r["wall_truncated"] for r in detsched.STATS[n0:]):
            walk, cost, acc_w, acc_r, acc_p = snap[:5]
            del trace[snap[5]:]
            stop = "wall_deadline_discarded_truncated_attempt"
            break
        i += 1

    if prefix and stop == "schedule_complete":
        stop = "max_attempts_reached"

    info.update({
        "schedule": p["schedule"], "stop_reason": stop, "attempts": i,
        "work_search_used": work, "det_search_used": round(det_used, 3),
        "deep_block_accepts": acc_deep_blk,
        "all_nonham_certified_opt": all_nonham_certified_opt,
        "n_unproved_blocks_final": len(unproved_blocks),
        "window_accepts": acc_w, "region_accepts": acc_r,
        "bpatch_accepts": acc_p, "plaq_accepts": acc_plaq,
        "trace": trace, "solver_summary": detsched.summary(),
        "solver_wall_truncations": sum(1 for r in detsched.STATS if r["wall_truncated"]),
        "t_end": round(time.time() - t_entry, 2), "cost_final": cost,
    })
    return walk, info
