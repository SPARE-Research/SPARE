"""Time-indexed AoI model of the full map for one period length, used on small maps."""
from ortools.sat.python import cp_model
from . import detsched, metrics


def rotate_to(walk, root):
    i = walk.index(root)
    return walk[i:] + walk[:i]


def lengthen(g, walk):
    best, bw = float("inf"), None
    for t in range(len(walk)):
        v = walk[t]
        for u in g.adj[v]:
            cand = walk[:t + 1] + [u, v] + walk[t + 1:]
            c = metrics.longrun_cost(cand, g.is_poi)
            if c < best:
                best, bw = c, cand
    return bw


def solve_stratum(g, L, root, hint, time_s, dist_root, det=None):
    m = cp_model.CpModel()
    V = g.V
    par_root = int(g.color[root])
    x = {}
    for t in range(L):
        lim = min(t, L - t)
        for v in range(V):
            if (int(g.color[v]) ^ par_root) != (t & 1):
                continue
            if dist_root[v] < 0 or dist_root[v] > lim:
                continue
            x[(v, t)] = m.NewBoolVar("")
    slots = [[v for v in range(V) if (v, t) in x] for t in range(L)]
    for t in range(L):
        m.AddExactlyOne([x[(v, t)] for v in slots[t]])
    m.Add(x[(root, 0)] == 1)
    for t in range(L):
        t2 = (t + 1) % L
        for v in slots[t]:
            nb = [x[(u, t2)] for u in g.adj[v] if (u, t2) in x]
            if not nb:
                m.Add(x[(v, t)] == 0)
            else:
                m.AddBoolOr(nb + [x[(v, t)].Not()])
    ages = []
    for p in g.poi_ids:
        xs = [x.get((p, t)) for t in range(L)]
        lits = [l for l in xs if l is not None]
        if not lits:
            return None
        m.AddBoolOr(lits)
        a = [m.NewIntVar(0, L - 1, "") for _ in range(L)]
        for t in range(L):
            prev = a[(t - 1) % L]
            if xs[t] is None:
                m.Add(a[t] >= prev + 1)
            else:
                m.Add(a[t] >= prev + 1 - L * xs[t])
                m.Add(a[t] == 0).OnlyEnforceIf(xs[t])
        ages.extend(a)
    m.Minimize(sum(ages))
    if hint is not None:
        hset = {(v, t) for t, v in enumerate(hint)}
        for key, lit in x.items():
            m.AddHint(lit, key in hset)
    if det is not None:
        s, st = detsched.solve(m, det, time_s, "stratum")
    else:
        s = cp_model.CpSolver()
        s.parameters.max_time_in_seconds = max(1.0, time_s)
        s.parameters.num_workers = 1
        st = s.Solve(m)
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return {"status": s.StatusName(st), "walk": None}
    walk = [next(v for v in slots[t] if s.Value(x[(v, t)])) for t in range(L)]
    return {"status": s.StatusName(st), "walk": walk, "obj": s.ObjectiveValue(), "bound": s.BestObjectiveBound(),
            "nvars": len(x)}
