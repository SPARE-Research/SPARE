"""Exact re-routing of all passages through a set of cells; every visit outside the set stays fixed."""
from ortools.sat.python import cp_model
from . import detsched, metrics

LAST_NVARS = 0


def passages(walk, inR):
    L = len(walk)
    if all(inR[v] for v in walk) or not any(inR[v] for v in walk):
        return None
    start = next(t for t in range(L) if not inR[walk[t]])
    runs, cur = [], None
    for i in range(1, L + 1):
        t = (start + i) % L
        if inR[walk[t]]:
            if cur is None:
                cur = [t]
            else:
                cur.append(t)
        elif cur is not None:
            runs.append(cur); cur = None
    return runs


def region_problem(g, walk, R, time_s, det=None):
    L = len(walk)
    inR = [False] * g.V
    for v in R:
        inR[v] = True
    runs = passages(walk, inR)
    if not runs:
        return None
    m = cp_model.CpModel()
    x = []
    Rl = sorted(R)
    for j, run in enumerate(runs):
        entry, exit_ = walk[(run[0] - 1) % L], walk[(run[-1] + 1) % L]
        n = len(run)
        de, dx = g.bfs(entry), g.bfs(exit_)
        xj = []
        for s in range(n):
            dom = [v for v in Rl if de[v] >= 0 and de[v] <= s + 1 and dx[v] <= n - s
                   and ((int(g.color[v]) ^ int(g.color[entry])) == ((s + 1) & 1))]
            if not dom:
                return None
            d = {v: m.NewBoolVar("") for v in dom}
            m.AddExactlyOne(d.values())
            xj.append(d)
        for v, l in xj[0].items():
            if v not in g.adj[entry]:
                m.Add(l == 0)
        for v, l in xj[-1].items():
            if v not in g.adj[exit_]:
                m.Add(l == 0)
        for s in range(n - 1):
            for v, l in xj[s].items():
                nb = [xj[s + 1][u] for u in g.adj[v] if u in xj[s + 1]]
                if nb:
                    m.AddBoolOr(nb + [l.Not()])
                else:
                    m.Add(l == 0)
        x.append(xj)
    gaps = []
    for j in range(len(runs)):
        a, b = runs[j][-1], runs[(j + 1) % len(runs)][0]
        gaps.append((b - a - 1) % L)
    obj = []
    Lmax = 2 * L
    for p in g.poi_ids:
        if not inR[p]:
            continue
        lits = [x[j][s][p] for j in range(len(runs)) for s in range(len(runs[j])) if p in x[j][s]]
        if not lits:
            return None
        m.AddBoolOr(lits)
        ends = []; starts = []
        for j, run in enumerate(runs):
            a0 = m.NewIntVar(0, Lmax, ""); starts.append(a0)
            prev = a0
            for s in range(len(run)):
                a = m.NewIntVar(0, Lmax, "")
                l = x[j][s].get(p)
                if l is None:
                    m.Add(a >= prev + 1)
                else:
                    m.Add(a >= prev + 1 - Lmax * l); m.Add(a == 0).OnlyEnforceIf(l)
                obj.append(a); prev = a
            ends.append(prev)
        for j in range(len(runs)):
            G = gaps[j]
            nxt = (j + 1) % len(runs)
            m.Add(starts[nxt] == ends[j] + G)
            if G > 0:
                obj.append(G * ends[j])
    global LAST_NVARS
    LAST_NVARS = sum(len(d) for xj in x for d in xj)
    m.Minimize(sum(obj))
    for j, run in enumerate(runs):
        for s, t in enumerate(run):
            for v, l in x[j][s].items():
                m.AddHint(l, v == walk[t])
    if det is not None:
        sol, st = detsched.solve(m, det, time_s, "region")
    else:
        sol = cp_model.CpSolver(); sol.parameters.max_time_in_seconds = time_s; sol.parameters.num_workers = 1
        st = sol.Solve(m)
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return None
    nw = list(walk)
    for j, run in enumerate(runs):
        for s, t in enumerate(run):
            nw[t] = next(v for v, l in x[j][s].items() if sol.Value(l))
    return nw
