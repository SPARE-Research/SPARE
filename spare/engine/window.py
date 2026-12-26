"""Exact re-optimization of a time window of the walk; everything outside the window stays fixed."""
from ortools.sat.python import cp_model
from . import detsched, metrics

LAST_NVARS = 0


def window_problem(g, walk, t0, W, W2, time_s, det=None):
    L = len(walk)
    pos = [(t0 + i) % L for i in range(W + 1)]
    u, z = walk[pos[0]], walk[pos[-1]]
    inside_old = set(pos[1:-1])
    outside = [t for t in range(L) if t not in inside_old]
    O = len(outside)
    Lnew = O + (W2 - 1)
    du, dz = g.bfs(u), g.bfs(z)
    pu = int(g.color[u])
    m = cp_model.CpModel()
    x = {}
    slots = []
    for s in range(1, W2):
        vs = [v for v in range(g.V) if du[v] >= 0 and du[v] <= s and dz[v] <= W2 - s
              and (int(g.color[v]) ^ pu) == (s & 1)]
        if not vs:
            return None
        slots.append(vs)
        for v in vs:
            x[(v, s)] = m.NewBoolVar("")
        m.AddExactlyOne([x[(v, s)] for v in vs])
    nslot = W2 - 1
    for v in slots[0]:
        if v not in g.adj[u]:
            m.Add(x[(v, 1)] == 0)
    for v in slots[-1]:
        if v not in g.adj[z]:
            m.Add(x[(v, nslot)] == 0)
    for s in range(1, nslot):
        for v in slots[s - 1]:
            nb = [x[(w, s + 1)] for w in g.adj[v] if (w, s + 1) in x]
            if not nb:
                m.Add(x[(v, s)] == 0)
            else:
                m.AddBoolOr(nb + [x[(v, s)].Not()])
    out_seq = [walk[(t0 + W + i) % L] for i in range(O)]
    obj = []
    reach = set(v for vs in slots for v in vs)
    for p in g.poi_ids:
        occ = [i for i, v in enumerate(out_seq) if v == p]
        if p not in reach:
            if not occ:
                return None
            continue
        xs = [x.get((p, s)) for s in range(1, W2)]
        a_end = m.NewIntVar(0, Lnew, "")
        if occ:
            last = occ[-1]
            A0 = (O - 1) - last
            n_p = occ[0]
            prev = A0
        else:
            A0v = m.NewIntVar(0, 2 * Lnew, "")
            m.Add(A0v == a_end + O)
            m.AddBoolOr([l for l in xs if l is not None])
            n_p = O
            prev = A0v
        last_a = prev
        for s in range(1, W2):
            a = m.NewIntVar(0, 2 * Lnew, "")
            l = xs[s - 1]
            if l is None:
                m.Add(a >= last_a + 1)
            else:
                m.Add(a >= last_a + 1 - 3 * Lnew * l)
                m.Add(a == 0).OnlyEnforceIf(l)
            obj.append(a)
            last_a = a
        m.Add(a_end >= last_a)
        if n_p > 0:
            obj.append(n_p * a_end)
    global LAST_NVARS
    LAST_NVARS = len(x)
    m.Minimize(sum(obj))
    if W2 == W:
        for s in range(1, W2):
            v = walk[pos[s]]
            for key in [(w, s) for w in slots[s - 1]]:
                m.AddHint(x[key], key[0] == v)
    if det is not None:
        sol, st = detsched.solve(m, det, time_s, "window")
    else:
        sol = cp_model.CpSolver()
        sol.parameters.max_time_in_seconds = time_s
        sol.parameters.num_workers = 1
        st = sol.Solve(m)
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return None
    new_in = [next(v for v in slots[s - 1] if sol.Value(x[(v, s)])) for s in range(1, W2)]
    new_walk = [u] + new_in + out_seq[:-1]
    return new_walk
