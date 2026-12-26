"""Independent checks of a block value. They do not use the block program of the planner.

prove_block(m, walk, i) shows that no closed covering walk of block i with the same length saves more than `walk` does, when
the time spent on each foreign side of a cut vertex is attached as one excursion. On grid maps this restriction loses nothing for
shortest walks. For longer walks, or for graphs with more than four edges at a vertex, the result is limited to that case.
  one added visit     two cycles through the revisited vertex that partition the block (circuit constraints only)
  more added visits   time-indexed model with one clock value per visit and exact pair sums, triple visits included
"""
from __future__ import annotations
import math, numbers
from collections import deque
from ortools.sat.python import cp_model
from .api import _is_int
from .structure import Map

PROVED, BETTER, UNKNOWN = "proved", "better walk exists", "unknown"


def _solve(model, limit_s):
    s = cp_model.CpSolver(); s.parameters.num_workers = 1; s.parameters.random_seed = 0; s.parameters.max_time_in_seconds = limit_s
    return s.Solve(model)


def _view(m, i, lengths):
    b = m.blocks[i]; inside = set(b); L = sum(lengths)
    return b, {v: [u for u in m.adj[v] if u in inside] for v in b}, {a: L - m.side_time(a, i, lengths) for a in m.cuts if a in inside}, L


def _one_added(b, adj, ext, L, cand, target, limit_s):
    ix = {v: k for k, v in enumerate(b)}; result = PROVED
    for v in cand:
        W = L - ext.get(v, 0); ok = [s for s in range(2, W // 2 + 1, 2) if s * (W - s) > target]
        if not ok: continue
        mo = cp_model.CpModel(); inc = {u: mo.NewBoolVar("") for u in b if u != v}
        for c in (0, 1):
            arcs = [(ix[u], ix[u], inc[u].Not() if c == 0 else inc[u]) for u in b if u != v]
            arcs += [(ix[u], ix[x], mo.NewBoolVar("")) for u in b for x in adj[u]]; mo.AddCircuit(arcs)
        s = 1 + sum((1 + ext.get(u, 0)) * inc[u] for u in inc); mo.Add(s >= min(ok)); mo.Add(s <= W - min(ok))
        st = _solve(mo, limit_s)
        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE): return BETTER
        if st != cp_model.INFEASIBLE: result = UNKNOWN
    return result


def _pair_gaps(b, adj, ext, L, n_steps, color, q, target, limit_s):
    root = max(ext, key=ext.get) if ext else b[0]; dist = {root: 0}; dq = deque([root])
    while dq:
        u = dq.popleft()
        for x in adj[u]:
            if x not in dist: dist[x] = dist[u] + 1; dq.append(x)
    mo = cp_model.CpModel(); T_ = range(n_steps)
    x = {(t, v): mo.NewBoolVar("") for t in T_ for v in b if dist[v] <= min(t, n_steps - t) and (t - dist[v]) % 2 == 0}
    for t in T_: mo.AddExactlyOne(x[t, v] for v in b if (t, v) in x)
    for (t, v), l in x.items():
        for d in (1, -1): mo.AddBoolOr([x[(t + d) % n_steps, u] for u in adj[v] if ((t + d) % n_steps, u) in x] + [l.Not()])
    occ = {v: [(t, x[t, v]) for t in T_ if (t, v) in x] for v in b}; add = [[] for _ in T_]; own = {}
    for a, E in ext.items():
        if a == root: own[a] = {0: 1}
        elif q[color[a]] == 0: own[a] = dict(occ[a])
        else:
            own[a] = {t: mo.NewBoolVar("") for t, _ in occ[a]}; mo.AddExactlyOne(own[a].values())
            for t, l in occ[a]: mo.AddImplication(own[a][t], l)
        for t, y in own[a].items(): add[t].append(E * y)
    T = [0]
    for t in T_:
        z = mo.NewIntVar(0, L, ""); mo.Add(z == T[-1] + 1 + sum(add[t])); T.append(z)
    mo.Add(T[n_steps] == L); obj = []
    for v in b:
        k = q[color[v]]; lits = [l for _, l in occ[v]]
        if k == 0: mo.AddExactlyOne(lits); continue
        mo.Add(sum(lits) >= 1); mo.Add(sum(lits) <= 1 + k); W = L - ext.get(v, 0); pts = []
        for j in range(1 + k):
            act = mo.NewBoolVar(""); need = max(j + 1, 2)
            mo.Add(sum(lits) >= need).OnlyEnforceIf(act); mo.Add(sum(lits) <= need - 1).OnlyEnforceIf(act.Not())
            z = mo.NewIntVar(0, W, ""); pos = mo.NewIntVar(-1, n_steps, ""); sel = []
            for t, l in occ[v]:
                y = mo.NewBoolVar(""); mo.AddImplication(y, l); sel.append(y)
                mo.Add(z == T[t] - (sum(ext[v] * o for s, o in own[v].items() if s < t) if v in ext else 0)).OnlyEnforceIf(y); mo.Add(pos == t).OnlyEnforceIf(y)
            mo.Add(sum(sel) == act); mo.Add(z == 0).OnlyEnforceIf(act.Not()); pts.append((act, z, pos))
        for (_, _, p0), (a1, _, p1) in zip(pts, pts[1:]): mo.Add(p1 >= p0 + 1).OnlyEnforceIf(a1)
        for j in range(1, len(pts)):
            a = pts[j][0]; g = mo.NewIntVar(0, W, ""); r = mo.NewIntVar(0, W, ""); p = mo.NewIntVar(0, W * W // 4 + 1, "")
            mo.Add(g == pts[j][1] - pts[j - 1][1]).OnlyEnforceIf(a); mo.Add(g == 0).OnlyEnforceIf(a.Not())
            mo.Add(r == W - pts[j][1] + pts[0][1]).OnlyEnforceIf(a); mo.Add(r == 0).OnlyEnforceIf(a.Not())
            mo.AddMultiplicationEquality(p, [g, r]); obj.append(p)
    mo.Add(sum(obj) >= target + 1); st = _solve(mo, limit_s)
    return PROVED if st == cp_model.INFEASIBLE else BETTER if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else UNKNOWN


def prove_block(m, walk, i, limit_s=60.0):
    """PROVED, BETTER or UNKNOWN for block i of the closed covering walk `walk` on m; limit_s applies to each solver call."""
    if not isinstance(m, Map): raise TypeError("m must be a spare.structure.Map")
    walk = m.check(walk)
    if not _is_int(i) or not 0 <= i < len(m.blocks): raise ValueError(f"block index must be an integer in 0..{len(m.blocks) - 1}")
    if isinstance(limit_s, bool) or not isinstance(limit_s, numbers.Real) or not math.isfinite(limit_s) or limit_s <= 0: raise ValueError("limit_s must be a positive finite number")
    i, limit_s = int(i), float(limit_s)
    lengths = m.block_lengths(walk); target = m.savings(walk)[i]; b, adj, ext, L = _view(m, i, lengths); q = m.excess(i, lengths[i])
    if lengths[i] == len(b): return PROVED
    if sum(q) == 1:
        c = q.index(1); return _one_added(b, adj, ext, L, [v for v in b if m.color[v] == c], target, limit_s)
    return _pair_gaps(b, adj, ext, L, lengths[i], m.color, q, target, limit_s)
