"""AoI evaluators and the walk check used by the evaluated planner. Strict input checks live in spare.api."""
import numpy as np


def longrun_cost(walk, is_poi):
    w = np.asarray(walk, dtype=np.int64)
    L = w.size
    pos = np.nonzero(is_poi[w])[0]
    nodes = w[pos]
    if np.unique(nodes).size != int(is_poi.sum()):
        return float("inf")
    order = np.lexsort((pos, nodes))
    n_s, p_s = nodes[order], pos[order]
    same = n_s[1:] == n_s[:-1]
    g_in = (p_s[1:] - p_s[:-1])[same]
    first = np.ones(n_s.size, bool); first[1:] = ~same
    last = np.ones(n_s.size, bool); last[:-1] = ~same
    g_wrap = p_s[first] + L - p_s[last]
    g = np.concatenate([g_in, g_wrap]).astype(np.float64)
    return float((g * (g - 1)).sum() / (2.0 * L))


def longrun_by_simulation(walk, poi_ids, periods=3):
    L = len(walk)
    idx = {p: i for i, p in enumerate(poi_ids)}
    age = [10 ** 9] * len(poi_ids)
    for t in range(L):
        age = [a + 1 for a in age]
        i = idx.get(walk[t % L])
        if i is not None:
            age[i] = 0
    tot = 0
    for t in range(L, L * (1 + periods)):
        age = [a + 1 for a in age]
        i = idx.get(walk[t % L])
        if i is not None:
            age[i] = 0
        tot += sum(age)
    return tot / (L * periods)


def finite_horizon_cost(walk, poi_ids, T=10000):
    L = len(walk)
    idx = {p: i for i, p in enumerate(poi_ids)}
    last = [0] * len(poi_ids)
    total = 0
    for t in range(1, T + 1):
        v = walk[t % L]
        i = idx.get(v)
        if i is not None:
            seg = t - last[i]
            total += seg * (seg - 1) // 2
            last[i] = t
    for i in range(len(poi_ids)):
        seg = T + 1 - last[i]
        total += seg * (seg - 1) // 2
    return total / (T + 1.0)


def validate_walk(walk, coords, allowed, pois):
    L = len(walk)
    if L < 1:
        return False, "empty"
    for t in range(L):
        a, b = coords[walk[t]], coords[walk[(t + 1) % L]]
        if a not in allowed or b not in allowed:
            return False, f"node not permitted at {t}"
        if abs(a[0] - b[0]) + abs(a[1] - b[1]) != 1:
            if not (L == 1):
                return False, f"non-adjacent step at {t}: {a}->{b}"
    seen = {coords[v] for v in walk}
    miss = [p for p in pois if tuple(p) not in seen]
    if miss:
        return False, f"{len(miss)} PoIs unvisited"
    return True, "ok"
