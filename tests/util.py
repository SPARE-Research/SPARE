"""Small exhaustive tools shared by the tests."""
import collections, itertools


def closed_walks(adj, verts, L):
    """All closed covering walks of length L that start at verts[0]."""
    root = verts[0]; dist = {root: 0}; dq = collections.deque([root])
    while dq:
        u = dq.popleft()
        for x in adj[u]:
            if x not in dist: dist[x] = dist[u] + 1; dq.append(x)
    w, cnt = [root], collections.Counter([root])
    def rec():
        if len(w) == L:
            if len(cnt) == len(verts) and root in adj[w[-1]]: yield tuple(w)
            return
        if len(verts) - len(cnt) > L - len(w): return
        for x in adj[w[-1]]:
            if dist[x] <= L - len(w):
                w.append(x); cnt[x] += 1
                yield from rec()
                w.pop(); cnt[x] -= 1
                if not cnt[x]: del cnt[x]
    yield from rec()


def polyominoes(n):
    """Free polyominoes with n cells."""
    def canon(c):
        best = None
        for f in range(8):
            d = [(x, y) if f < 4 else (-x, y) for x, y in c]
            for _ in range(f % 4): d = [(y, -x) for x, y in d]
            mx, my = min(x for x, _ in d), min(y for _, y in d); d = tuple(sorted((x - mx, y - my) for x, y in d))
            if best is None or d < best: best = d
        return best
    cur = {((0, 0),)}
    for _ in range(n - 1):
        cur = {canon(p + (d,)) for p in cur for x, y in p for d in ((x + 1, y), (x - 1, y), (x, y + 1), (x, y - 1)) if d not in p}
    return sorted(cur)


def pair_sum(g): return (sum(g) ** 2 - sum(x * x for x in g)) // 2


def saving(w):
    L = len(w); pos = collections.defaultdict(list)
    for t, v in enumerate(w): pos[v].append(t)
    return sum(pair_sum([(p[(j + 1) % len(p)] - p[j]) % L or L for j in range(len(p))]) for p in pos.values())


def separable_optimum(m):
    """(lengths, K + sum of S_B) from block enumeration; every foreign side is attached as one excursion."""
    lengths, walks = [], []
    for b in m.blocks:
        ab = {v: [u for u in m.adj[v] if u in set(b)] for v in b}; n = 2 if len(b) == 2 else len(b) + len(b) % 2
        while next(closed_walks(ab, b, n), None) is None: n += 2
        lengths.append(n); walks.append(ab)
    L = sum(lengths); total = m.cut_term(lengths)
    for i, b in enumerate(m.blocks):
        n = lengths[i]
        if n == len(b): continue
        items = [(a, m.side_time(a, k, lengths)) for a in b if a in m.cuts for k in m.at[a] if k != i]; best = 0
        for w in closed_walks(walks[i], b, n):
            pos = collections.defaultdict(list)
            for t, v in enumerate(w): pos[v].append(t)
            for ch in itertools.product(*[pos[a] for a, _ in items]):
                add = [0] * n; own = collections.Counter()
                for (a, e), t in zip(items, ch): add[t] += e; own[a, t] += e
                T = [0]
                for t in range(n): T.append(T[-1] + 1 + add[t])
                s = 0
                for v, p in pos.items():
                    if len(p) > 1: s += pair_sum([(T[p[j + 1]] - T[p[j]] if j + 1 < len(p) else L - T[p[j]] + T[p[0]]) - own[v, p[j]] for j in range(len(p))])
                best = max(best, s)
        total += best
    return lengths, total
