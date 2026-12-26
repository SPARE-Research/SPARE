"""Euler circuit of an even connected multigraph (Hierholzer)."""


def euler_circuit(g, mult, start):
    adj = [[] for _ in range(g.V)]
    cnt = list(mult)
    for e, (u, v) in enumerate(g.edges):
        for _ in range(mult[e]):
            adj[u].append((v, e)); adj[v].append((u, e))
    ptr = [0] * g.V
    stack, out = [start], []
    while stack:
        u = stack[-1]
        while ptr[u] < len(adj[u]) and cnt[adj[u][ptr[u]][1]] == 0:
            ptr[u] += 1
        if ptr[u] == len(adj[u]):
            out.append(stack.pop())
        else:
            v, e = adj[u][ptr[u]]; cnt[e] -= 1; stack.append(v)
    out.pop()
    return out[::-1]
