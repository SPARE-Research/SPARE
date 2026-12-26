"""View of one block with local vertex numbers."""
import numpy as np


class SubGrid:

    def __init__(self, g, verts):
        self.verts = sorted(verts)
        loc = {v: i for i, v in enumerate(self.verts)}
        self.V = len(self.verts)
        self.edges = [(loc[a], loc[b]) for (a, b) in g.edges if a in loc and b in loc]
        self.E = len(self.edges)
        self.adj = [[] for _ in range(self.V)]
        for a, b in self.edges:
            self.adj[a].append(b); self.adj[b].append(a)
        self.is_poi = np.ones(self.V, bool)
        self.poi_ids = list(range(self.V))
        self.loc = loc


def bfs_tree_hint(sg):
    par = {0: None}; order = [0]
    for u in order:
        for v in sg.adj[u]:
            if v not in par:
                par[v] = u; order.append(v)
    eid = {}
    for e, (a, b) in enumerate(sg.edges):
        eid[(a, b)] = e; eid[(b, a)] = e
    mult = [0] * sg.E
    for v, u in par.items():
        if u is not None:
            mult[eid[(u, v)]] = 2
    return mult
