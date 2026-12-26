"""Grid graph of a map; vertices are numbered in lexicographic order of their coordinates."""
from __future__ import annotations
from collections import deque
import numpy as np


class Grid:

    def __init__(self, pois):
        self.coords = sorted(set(tuple(p) for p in pois))
        self.id = {c: i for i, c in enumerate(self.coords)}
        self.V = len(self.coords)
        self.is_poi = np.zeros(self.V, bool)
        for p in pois:
            self.is_poi[self.id[tuple(p)]] = True
        self.poi_ids = [self.id[tuple(p)] for p in pois]
        self.P = len(self.poi_ids)
        self.adj = [[] for _ in range(self.V)]
        self.edges = []
        for (x, y), i in self.id.items():
            for c in ((x + 1, y), (x, y + 1)):
                j = self.id.get(c)
                if j is not None:
                    self.edges.append((i, j)); self.adj[i].append(j); self.adj[j].append(i)
        self.E = len(self.edges)
        self.color = np.array([(x + y) & 1 for (x, y) in self.coords], np.int8)
        self._dist = {}

    def bfs(self, s: int) -> np.ndarray:
        d = self._dist.get(s)
        if d is None:
            d = np.full(self.V, -1, np.int32); d[s] = 0; q = deque([s])
            while q:
                u = q.popleft()
                for v in self.adj[u]:
                    if d[v] < 0:
                        d[v] = d[u] + 1; q.append(v)
            self._dist[s] = d
        return d
