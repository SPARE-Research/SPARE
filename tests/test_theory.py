"""Exact checks of the identity, separability on small maps, and the counterexample beyond the grid."""
import random
from fractions import Fraction
import json, os, sys, unittest
sys.path[:0] = [os.path.dirname(os.path.dirname(os.path.abspath(__file__))), os.path.dirname(os.path.abspath(__file__))]
from spare import average_aoi, grow_map
from spare.structure import Map
from util import closed_walks, polyominoes, saving, separable_optimum


def random_walk(m, rng, extra):
    """Doubled random spanning tree plus random back-and-forth steps: a closed covering walk of arbitrary length."""
    w = [rng.randrange(m.P)]; seen = set(w)
    def dfs(u):
        nb = m.adj[u][:]; rng.shuffle(nb)
        for v in nb:
            if v not in seen: seen.add(v); w.append(v); dfs(v); w.append(u)
    dfs(w[0]); w.pop()
    for _ in range(extra):
        t = rng.randrange(len(w)); w[t:t + 1] = [w[t], rng.choice(m.adj[w[t]]), w[t]]
    return w



class Tests(unittest.TestCase):

    def test_identity_on_arbitrary_walks(self):
        for P, seed in [(12, 1), (30, 2), (60, 3), (120, 4)]:
            cells = grow_map(P, seed); m = Map(cells); rng = random.Random(seed)
            for k in range(5):
                w = random_walk(m, rng, 3 * k)
                assert m.aoi_from_identity(w) == average_aoi(cells, w)

    def test_identity_on_branching_map(self):
        cells = [(x, 0) for x in range(-3, 4)] + [(0, y) for y in range(-3, 4) if y] + [(1, 1), (2, 1), (1, 2), (2, 2), (3, 1)]
        m = Map(cells); assert max(len(m.at[a]) for a in m.cuts) >= 3; rng = random.Random(0)
        for k in range(10):
            w = random_walk(m, rng, k); assert m.aoi_from_identity(w) == average_aoi(cells, w)

    def test_separable_equals_enumerated(self):
        for n in (4, 5, 6, 7, 8):
            for cells in polyominoes(n):
                with self.subTest(cells=cells):
                    m = Map(cells); lengths, sep = separable_optimum(m); L = sum(lengths)
                    vals = {saving(w) for w in closed_walks(m.adj, list(range(m.P)), L)}
                    assert max(vals) == sep
                    if all(l == len(b) for l, b in zip(lengths, m.blocks)): assert len(vals) == 1          # rigid maps leave no choice
                    assert Fraction(m.P * (L - 1), 2) - Fraction(sep, L) >= m.floor(lengths)

    def test_active_blocks_small(self):
        grid33 = [(x, y) for x in range(3) for y in range(3)]
        for extra in ([(3, 0)], [(3, 1)], [(3, 1), (4, 1)], [(3, 1), (-1, 1)], [(3, 0), (-1, 2)]):
            m = Map(grid33 + extra); lengths, sep = separable_optimum(m); vals = [saving(w) for w in closed_walks(m.adj, list(range(m.P)), sum(lengths))]
            assert max(vals) == sep and any(l > len(b) for l, b in zip(lengths, m.blocks))

    def test_two_loops_at_a_shared_cut_vertex(self):
        """Two theta graphs joined at a vertex with two edges in each: both blocks can visit it twice, and they still separate."""
        def theta(o): return [(o, o + 2), (o + 2, o + 3), (o + 3, o + 1), (o, o + 4), (o + 4, o + 5), (o + 5, o + 1), (o, o + 6), (o + 6, o + 7), (o + 7, o + 1)]
        ren = {10: 2}; e = theta(0) + [(ren.get(a, a), ren.get(b, b)) for a, b in theta(8)]; ids = {v: i for i, v in enumerate(sorted({v for x in e for v in x}))}
        m = Map.from_graph(15, [(ids[a], ids[b]) for a, b in e]); lengths, sep = separable_optimum(m)
        assert sum(lengths) == 20 and max(saving(w) for w in closed_walks(m.adj, list(range(15)), 20)) == sep == 460

    def test_walks_of_the_cut_vertex_figure(self):
        """Both drawn walks are shortest, and in the second one the two loops of the larger block share only the cut vertex."""
        with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "cut_vertex_walks.json"), encoding="utf-8") as fh: D = json.load(fh)
        for key, length, a in (("bridge_case", 14, (2, 1)), ("two_block_case", 26, (0, 2))):
            walk = [tuple(c) for c in D[key]]; m = Map(sorted(set(walk))); ids = [m.order.index(c) for c in walk]
            assert len(m.check(ids)) == length == sum(separable_optimum(m)[0]) and m.order.index(a) in m.cuts
            i = max(m.at[m.order.index(a)], key=lambda k: len(m.blocks[k])); inside = [t for t in range(length) if m.block_of[ids[t], ids[(t + 1) % length]] == i]
            b = [walk[t] for t in inside]; assert b.count(a) == 2
            if key == "two_block_case":
                edges = [frozenset((walk[t], walk[(t + 1) % length])) for t in inside]; at_a = [e for e in set(edges) if a in e]
                assert len(at_a) == 2 and all(edges.count(e) == 2 for e in at_a)
                k = b.index(a); b = b[k:] + b[:k]; j = b.index(a, 1); assert not set(b[1:j]) & set(b[j + 1:])

    def test_separability_fails_without_the_degree_limit(self):
        e = [(h, l) for h in (0, 1) for l in (2, 3, 4, 5)] + [(h, l) for h in (0, 6) for l in (7, 8, 9, 10)]
        m = Map.from_graph(11, e); lengths, sep = separable_optimum(m); assert lengths == [8, 8] and sep == 192
        assert max(saving(w) for w in closed_walks(m.adj, list(range(11)), 16)) == 224

    def test_path_maps_have_chains_of_blocks(self):
        for seed in range(20):
            m = Map(grow_map(80, seed))
            assert all(len(m.at[a]) == 2 for a in m.cuts)
            for b in m.blocks:
                n1 = sum(m.color[v] for v in b); assert abs(len(b) - 2 * n1) <= 1 and sum(v in m.cuts for v in b) <= 2


if __name__ == "__main__":
    unittest.main(verbosity=2)
