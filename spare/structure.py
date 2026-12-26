"""Block structure of a map, the exact AoI identity, the closed-form floor and the certificate conditions."""
from __future__ import annotations
import collections, hashlib, json
from fractions import Fraction
import networkx as nx
from .api import InvalidMap, _is_int, check_graph_walk, check_map


class Map:
    """Vertices are numbered in lexicographic order of the cells, as in the planner."""

    def __init__(self, cells):
        self.cells = check_map(cells); self.order = sorted(self.cells); self.P = len(self.order)
        ix = {c: i for i, c in enumerate(self.order)}
        self.edges = [(i, ix[n]) for (x, y), i in ix.items() for n in ((x + 1, y), (x, y + 1)) if n in ix]
        self._build()

    @classmethod
    def from_graph(cls, P, edges):
        """Any connected bipartite graph; used by the tests to show why the grid's degree limit matters."""
        if not _is_int(P) or P < 2: raise InvalidMap("P must be an integer of at least 2")
        edges = [tuple(e) for e in edges]
        if any(len(e) != 2 or not all(_is_int(v) and 0 <= v < P for v in e) or e[0] == e[1] for e in edges): raise InvalidMap("edges must join two different vertices in 0..P-1")
        G = nx.Graph(); G.add_nodes_from(range(P)); G.add_edges_from(edges)
        if G.number_of_edges() != len(edges): raise InvalidMap("duplicate edge")
        if not nx.is_connected(G) or not nx.is_bipartite(G): raise InvalidMap("the graph must be connected and bipartite")
        m = cls.__new__(cls); m.P = int(P); m.edges = edges; m.order = m.cells = None; m._build(); return m

    def check(self, walk):
        """The walk as a list of ints if it is a closed covering walk of this map; raises InvalidWalk otherwise."""
        return check_graph_walk(self.P, lambda u, v: (u, v) in self.block_of, walk)

    def _build(self):
        G = nx.Graph(); G.add_nodes_from(range(self.P)); G.add_edges_from(self.edges); self.graph = G
        side = nx.bipartite.color(G) if self.order is None else {v: (x + y) & 1 for v, (x, y) in enumerate(self.order)}
        self.color = [side[v] for v in range(self.P)]
        self.adj = [sorted(G[v]) for v in range(self.P)]; self.blocks = []; self.block_of = {}
        for i, comp in enumerate(nx.biconnected_component_edges(G)):
            comp = list(comp); self.blocks.append(sorted({v for e in comp for v in e}))
            for u, v in comp: self.block_of[u, v] = self.block_of[v, u] = i
        self.at = collections.defaultdict(list)
        for i, b in enumerate(self.blocks):
            for v in b: self.at[v].append(i)
        self.cuts = sorted(nx.articulation_points(G)); self.side = {}
        for a in self.cuts:
            H = G.copy(); H.remove_node(a)
            for comp in nx.connected_components(H):
                bs = {i for v in comp for i in self.at[v]}; self.side[a, next(i for i in self.at[a] if i in bs)] = bs

    def block_lengths(self, walk):
        walk = self.check(walk); c = collections.Counter(self.block_of[walk[t], walk[(t + 1) % len(walk)]] for t in range(len(walk)))
        return [c[i] for i in range(len(self.blocks))]

    def excess(self, i, length):
        """Added visits (q_0, q_1) per color class of block i for a block walk of the given length."""
        n1 = sum(self.color[v] for v in self.blocks[i]); return length // 2 - (len(self.blocks[i]) - n1), length // 2 - n1

    def side_time(self, a, i, lengths):
        """W_B(a): steps on the side of a that contains block i."""
        return sum(lengths[j] for j in self.side[a, i]) if (a, i) in self.side else sum(lengths)

    def cut_term(self, lengths):
        """K: sum over cut vertices and unordered pairs of blocks of the products of their side times."""
        k = 0
        for a in self.cuts:
            w = [self.side_time(a, i, lengths) for i in self.at[a]]; k += (sum(w) ** 2 - sum(x * x for x in w)) // 2
        return k

    def savings(self, walk):
        """s_B(w) for every block."""
        walk = self.check(walk); L = len(walk); pos = collections.defaultdict(list); out = [0] * len(self.blocks)
        for t, v in enumerate(walk): pos[v].append(t)
        for v, ps in pos.items():
            by = collections.defaultdict(list)
            for j, t in enumerate(ps):
                by[self.block_of[v, walk[(t + 1) % L]]].append((ps[(j + 1) % len(ps)] - t) % L or L)
            for i, g in by.items(): out[i] += (sum(g) ** 2 - sum(x * x for x in g)) // 2
        return out

    def aoi_from_identity(self, walk):
        walk = self.check(walk); L = len(walk); return Fraction(self.P * (L - 1), 2) - Fraction(self.cut_term(self.block_lengths(walk)) + sum(self.savings(walk)), L)

    def floor(self, lengths):
        """Lower bound on the AoI of every covering walk with these block lengths."""
        L = sum(lengths); return Fraction(self.P * (L - 1), 2) - Fraction(self.cut_term(lengths), L) - Fraction(L * sum(l - len(b) for l, b in zip(lengths, self.blocks)), 4)


_REPORT = ("construct", "cost_construct", "strata", "cost_strata", "trace", "all_nonham_certified_opt", "cost_final")


def _fingerprint(m, walk, info):
    return hashlib.sha256(json.dumps([m.order, list(walk), [info.get(k) for k in _REPORT]], default=str).encode()).hexdigest()


def _bind(m, walk, info):
    """Called by spare.api.plan only: ties the report to the walk that was returned with it."""
    info["binding"] = _fingerprint(m, walk, info)


def _length_at_second_pass(info):
    """Period of the walk when the second pass of the block program ran (after the full-map stage)."""
    length, cost = info["construct"]["L0"], info["cost_construct"]
    for x in info["strata"]:
        if x["cost"] < cost - 1e-12: length, cost = x["L"], x["cost"]
    return length


def certificate(m, walk, info):
    """What the solver report of one plan() call proves about the walk returned by that call.

    optimal_shortest  minimum AoI among all covering walks of the shortest length
    beats_shortest    longer than the shortest length and strictly fresher than the certified best shortest walk
    longer            longer than the shortest length, but not strictly fresher; no optimality statement
    check_triples     all blocks were finished, but some color class allows a third visit, for which the block program is only
                      a lower bound on the saving; spare.certify can settle such a block
    open              a shortest length or a block value at that length is not proved
    unmatched         the walk, map and report do not belong to the same plan() result; nothing is claimed

    No status says anything about walks of other lengths. The function fails conservatively: whatever cannot be matched or
    established is reported as unmatched or open.
    """
    walk = m.check(walk)
    if not isinstance(info, dict) or info.get("binding") != _fingerprint(m, walk, info):
        return {"status": "unmatched", "length": len(walk)}
    con = info["construct"]; best = con["L0_lower_bound"]; proved = bool(con["all_blocks_exact_opt"]) and con["L0"] == best
    # A block may be finished during construction, or later. A later proof counts only if the walk still had the shortest length.
    in_time = con["n_nonham_proven_opt_con"] == con["n_nonham_blocks"] or _length_at_second_pass(info) == best
    finished = bool(info["all_nonham_certified_opt"]) and in_time
    rep = {"status": "open", "length": len(walk), "shortest_length": best if proved else None, "length_proved": proved, "blocks_finished": finished}
    if proved and len(walk) == best: rep["floor"] = m.floor(m.block_lengths(walk))
    if not (proved and finished) or len(walk) < best: return rep
    # The report lists (size, proved, length) of the shortest block walks without block identity; equal sizes are treated conservatively.
    if any(max(m.excess(i, l)) > 1 for n, _, l, *_ in con["blocks"] if l > n for i, b in enumerate(m.blocks) if len(b) == n):
        rep["status"] = "check_triples"
    elif len(walk) == best:
        rep["status"] = "optimal_shortest"
    else:
        # value of the certified shortest walk: the lowest cost that the run recorded at the shortest length
        ref = min([info["cost_construct"]] + [x["cost"] for x in info["strata"] if x["L"] == best] + [x[3] for x in info["trace"] if x[2] == best])
        rep["best_shortest_aoi"] = ref
        rep["status"] = "beats_shortest" if float(m.aoi_from_identity(walk)) < ref - 1e-9 * max(1.0, ref) else "longer"
    return rep
