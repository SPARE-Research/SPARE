"""Run the real solvers on small and medium maps."""
import json, os, time
from fractions import Fraction
import os, sys, unittest
sys.path[:0] = [os.path.dirname(os.path.dirname(os.path.abspath(__file__))), os.path.dirname(os.path.abspath(__file__))]
from spare import average_aoi, grow_map, plan
from spare.certify import BETTER, PROVED, prove_block
from spare.engine import euler, fullmap, placement, shortest, subgrid
from spare.engine.grid import Grid
from spare.structure import Map
from util import closed_walks, polyominoes, saving, separable_optimum

DATA = os.path.join(os.path.dirname(__file__), "..", "data")


def read_json(name):
    with open(os.path.join(DATA, name), encoding="utf-8") as fh:
        return json.load(fh)


EX = read_json("example.json")
CELLS = [tuple(c) for c in EX["growth_order"]]



class Tests(unittest.TestCase):

    def test_shortest_block_walks_match_enumeration(self):
        for cells in [p for p in polyominoes(9) if len(Map(p).blocks) == 1]:
            g = Grid(cells); m = Map(cells); mult, L, lb, opt, *_ = shortest.shortest_block_walk(subgrid.SubGrid(g, range(g.V)), g.coords, time_s=10)
            assert opt and L == separable_optimum(m)[0][0] and sum(mult) == L

    def test_block_program_matches_enumeration(self):
        for extra in ([], [(3, 1)], [(3, 1), (4, 1), (5, 1)], [(3, 0), (-1, 2)]):
            cells = [(x, y) for x in range(3) for y in range(3)] + extra; g = Grid(cells); m = Map(cells); lengths, sep = separable_optimum(m); L = sum(lengths)
            w = next(iter(closed_walks(m.adj, list(range(m.P)), L))); b = next(set(b) for b in m.blocks if len(b) == 9)
            wB, ext = placement.project_on_block(g, list(w), b); new, status, _, q = placement.block_program(g, b, wB, ext, L, time_s=20)
            assert status == "OPTIMAL" and max(q) == 1 and saving(new) == sep

    def test_worked_example(self):
        r = plan(CELLS, limit_s=40)
        assert r["aoi"] == Fraction(5651, 4) and len(r["walk"]) == 64                     # 1412.75
        assert r["certificate"]["status"] == "optimal_shortest"
        assert Fraction(r["info"]["construct"]["p1_cost"]) == Fraction(5733, 4)           # first Euler circuit, 1433.25
        m = Map(CELLS); w = r["walk"]; act = [i for i, l in enumerate(m.block_lengths(w)) if l > len(m.blocks[i])]
        assert len(act) == 2 and all(prove_block(m, w, i) == PROVED for i in act)
        assert m.floor(m.block_lengths(w)) == Fraction(11241, 8) and m.cut_term(m.block_lengths(w)) == Fraction(1103, 8) * 64

    def test_certifier_detects_a_worse_walk(self):
        m = Map(CELLS); w = EX["walks"]["first"]["w"]
        act = [i for i, l in enumerate(m.block_lengths(w)) if l > len(m.blocks[i])]
        assert average_aoi(CELLS, w) == Fraction(5733, 4) and all(prove_block(m, w, i) == BETTER for i in act)

    def test_longer_walk_is_fresher(self):
        """Exact optimum for the periods 54 and 58 on the map whose only non-bridge block has six cells and seven edges."""
        cells = [tuple(c) for c in read_json("longer_map.json")["growth_order"]]; g = Grid(cells); root = g.poi_ids[0]
        tree = shortest.doubled_bfs_tree_walk(g); path = [g.id[c] for c in cells]; retraced = path + path[-2:0:-1]
        assert average_aoi(cells, retraced) == 575 and len(tree) == 58
        r = plan(cells, limit_s=45, mode="length_only", max_attempts=0)
        s = {x["L"]: x for x in r["info"]["strata"]}
        assert s[54]["status"] == "OPTIMAL" and abs(s[54]["cost"] - 15625 / 27) < 1e-9
        if 58 in s and s[58]["status"] == "OPTIMAL": assert abs(s[58]["cost"] - 575) < 1e-9

    def test_triple_visit_is_outside_the_block_program(self):
        """On K(2,4) one hub can be visited three times. The planner's objective then undercounts, the certifier does not."""
        m = Map.from_graph(6, [(h, l) for h in (0, 1) for l in (2, 3, 4, 5)])
        best = max((saving(w), w) for w in closed_walks(m.adj, list(range(6)), 8)); single = min((saving(w), w) for w in closed_walks(m.adj, list(range(6)), 8))
        assert max(m.excess(0, 8)) == 2 and prove_block(m, list(best[1]), 0) == PROVED
        if single[0] < best[0]: assert prove_block(m, list(single[1]), 0) == BETTER

    def test_modes_on_a_medium_map(self):
        for mode in ["full", "block_program_only", "diverse_subgraphs_only", "length_only"]:
            with self.subTest(case=repr(mode)):
                cells = grow_map(120, 7); r = plan(cells, limit_s=32, mode=mode); m = Map(cells)
                assert m.aoi_from_identity(r["walk"]) == r["aoi"] and r["certificate"]["length_proved"]
                if len(r["walk"]) == r["certificate"]["shortest_length"]: assert r["aoi"] >= r["certificate"]["floor"]


if __name__ == "__main__":
    unittest.main(verbosity=2)
