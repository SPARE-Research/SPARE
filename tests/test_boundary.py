"""Input that the engine's own check would accept through Python indexing or integer conversion must be rejected here."""
import math
import os, sys, unittest
sys.path[:0] = [os.path.dirname(os.path.dirname(os.path.abspath(__file__))), os.path.dirname(os.path.abspath(__file__))]
import numpy as np
from fractions import Fraction
from spare import InvalidMap, InvalidWalk, average_aoi, check_map, check_walk, plan
from spare.certify import prove_block
from spare.engine import metrics
from spare.structure import Map, _bind, certificate

PAIR = [(0, 0), (1, 0)]


class Tests(unittest.TestCase):

    def test_engine_check_is_permissive_and_boundary_is_not(self):
        coords = sorted(PAIR)
        assert metrics.validate_walk([0, -1], coords, set(coords), PAIR)[0]            # evaluated engine, kept unchanged
        with self.assertRaises(InvalidWalk): check_walk(PAIR, [0, -1])

    def test_invalid_walks(self):
        for walk in [[0, -1], [False, True], [0, True], [0, 1.4], [0, 1.0], [0, "1"], [0, None], [0, 2], [np.bool_(False), np.bool_(True)], [0, math.nan], [], [0], [0, 0], 7]:
            with self.subTest(case=repr(walk)):
                with self.assertRaises(InvalidWalk): check_walk(PAIR, walk)
                with self.assertRaises(InvalidWalk): average_aoi(PAIR, walk)

    def test_wrap_step_and_coverage(self):
        line = [(0, 0), (1, 0), (2, 0)]
        with self.assertRaisesRegex(InvalidWalk, "step 2"): check_walk(line, [0, 1, 2])   # last-to-first step is not an edge
        with self.assertRaisesRegex(InvalidWalk, "not visited"): check_walk(line, [0, 1])
        assert check_walk(line, np.array([0, 1, 2, 1])) == [0, 1, 2, 1]

    def test_invalid_maps(self):
        for cells in [[], [(0, 0)], [(0, 0), (2, 0)], [(0, 0), (1, 1)], [(0, 0), (0, 0)], [(0, 0), (1.0, 0)], [(0, 0), (True, 0)], [(0, 0), (1, 0, 0)], [(0, 0), 1], 3]:
            with self.subTest(case=repr(cells)):
                with self.assertRaises(InvalidMap): check_map(cells)
                with self.assertRaises(InvalidMap): plan(cells, limit_s=30)

    def test_invalid_options(self):
        for kw in [dict(limit_s=5), dict(limit_s=float("nan")), dict(limit_s=True), dict(mode="other"), dict(seed=1.5), dict(max_attempts=-1)]:
            with self.subTest(case=repr(kw)):
                with self.assertRaises(ValueError): plan(PAIR, **{"limit_s": 30, **kw})

    def test_known_values(self):
        assert average_aoi(PAIR, [0, 1]) == 1                                           # P (P-1) / 2
        ring = [(0, 0), (1, 0), (1, 1), (0, 1)]
        assert average_aoi(ring, [0, 1, 3, 2]) == 6
        P = 7; line = [(i, 0) for i in range(P)]; w = list(range(P)) + list(range(P - 2, 0, -1))
        assert average_aoi(line, w) == Fraction(4 * P * P - 5 * P, 6)                    # retraced path

    def test_generator_input(self):
        from spare import grow_map
        for P in (2.2, 3.0, math.nan, math.inf, 1, 0, -4, True, np.bool_(True), "5", None):
            with self.subTest(P=repr(P)), self.assertRaises(ValueError): grow_map(P, 9)
        for seed in (-1, 1.5, True, np.bool_(False), None, math.nan):
            with self.subTest(seed=repr(seed)), self.assertRaises(ValueError): grow_map(5, seed)
        assert grow_map(np.int64(6), np.int64(9)) == grow_map(6, 9) and len(grow_map(6, 9)) == 6

    def test_proof_entry_point_checks_its_input(self):
        m = Map([(0, 0), (0, 1), (0, 2)]); w = [0, 1, 2, 1]
        assert prove_block(m, w, 1) == "proved"
        for bad in ([0, 1], [0, 1, 2], [0, -1], [False, True, 2, 1], [0, 1.0, 2, 1]):
            with self.subTest(walk=bad), self.assertRaises(InvalidWalk): prove_block(m, bad, 1)
        for i in (-1, 2, True, 0.0, None):
            with self.subTest(block=i), self.assertRaises(ValueError): prove_block(m, w, i)
        for t in (0, -1, math.nan, math.inf, True, "5"):
            with self.subTest(limit=t), self.assertRaises(ValueError): prove_block(m, w, 1, limit_s=t)
        with self.assertRaises(TypeError): prove_block([(0, 0), (0, 1)], [0, 1], 0)

    def test_general_graph_input(self):
        g = Map.from_graph(4, [(0, 1), (1, 2), (2, 3), (3, 0)]); assert prove_block(g, [0, 1, 2, 3], 0) == "proved"
        for bad in ([0, 2, 1, 3], [0, 1], [0, 1, 2, 4]):
            with self.subTest(walk=bad), self.assertRaises(InvalidWalk): prove_block(g, bad, 0)
        for P, e in ((3, [(0, 1), (1, 2), (2, 0)]), (4, [(0, 1), (2, 3)]), (2, [(0, 1), (1, 0)]), (2, [(0, 0)]), (2, [(0, 2)]), (2.0, [(0, 1)])):
            with self.subTest(edges=e), self.assertRaises(InvalidMap): Map.from_graph(P, e)

    def test_certificate_belongs_to_one_result(self):
        m = Map([(0, 0), (0, 1)]); r = plan(m.cells, limit_s=26, max_attempts=0); info = r["info"]
        assert r["certificate"]["status"] == "optimal_shortest"
        assert certificate(m, [0, 1, 0, 1], info)["status"] == "unmatched"              # same AoI, other walk
        assert certificate(m, r["walk"], {**info, "cost_final": 0.5})["status"] == "unmatched"
        assert certificate(Map([(5, 5), (5, 6)]), r["walk"], info)["status"] == "unmatched"
        assert certificate(m, r["walk"], {})["status"] == "unmatched"
        with self.assertRaises(InvalidWalk): certificate(m, [0, -1], info)

    def test_longer_is_not_yet_better_and_late_proofs_do_not_count(self):
        """Rebind edited reports to reach the branches that the engine takes rarely."""
        m = Map([(0, 0), (0, 1)]); info = dict(plan(m.cells, limit_s=26, max_attempts=0)["info"])
        w = [0, 1, 0, 1]; _bind(m, w, info); assert certificate(m, w, info)["status"] == "longer"
        info["cost_construct"] = 2.0; info["strata"] = []; info["trace"] = []; _bind(m, w, info); assert certificate(m, w, info)["status"] == "beats_shortest"
        info["construct"] = {**info["construct"], "n_nonham_blocks": 1, "n_nonham_proven_opt_con": 0}
        info["strata"] = [{"L": 4, "status": "OPTIMAL", "cost": 1.0}]; _bind(m, w, info); assert certificate(m, w, info)["status"] == "open"

    def test_maps_file_matches_generator(self):
        import csv, hashlib, json
        from spare import grow_map
        with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "maps.csv"), newline="", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        assert len(rows) == 238 and sum(r["set"] == "confirmation" for r in rows) == 180
        for r in rows[::7]:
            cells = check_map(grow_map(int(r["P"]), int(r["seed"])))
            assert hashlib.sha256(json.dumps(sorted(map(list, cells))).encode()).hexdigest()[:16] == r["digest"]


if __name__ == "__main__":
    unittest.main(verbosity=2)
