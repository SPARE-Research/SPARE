"""CP-SAT calls with a deterministic work limit; the wall limit is only a safety bound and is recorded when it binds."""
import time
import ortools
from ortools.sat.python import cp_model

VERSION = {"ortools": ortools.__version__}
STATS = []


def solve(model, det, wall_left, kind):
    s = cp_model.CpSolver()
    s.parameters.num_workers = 1
    s.parameters.random_seed = 0
    s.parameters.max_deterministic_time = float(det)
    s.parameters.max_time_in_seconds = max(0.5, float(wall_left))
    t0 = time.time()
    st = s.Solve(model)
    wall = time.time() - t0
    rec = {"kind": kind, "status": s.StatusName(st), "det": round(s.response_proto.deterministic_time, 4), "wall": round(wall, 3)}
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        rec["obj"] = s.ObjectiveValue(); rec["bound"] = s.BestObjectiveBound()
    rec["wall_truncated"] = bool(st not in (cp_model.OPTIMAL, cp_model.INFEASIBLE) and wall >= max(0.5, wall_left) - 0.05
                                 and s.response_proto.deterministic_time < det - 1e-6)
    STATS.append(rec)
    return s, st


def summary():
    by = {}
    for r in STATS:
        d = by.setdefault(r["kind"], {"calls": 0, "optimal": 0, "feasible": 0, "other": 0, "det": 0.0,
                                      "wall": 0.0, "wall_truncated": 0})
        d["calls"] += 1; d["det"] += r["det"]; d["wall"] += r["wall"]; d["wall_truncated"] += r["wall_truncated"]
        k = {"OPTIMAL": "optimal", "FEASIBLE": "feasible"}.get(r["status"], "other")
        d[k] += 1
    for d in by.values():
        d["det"] = round(d["det"], 2); d["wall"] = round(d["wall"], 2)
    return by
