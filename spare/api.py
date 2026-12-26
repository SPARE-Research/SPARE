"""Checked public boundary.

The engine in spare.engine is the evaluated code. It assumes valid input: its own walk check relies on Python indexing and
integer conversion, so values such as -1, False or 1.4 would pass there. Every function below therefore validates its
input strictly before the engine sees it, and validates the walk that the engine returns. The engine itself is unchanged.
"""
from __future__ import annotations
import numbers, time
from collections import deque
from fractions import Fraction


class InvalidMap(ValueError):
    """The cells do not form a valid connected map."""


class InvalidWalk(ValueError):
    """The sequence is not a closed covering walk of the map."""


def _is_int(x):
    return isinstance(x, numbers.Integral) and not isinstance(x, bool) and type(x).__name__ not in ("bool_", "bool")


def check_map(cells):
    """Return the cells as a tuple of (x, y) integer pairs in the given order, or raise InvalidMap."""
    try:
        cells = list(cells)
    except TypeError as e:
        raise InvalidMap("cells must be a sequence of (x, y) pairs") from e
    out = []
    for c in cells:
        try:
            pair = tuple(c)
        except TypeError as e:
            raise InvalidMap(f"cell {c!r} is not an (x, y) pair") from e
        if len(pair) != 2 or not all(_is_int(v) for v in pair):
            raise InvalidMap(f"cell {c!r} must consist of two integers")
        out.append((int(pair[0]), int(pair[1])))
    if len(out) < 2:
        raise InvalidMap("a map needs at least two cells")
    s = set(out)
    if len(s) != len(out):
        raise InvalidMap("duplicate cell")
    seen, q = {out[0]}, deque([out[0]])
    while q:
        x, y = q.popleft()
        for n in ((x + 1, y), (x - 1, y), (x, y + 1), (x, y - 1)):
            if n in s and n not in seen:
                seen.add(n); q.append(n)
    if len(seen) != len(s):
        raise InvalidMap("the map is not connected")
    return tuple(out)


def _walk_ids(walk, P):
    try:
        walk = list(walk)
    except TypeError as e:
        raise InvalidWalk("walk must be a sequence of vertex numbers") from e
    for t, v in enumerate(walk):
        if not _is_int(v):
            raise InvalidWalk(f"entry {t} ({v!r}) is not an integer")
        if not 0 <= v < P:
            raise InvalidWalk(f"entry {t} ({v!r}) is outside 0..{P - 1}")
    if len(walk) < 2:
        raise InvalidWalk("a closed walk needs at least two steps")
    return [int(v) for v in walk]


def check_graph_walk(P, adjacent, walk):
    """Validate a closed covering walk on vertices 0..P-1; adjacent(u, v) tells whether two vertices share an edge."""
    walk = _walk_ids(walk, P)
    for t, v in enumerate(walk):
        if not adjacent(v, walk[(t + 1) % len(walk)]):
            raise InvalidWalk(f"step {t} does not join adjacent cells")
    if len(set(walk)) != P:
        raise InvalidWalk(f"{P - len(set(walk))} cells are not visited")
    return walk


def check_walk(cells, walk):
    """Validate a closed covering walk given as vertex numbers in 0..P-1.

    Vertex i is the i-th cell in lexicographic order. The step from the last to the first vertex is part of the walk.
    Returns a list of ints or raises InvalidWalk.
    """
    c = sorted(check_map(cells))
    return check_graph_walk(len(c), lambda u, v: abs(c[u][0] - c[v][0]) + abs(c[u][1] - c[v][1]) == 1, walk)


def average_aoi(cells, walk):
    """Exact long-run average AoI summed over all cells, in slots, as a Fraction."""
    walk = check_walk(cells, walk); L = len(walk); last, first, total = {}, {}, 0
    for t, v in enumerate(walk):
        if v in last:
            g = t - last[v]; total += g * (g - 1)
        else:
            first[v] = t
        last[v] = t
    for v in first:
        g = first[v] + L - last[v]; total += g * (g - 1)
    return Fraction(total, 2 * L)


def plan(cells, limit_s=600.0, mode="full", seed=0, max_attempts=None):
    """Run the evaluated planner on a checked map.

    mode: "full", "block_program_only", "diverse_subgraphs_only" or "length_only".
    limit_s: wall-clock limit in seconds, at least 25. The engine keeps 20 s of it as a reserve for a clean stop.
    Returns a dict with the checked walk, its exact AoI, the solver report `info`, and `certificate`.
    The certificate holds for exactly this map, walk and report; see spare.structure.certificate for its limits.
    """
    from .engine import planner
    from .engine.grid import Grid
    from .structure import Map, _bind, certificate
    cells = check_map(cells)
    if mode not in ("full", "block_program_only", "diverse_subgraphs_only", "length_only"):
        raise ValueError(f"unknown mode {mode!r}")
    if not _is_int(seed):
        raise ValueError("seed must be an integer")
    if isinstance(limit_s, bool) or not isinstance(limit_s, numbers.Real) or not 25 <= limit_s < float("inf"):
        raise ValueError("limit_s must be a finite number of at least 25")
    params = {"mode": mode, "seed": int(seed)}
    if max_attempts is not None:
        if not _is_int(max_attempts) or max_attempts < 0:
            raise ValueError("max_attempts must be a nonnegative integer")
        params["max_attempts"] = int(max_attempts)
    walk, info = planner.solve(Grid(cells), params, time.time(), float(limit_s))
    walk = check_walk(cells, walk)
    m = Map(cells); _bind(m, walk, info)
    return {"walk": walk, "aoi": average_aoi(cells, walk), "certificate": certificate(m, walk, info), "info": info}
