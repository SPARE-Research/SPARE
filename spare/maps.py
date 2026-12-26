"""Map generator of the connected benchmark: a self-avoiding growth that restarts when it is trapped."""
import numpy as np
from .api import _is_int


def grow_map(P, seed):
    """Cells in order of growth. Consecutive cells are adjacent, so the order is a Hamiltonian path of the map."""
    if not _is_int(P) or P < 2:
        raise ValueError("P must be an integer of at least 2")
    if not _is_int(seed) or seed < 0:
        raise ValueError("seed must be a nonnegative integer")
    P, seed = int(P), int(seed)
    sub = 0
    while True:
        rng = np.random.default_rng([seed, sub]); pts = [(0, 0)]; occ = {(0, 0)}; ok = True
        while len(pts) < P:
            x, y = pts[-1]; nb = [(x + 1, y), (x - 1, y), (x, y + 1), (x, y - 1)]; placed = False
            for _ in range(10000):
                c = nb[int(rng.integers(4))]
                if c not in occ:
                    pts.append(c); occ.add(c); placed = True; break
                if all(n in occ for n in nb):
                    break
            if not placed:
                ok = False; break
        if ok:
            return tuple(pts)
        sub += 1
