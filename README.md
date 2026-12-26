# SPARE: Separable Placement of Added Revisits

Reference code for periodic patrols that minimize the average age of information (AoI) on connected grid maps. Every cell of a map is a point of interest, the vehicle crosses one edge per slot, and it repeats one closed walk that visits every cell.

At the shortest possible period, the AoI of a walk separates over the biconnected blocks of the map. SPARE seeks a shortest walk for each block, optimizes the few added visits block by block, and then searches longer walks. The block program is exact as long as no cell can be visited more than twice within a block; otherwise it is a surrogate, and the certificate says so.

## Install

Python 3.11 with the packages in `requirements.txt`:

```
python -m pip install -r requirements.txt
```

## Use

```python
from spare import grow_map, plan

cells = grow_map(P=100, seed=7)          # or any connected list of (x, y) integer cells
result = plan(cells, limit_s=60)
print(float(result["aoi"]), len(result["walk"]), result["certificate"]["status"])
```

`walk` lists vertex numbers. Vertex `i` is the `i`-th cell in lexicographic order, and the step from the last to the first entry belongs to the walk. `aoi` is an exact fraction. `limit_s` must be at least 25 s, because the engine keeps 20 s of it as a reserve for a clean stop. Invalid maps, walks, seeds and options raise an error.

`certificate` describes this one result. Its status is:

| status | meaning |
|---|---|
| `optimal_shortest` | minimum AoI among all covering walks of the shortest length |
| `beats_shortest` | longer than the shortest length and strictly fresher than the certified best shortest walk |
| `longer` | longer than the shortest length and not strictly fresher; nothing is claimed |
| `check_triples` | all blocks finished, but a third visit to a cell is possible, where the block program is only a bound; run `spare.certify.prove_block` |
| `open` | a shortest length, or a block value at that length, is not proved |
| `unmatched` | map, walk and report do not come from the same `plan` call; nothing is claimed |

No status is a claim about walks of other lengths. A longer walk can be fresher; `data/longer_map.json` is an example. The planner does not always prove the shortest length.

## Layout

| path | content |
|---|---|
| `spare/api.py` | checked input and output, exact AoI |
| `spare/structure.py` | blocks, exact AoI identity, floor, certificate conditions |
| `spare/certify.py` | independent proof of a block value |
| `spare/maps.py` | map generator |
| `spare/engine/` | evaluated planner |
| `tests/` | exact checks and solver runs |
| `data/`, `figures/` | aggregated results and figure drivers |
| `docs/SCOPE.md` | what is measured, what can be reproduced, variants, known limits |

## Tests

The tests use the standard library runner. The solver tests take about 75 s, the others less than 30 s.

```
python tests/test_boundary.py
python tests/test_theory.py
python tests/test_solvers.py
```

## Figures

```
cd figures && for f in fig*.py; do python "$f"; done
```

The drivers read `data/` and write vector PDFs to `figures/out/`. They expect Times New Roman; set `TNR_TTF` to the font file if it is not found. The font is not included.

## License

The authors have not yet chosen a license for this package.
