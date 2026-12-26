"""Fig. 2: two valid shortest covering walks that visit a cut vertex a more than once (data checked in tests/test_theory.py)."""
import json
from mapdraw import *
from matplotlib.lines import Line2D
with open(os.path.join(DATA, "cut_vertex_walks.json")) as fh: D = json.load(fh)
W, H = 251, 140
fig = canvas(W, H)
A, B = ([tuple(c) for c in D[k]] for k in ("bridge_case", "two_block_case"))


def draw(ax, walk, other, cuts, fill):
    """Thin lines are map edges; every colored stroke is one crossing of the walk."""
    C = sorted(set(walk)); ix = {c: i for i, c in enumerate(C)}; w = [ix[c] for c in walk]; L = len(w); S = set(C)
    cells(ax, C, [fill if c in other else CELL_ACTIVE for c in C])
    for x, y in C:
        for n in ((x + 1, y), (x, y + 1)):
            if n in S: ax.plot([x, n[0]], [y, n[1]], color=MID, lw=0.5, zorder=2)
    col = [BRICK if walk[t] in other or walk[(t + 1) % L] in other else BLUE for t in range(L)]
    draw_walk(ax, w, C, col, lw=1.35, off=0.14)
    for c in cuts: ax.add_patch(Circle(c, 0.21, fc="white", ec=INK, lw=0.9, zorder=8))
    frame(ax, C, 0.55)


a = box(fig, 2, 34, 112, 74); b = box(fig, 137, 26, 100, 88)
draw(a, A, {(3, 1), (4, 1)}, {(2, 1), (3, 1)}, CELL_BRIDGE); draw(b, B, {(-1, 2), (-1, 3), (0, 3)}, {(0, 2)}, CELL_RIGID)
T = dict(fontsize=FS, ha="center", va="center", zorder=9)
a.text(3.0, 1.95, "a", **T); a.plot([2.78, 2.2], [1.8, 1.2], color=INK, lw=0.5, zorder=9); a.text(3.5, 0.05, "bridges", **T)
b.text(-1.0, 0.95, "a", **T); b.plot([-0.78, -0.18], [1.12, 1.84], color=INK, lw=0.5, zorder=9); b.text(1.0, 2.95, "u", **T); b.text(1.12, 1.0, "u\u2032", **T)
for c, p, q in (((1, 2), (1.0, 2.66), (1.0, 2.12)), ((0, 1), (0.8, 1.0), (0.12, 1.0))):      # leaders end at the marked cells u and u'
    b.plot([p[0], q[0]], [p[1], q[1]], color=INK, lw=0.5, zorder=9); b.add_patch(Circle(c, 0.12, fc=INK, lw=0, zorder=9))
h = [Line2D([], [], color=MID, lw=0.6), Line2D([], [], marker="o", ls="", mfc="white", mec=INK, mew=0.9, ms=4.6), Line2D([], [], color=BLUE, lw=1.6), Line2D([], [], color=BRICK, lw=1.6)]
for k, (i, j) in enumerate(((0, 2), (2, 4))):
    fig.legend(h[i:j], ["Map edge", "Cut vertex", "Crossing in block B", "Crossing elsewhere"][i:j], loc="upper center", bbox_to_anchor=(0.5, 1 - (1 + 12 * k) / H), ncol=2, handlelength=1.3, columnspacing=1.6)
panel(fig, 58, 6, "(a) Others are bridges"); panel(fig, 187, 6, "(b) Two larger blocks")
save(fig, "fig2_cases.pdf")
