"""Fig. 4: a map on which a longer patrol is fresher than every shortest one. Its only non-bridge block has six cells and seven edges."""
import json, collections, pandas as pd
from mapdraw import *
from matplotlib.lines import Line2D
W, H = 514, 158


def read(name):
    with open(os.path.join(DATA, name)) as fh: return [tuple(c) for c in json.load(fh)]


fig = canvas(W, H); A, B = read("walk_54.json"), read("walk_58.json")
cells_ = sorted(set(A)); ix = {c: i for i, c in enumerate(cells_)}
mw = 158
block = {(8, -2), (9, -2), (10, -2), (10, -1), (9, -1), (8, -1)}
for k, (w, name) in enumerate(((A, "(a) Shortest, 54 steps, AoI 578.70"), (B, "(b) Retraced path, 58 steps, AoI 575.00"))):
    ax = box(fig, k * (mw + 12), 34, mw, 108); cells(ax, cells_, [CELL_ACTIVE if c in block else CELL_BRIDGE for c in cells_]); frame(ax, cells_, 0.55)
    used = {frozenset((w[t], w[(t + 1) % len(w)])) for t in range(len(w))}
    for x, y in sorted(block):                                    # the block has seven edges; show those the walk does not use
        for n in ((x + 1, y), (x, y + 1)):
            if n in block and frozenset(((x, y), n)) not in used: ax.plot([x, n[0]], [y, n[1]], color=INK, lw=0.6, ls=(0, (1.5, 1.2)), zorder=2)
    wi = [ix[c] for c in w]; L = len(wi); e = collections.Counter(frozenset((wi[t], wi[(t + 1) % L])) for t in range(L))
    col = [BLUE if w[t] in block and w[(t + 1) % L] in block else MID for t in range(L)]
    draw_walk(ax, wi, cells_, col, lw=1.7, thin=0.95, arrows=[t for t in range(L) if t % 5 == 1], off=0.14)
    panel(fig, k * (mw + 12) + mw / 2, 6, name)
d = pd.read_csv(os.path.join(DATA, "length_curve.csv")); ax = box(fig, 386, 44, 126, 98)
ax.plot(d.L, d.aoi, color=INK, lw=0.9, zorder=2); ax.plot(d.L, d.aoi, ls="", marker="o", mfc="white", mec=INK, mew=0.9, ms=5, zorder=3)
m = d.loc[d.aoi.idxmin()]; ax.plot([m.L], [m.aoi], marker="v", color=BLUE, ms=7.5, ls="", zorder=4); ax.plot([54], [d.aoi[0]], marker="s", color=AMBER, ms=6, ls="", zorder=4)
ax.annotate("shortest", (54, d.aoi[0]), xytext=(-3, 8), textcoords="offset points", ha="left", fontsize=FS); ax.annotate("freshest", (58, 575), xytext=(9, -4), textcoords="offset points", ha="left", va="center", fontsize=FS)
ax.set_xticks(d.L); ax.set_xlim(52.6, 65); ax.set_ylim(572, 608); ax.set_yticks([575, 585, 595, 605]); ax.set_xlabel("Period length (steps)"); ax.set_ylabel("Minimum AoI (slots)")
panel(fig, 386 + 63, 6, "(c) Exact optimum by length")
fig.legend([Line2D([], [], color=BLUE, lw=1.9), Line2D([], [], color=MID, lw=0.95), Line2D([], [], color=INK, lw=0.6, ls=(0, (1.5, 1.2)))], ["Steps in the six-cell block", "Steps on bridges", "Unused block edge"], loc="upper center", bbox_to_anchor=((mw + 6) / W, 1 - 2 / H), ncol=3, columnspacing=1.6)
save(fig, "fig4_longer.pdf")
