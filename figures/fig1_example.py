"""Fig. 1: one C9 map, its blocks, two shortest covering walks and the visit gaps they create."""
import json
from mapdraw import *
with open(os.path.join(DATA, "example.json")) as fh: D = json.load(fh)
xy = [tuple(c) for c in D["coords"]]
n = len(xy); blocks = D["blocks"]; cuts = set(D["cuts"]); ell = D["walks"]["spare"]["ell"]
PB, PS, PG = CELL_ACTIVE, CELL_RIGID, CELL_BRIDGE
kind = ["g"] * n
for b, l in zip(blocks, ell):
    if len(b) > 2:
        for v in b: kind[v] = "b" if l > len(b) else "s"
FILL = [dict(g=PG, b=PB, s=PS)[k] for k in kind]
W, H = 514, 250
fig = canvas(W, H); mw, mh = 250, 92
boe = {}
for i, b in enumerate(blocks):
    for u in b:
        for v in b: boe[u, v] = i
top, bot = H - 27 - mh, 20
axa = box(fig, 0, top, mw, mh); axb = box(fig, W - mw, top, mw, mh); axc = box(fig, 0, bot, mw, mh)
for ax in (axa, axb, axc): cells(ax, xy, FILL); frame(ax, xy, 0.55)
for a, b in D["edges"]: axa.plot(*zip(xy[a], xy[b]), color=MID, lw=0.7, zorder=2, solid_capstyle="round")
for v in range(n):
    c = v in cuts
    axa.add_patch(Circle(xy[v], 0.2 if c else 0.13, fc="white" if c else INK, ec=INK, lw=0.8 if c else 0, zorder=4))
def label(ax, x, y, s, **k): ax.text(x, y, s, fontsize=FS, zorder=6, **k)
for b, l in zip(blocks, ell):
    if len(b) > 2:
        cx = sum(xy[v][0] for v in b) / len(b); cy = max(xy[v][1] for v in b)
        s = f"{len(b)} cells, {l} steps"
        lo = min(xy[v][1] for v in b); x0 = min(xy[v][0] for v in b); x1 = max(xy[v][0] for v in b)
        if len(b) == 13: label(axa, x1 + 0.8, cy - 0.5, s, ha="left", va="center")
        elif len(b) == 19: label(axa, x0 - 0.7, lo + 0.1, s, ha="right", va="center")
        else: label(axa, x0 - 0.4, cy + 1.05, s, ha="left", va="center")

def show(ax, wk, marks):
    w, L = wk["w"], wk["L"]; col = [MID] * L
    for r in wk["rev"]:
        p, q = sorted(r["pos"])
        for t in range(L):
            if boe.get((w[t], w[(t + 1) % L])) == r["block"]:
                col[t] = BLUE if p <= t < q else AMBER
    arr = [t for t in range(L) if t % 4 == 1]
    draw_walk(ax, w, xy, col, lw=1.7, thin=0.9, arrows=arr)
    for r, (dx, dy, ha) in zip(sorted(wk["rev"], key=lambda r: r["size"]), marks):
        x, y = r["coord"]; p, q = sorted(r["pos"])
        ax.add_patch(Circle((x, y), 0.36, fc="none", ec=BRICK, lw=1.3, zorder=7))
        label(ax, x + dx, y + dy, f"gaps {min(q - p, L - q + p)} and {max(q - p, L - q + p)}", ha=ha, va="center")
show(axb, D["walks"]["first"], [(1.6, 0, "left"), (-1.7, 0, "right")])
show(axc, D["walks"]["spare"], [(0.75, 0.1, "left"), (-2.75, -1.0, "right")])

# (d) gaps of the two added visits on the common period
axd = box(fig, W - mw + 80, bot + 21, mw - 84, mh - 20); axd.set_xlim(0, 64); axd.set_ylim(-0.6, 4.1)
rows = [("First walk, 13 cells", "first", 13, 3.45), ("19 cells", "first", 19, 2.45), ("SPARE, 13 cells", "spare", 13, 1.05), ("19 cells", "spare", 19, 0.05)]
for lab, nm, size, y in rows:
    r = next(r for r in D["walks"][nm]["rev"] if r["size"] == size); p, q = sorted(r["pos"])
    for a, b, c in ((0, p, AMBER), (p, q, BLUE), (q, 64, AMBER)): axd.barh(y, b - a, left=a, height=0.46, color=c, lw=0)
    for t in (p, q): axd.plot([t, t], [y - 0.38, y + 0.38], color=BRICK, lw=1.4, solid_capstyle="butt")
    axd.text(-1.6, y, lab, ha="right", va="center", fontsize=FS)
axd.set_yticks([]); axd.spines["left"].set_visible(False); axd.set_xticks([0, 16, 32, 48, 64]); axd.set_xlabel("Step within the 64-step period")
panel(fig, mw / 2, top - 9, "(a) Blocks and cut vertices"); panel(fig, W - mw / 2, top - 9, "(b) First shortest walk, AoI 1433.25")
panel(fig, mw / 2, 6, "(c) SPARE, AoI 1412.75"); panel(fig, W - mw / 2, 6, "(d) Gaps between the two visits")
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
h1 = [Patch(fc=PB), Patch(fc=PS, ec=HATCH, hatch="//////", lw=0), Patch(fc=PG), Line2D([], [], marker="o", ls="", mfc="white", mec=INK, mew=0.8, ms=5)]
h2 = [Line2D([], [], marker="o", ls="", mfc="none", mec=BRICK, mew=1.3, ms=7), Line2D([], [], color=BLUE, lw=2), Line2D([], [], color=AMBER, lw=2), Line2D([], [], color=MID, lw=0.9)]
for k, (h, l) in enumerate(((h1, ["Active block", "Rigid block", "Bridge cell", "Cut vertex"]), (h2, ["Added visit", "Loop between its two visits", "Rest of the period", "Steps outside active blocks"]))):
    fig.legend(h, l, loc="upper center", bbox_to_anchor=(0.5, 1 - (1 + 12 * k) / H), ncol=4, handlelength=1.3, columnspacing=1.6)
save(fig, "fig1_example.pdf")
