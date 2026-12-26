"""Fig. 3: where the AoI of a shortest covering walk comes from, and how much of it placement can still change."""
import pandas as pd, numpy as np
from style import *
from matplotlib.lines import Line2D
c = pd.read_csv(os.path.join(DATA, "composition.csv")); w = pd.read_csv(os.path.join(DATA, "window.csv"))
W, H = 514, 186
fig = canvas(W, H); a = box(fig, 32, 44, 208, 117); b = box(fig, 282, 44, 230, 117)
x = np.arange(9) + (np.arange(9) >= 4) * 0.5
a.vlines(x, c.cut, c.length, color=PALE, lw=3.2, zorder=1)
a.vlines(x, c.final, c.cut, color=BRICK, lw=3.2, zorder=1)
a.plot(x, c.length, ls="", marker="o", mfc="white", mec=INK, mew=0.9, ms=5.2, zorder=3)
a.plot(x, c.cut, ls="", marker="_", mec=AMBER, mew=1.8, ms=11, zorder=3)
a.plot(x, c.final, ls="", marker="o", mfc=BLUE, mec="white", mew=0.4, ms=5, zorder=4)
a.set_xticks(x, c.P.astype(str)); a.set_ylim(1.08, 1.54); a.set_yticks([1.1, 1.2, 1.3, 1.4, 1.5]); a.set_ylabel("AoI / Hamiltonian bound"); a.set_xlabel("Number of PoIs in the map"); a.set_xlim(-0.6, 9.1)
fig.legend([Line2D([], [], marker="o", ls="", mfc="white", mec=INK, mew=0.9, ms=5.2), Line2D([], [], marker="_", ls="", mec=AMBER, mew=1.8, ms=10), Line2D([], [], marker="o", ls="", mfc=BLUE, mec=BLUE, ms=4.6)],
           ["One visit each", "Cut-vertex revisits", "Added revisits"], loc="upper center", bbox_to_anchor=((32 + 104) / W, 1 - 2 / H), ncol=3, handlelength=0.9, columnspacing=1.1)
def cumulative(ax, v, **k):
    v = np.sort(np.asarray(v)); x = np.r_[0, v, 4.6]; y = np.r_[(v <= 0).sum(), np.arange(1, len(v) + 1), len(v)]
    ax.step(np.maximum.accumulate(x), np.maximum.accumulate(y), where="post", clip_on=False, **k)
w.loc[w.gap.abs() < 1e-9, "gap"] = 0                              # returned walk exactly on the floor
op = w[w.status == "open"]; rigid = int((w.status == "rigid").sum()); below = int((w.window < 1).sum()); assert (len(w), rigid, below, len(op)) == (176, 75, 129, 35)
cumulative(b, w.window, color=MID, lw=1.7, ls=(0, (4, 1.4))); cumulative(b, w.gap, color=BLUE, lw=1.7); cumulative(b, op.gap, color=AMBER, lw=1.7)
b.plot([1], [below], marker="o", ms=4.6, mfc="white", mec=INK, mew=0.9, zorder=5); b.plot([0], [rigid], marker="o", ms=4.6, mfc="white", mec=INK, mew=0.9, zorder=5, clip_on=False)
b.annotate(f"range below 1% on {below} maps", (1, below), xytext=(9, -6), textcoords="offset points", ha="left", va="center", fontsize=FS)
b.annotate(f"{rigid} rigid maps, range zero", (0, rigid), xytext=(9, -7), textcoords="offset points", ha="left", va="center", fontsize=FS)
b.set_xlim(0, 4.6); b.set_ylim(0, 180); b.set_yticks([0, 50, 100, 150, 176]); b.set_xticks([0, 1, 2, 3, 4]); b.set_ylabel("Number of maps"); b.set_xlabel("At most this far above the floor (%)")
fig.legend([Line2D([], [], color=MID, lw=1.7, ls=(0, (4, 1.4))), Line2D([], [], color=BLUE, lw=1.7), Line2D([], [], color=AMBER, lw=1.7)], ["Placement range", "Returned walk", "Open maps"],
           loc="upper center", bbox_to_anchor=((282 + 115) / W, 1 - 2 / H), ncol=3, handlelength=1.7, columnspacing=1.0)
a.axvline(x[3] / 2 + x[4] / 2, color=MID, lw=0.5, ls=(0, (3, 2)), ymax=0.97)
for q, lab in ((1.5, "Small maps"), (6.6, "Large maps")): a.text(q, 1.0, lab, transform=a.get_xaxis_transform(), ha="center", va="top", fontsize=FS)
panel(fig, 32 + 104, 6, "(a) Composition of the mean AoI, 180 maps"); panel(fig, 282 + 115, 6, "(b) Distribution over 176 maps")
save(fig, "fig3_composition.pdf")
