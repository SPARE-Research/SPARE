"""Fig. 5: thirty confirmation maps, four planners with the same 600 s limit."""
import pandas as pd, numpy as np
from style import *
from matplotlib.lines import Line2D
t = pd.read_csv(os.path.join(DATA, "anytime.csv")); d = pd.read_csv(os.path.join(DATA, "paired_diffs.csv"))
W, H = 514, 188
S = {"SPARE": (BLUE, "-", "v"), "Flow-length": (AMBER, (0, (5, 1.6)), "D"), "Length-only": (SAGE, (0, (1.2, 1.2)), "o"), "Restart": (BRICK, (0, (5, 1.4, 1.2, 1.4)), "s")}
fig = canvas(W, H); a = box(fig, 30, 44, 212, 121); b = box(fig, 306, 44, 206, 121)
for n, (c, ls, m) in S.items():
    g = t[t.planner == n]; x = [0.5] + list(g.seconds) + [600]; y = [0] + list(g["count"]) + [g["count"].max()]
    a.step(x, y, where="post", color=c, ls=ls, lw=1.6 if n == "SPARE" else 1.3)
a.set_xscale("log"); a.set_xlim(1, 600); a.set_ylim(0, 30.5); a.set_yticks([0, 10, 20, 30]); a.set_xticks([1, 10, 100, 600], ["1", "10", "100", "600"]); a.set_xlabel("Time of recorded checkpoint (s)"); a.set_ylabel("Maps within 0.01% of best")
b.set_xscale("symlog", linthresh=0.01, linscale=1.5); b.set_xlim(-4.5, 1); b.figure.canvas.draw()
b.axvspan(-0.01, 0.01, color="#EFEFEF", lw=0, zorder=0)
dot, pitch, top = 2.4, 3.15, 121                                  # dot diameter, smallest distance of dot centers, panel height in bp
rows = [("Flow-length", 82), ("Length-only", 43), ("Restart", 4.5)]
b.set_ylim(0, top)
for n, y0 in rows:
    v = d[d.versus == n]["diff"].to_numpy(); v[np.abs(v) < 1e-9] = 0; v = v[np.argsort(np.abs(v), kind="stable")]; assert len(v) == 30
    X = b.transData.transform(np.c_[v, np.zeros(30)])[:, 0] * 72 / fig.dpi; put = []
    for x, val in zip(X, v):                                      # lowest free level at the true abscissa; no two dots touch
        k = 0
        while any((x - x1) ** 2 + (pitch * (k - k1)) ** 2 < pitch ** 2 - 1e-6 for x1, k1 in put): k += 1
        put.append((x, k)); b.plot(val, y0 + pitch * k, ls="", marker="o", mfc=S[n][0], mec="none", ms=dot, zorder=3)
    ties = int((v == 0).sum()); b.annotate(f"{ties} equal", (0, y0 + pitch * (ties - 1) / 2), xytext=(6, 0), textcoords="offset points", ha="left", va="center", fontsize=FS)
    b.plot([-4.5, 1], [y0 - 3] * 2, color=PALE, lw=0.5, zorder=1)
b.set_yticks([y0 + 10 for _, y0 in rows], [n for n, _ in rows]); b.tick_params(axis="y", length=0); b.spines["left"].set_visible(False)
b.set_xticks([-1, -0.1, -0.01, 0, 0.01, 0.1, 1], [MINUS + "1", MINUS + "0.1", MINUS + "0.01", "0", "0.01", "0.1", "1"]); b.minorticks_off(); b.set_xlabel("AoI of SPARE minus AoI of planner (%)")
fig.legend([Line2D([], [], color=c, ls=ls, lw=1.5) for c, ls, _ in S.values()], list(S), loc="upper center", bbox_to_anchor=((30 + 106) / W, 1 - 2 / H), ncol=4, handlelength=1.7, columnspacing=0.9)
fig.legend([Line2D([], [], ls="", marker="o", mfc=INK, mec=INK, ms=2.6)], ["One dot per map, 30 maps per row"], loc="upper center", bbox_to_anchor=((306 + 103) / W, 1 - 2 / H), handlelength=0.8)
panel(fig, 30 + 106, 6, "(a) Maps near the best AoI found"); panel(fig, 306 + 103, 6, "(b) Final difference on each map")
save(fig, "fig5_paired.pdf")
