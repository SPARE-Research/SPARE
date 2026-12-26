"""Shared print style. Canvas sizes are in big points (1 bp = 1/72 in) and are used at 100% in the manuscript."""
import os
import matplotlib as mpl
mpl.use("pdf")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
for p in ("/System/Library/Fonts/Supplemental/Times New Roman.ttf", os.environ.get("TNR_TTF", "")):
    if p and os.path.exists(p): fm.fontManager.addfont(p)
FS, TICK = 8.8, 8.5
BLUE, AMBER, BRICK, SAGE = "#174F8F", "#E08A1E", "#B0413E", "#6FA8A0"
INK, MID, PALE = "#1A1A1A", "#7A7A7A", "#C9C9C9"
CELL_ACTIVE, CELL_RIGID, CELL_BRIDGE, HATCH = "#B7CBE2", "#FBF3E4", "#EDEDED", "#C08A3E"      # separable in grayscale: dark, hatched, pale
mpl.rcParams.update({
    "font.family": "Times New Roman", "font.weight": "normal", "font.size": FS, "axes.labelsize": FS, "axes.titlesize": FS,
    "xtick.labelsize": TICK, "ytick.labelsize": TICK, "legend.fontsize": FS, "pdf.fonttype": 42, "axes.unicode_minus": True,
    "axes.linewidth": 0.6, "axes.edgecolor": INK, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": False,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.minor.width": 0.45, "xtick.major.size": 3, "ytick.major.size": 3, "xtick.minor.size": 1.8,
    "xtick.direction": "out", "ytick.direction": "out", "axes.labelpad": 2.5, "xtick.major.pad": 2, "ytick.major.pad": 2,
    "legend.frameon": False, "path.simplify": False, "hatch.linewidth": 0.45, "legend.handlelength": 1.6, "legend.handletextpad": 0.45, "legend.columnspacing": 1.3, "legend.borderpad": 0, "legend.borderaxespad": 0,
    "lines.linewidth": 1.2, "text.color": INK, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK, "mathtext.fontset": "custom", "mathtext.rm": "Times New Roman"})
HERE = os.path.dirname(os.path.abspath(__file__)); DATA = os.path.join(os.path.dirname(HERE), "data"); OUT = os.path.join(HERE, "out")
MINUS = "\u2212"


def canvas(w, h):
    return plt.figure(figsize=(w / 72, h / 72))


def box(fig, x, y, w, h, **k):
    """Axes placed in bp from the lower-left corner of the canvas."""
    W, H = fig.get_size_inches() * 72
    return fig.add_axes([x / W, y / H, w / W, h / H], **k)


def panel(fig, x, y, s):
    W, H = fig.get_size_inches() * 72
    fig.text(x / W, y / H, s, ha="center", va="baseline", fontsize=FS)


def save(fig, name):
    os.makedirs(OUT, exist_ok=True)
    fig.savefig(os.path.join(OUT, name), metadata={"Creator": None, "Producer": None, "CreationDate": None}); plt.close(fig)
