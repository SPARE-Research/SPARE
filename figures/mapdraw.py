"""Draw grid maps and closed walks. Opposite traversals of an edge use separate lanes, so every step is visible."""
from matplotlib.patches import FancyBboxPatch, Circle
from style import *


def cells(ax, coords, fill, size=0.9, ec="none"):
    for (x, y), c in zip(coords, fill):
        h = c == CELL_RIGID
        ax.add_patch(FancyBboxPatch((x - size / 2, y - size / 2), size, size, boxstyle="round,pad=0,rounding_size=0.12", fc=c, ec=HATCH if h else ec, hatch="//////" if h else None, lw=0, zorder=1))


def walk_points(w, xy, off):
    """Lane-shifted end points of each step; the lane is on the right of the direction of travel."""
    L = len(w); use = {}
    for t in range(L):
        e = frozenset((w[t], w[(t + 1) % L])); use[e] = use.get(e, 0) + 1
    seg = []
    for t in range(L):
        a, b = xy[w[t]], xy[w[(t + 1) % L]]; dx, dy = b[0] - a[0], b[1] - a[1]
        o = off if use[frozenset((w[t], w[(t + 1) % L]))] > 1 else 0
        seg.append(((a[0] + dy * o, a[1] - dx * o), (b[0] + dy * o, b[1] - dx * o)))
    return seg


def draw_walk(ax, w, xy, color, lw=1.15, thin=None, off=0.13, arrows=(), z=3):
    seg = walk_points(w, xy, off); L = len(w); lws = [thin if thin and c == MID else lw for c in color]
    for t in range(L):
        (x0, y0), (x1, y1) = seg[t]; (x2, y2) = seg[(t + 1) % L][0]
        ax.plot([x0, x1], [y0, y1], color=color[t], lw=lws[t], solid_capstyle="round", zorder=z)
        ax.plot([x1, x2], [y1, y2], color=color[t], lw=lws[t], solid_capstyle="round", zorder=z)
    for t in arrows:
        (x0, y0), (x1, y1) = seg[t]
        ax.annotate("", xy=(x0 + .72 * (x1 - x0), y0 + .72 * (y1 - y0)), xytext=(x0 + .3 * (x1 - x0), y0 + .3 * (y1 - y0)), zorder=z + 1,
                    arrowprops=dict(arrowstyle="-|>,head_width=0.13,head_length=0.26", color=color[t], lw=0.6, shrinkA=0, shrinkB=0))


def frame(ax, coords, pad=0.6):
    xs = [c[0] for c in coords]; ys = [c[1] for c in coords]
    ax.set_xlim(min(xs) - pad, max(xs) + pad); ax.set_ylim(min(ys) - pad, max(ys) + pad); ax.set_aspect("equal"); ax.axis("off")
