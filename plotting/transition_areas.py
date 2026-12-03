"""Draw the range of land-use transitions across matched scenario pairs."""
from collections import defaultdict

import matplotlib.pyplot as plt
from matplotlib.path import Path
from matplotlib.patches import Patch, PathPatch, Rectangle
import numpy as np


def link_areas(before, after, footprints):
    """Link width is physical action area in km², measured on each side separately."""
    edges = []
    for action, area in enumerate(footprints):
        occupied_before = before == action + 1
        occupied_after = after == action + 1
        same = occupied_before & occupied_after
        hectare = np.nan_to_num(area)
        for left, right, mask in [
                ((0, action), (1, 0), same), ((1, 0), (2, action), same),
                ((0, action), (1, 1), occupied_before & (after == 0)),
                ((1, 2), (2, action), (before == 0) & occupied_after),
                ((0, action), (1, 3), occupied_before & (after > 0) & ~same),
                ((1, 3), (2, action), (before > 0) & occupied_after & ~same)]:
            values = np.sum(mask * hectare, axis=(1, 2)) / 100
            if values.max() > 0:
                edges.append((left, right, values.min(), values.max()))
    return edges


def ribbon(ax, x0, x1, top0, top1, height, color, alpha):
    mid = (x0 + x1) / 2
    bottom0, bottom1 = top0 - height, top1 - height
    points = [(x0, top0), (mid, top0), (mid, top1), (x1, top1),
              (x1, bottom1), (mid, bottom1), (mid, bottom0), (x0, bottom0), (x0, top0)]
    commands = [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4, Path.LINETO,
                Path.CURVE4, Path.CURVE4, Path.CURVE4, Path.CLOSEPOLY]
    ax.add_patch(PathPatch(Path(points, commands), facecolor=color, edgecolor="none", alpha=alpha))


def draw_sankey(edges, actions, colors):
    incoming, outgoing = defaultdict(float), defaultdict(float)
    for src, dst, _, maximum in edges:
        outgoing[src] += maximum
        incoming[dst] += maximum
    widths = {k: max(incoming[k], outgoing[k]) for k in incoming.keys() | outgoing.keys()}
    action_order = [5, 2, 0, 1, 7, 6, 3, 4]
    groups = ["Same action", "Action removed", "Action added", "Different action"]
    group_colors = ["#ACC2D9", "#805B87", "#E39694", "#7DD2C3"]
    columns = [[(stage, k) for k in order if (stage, k) in widths]
               for stage, order in enumerate([action_order, range(4), action_order])]
    gap = 0.035
    scale = min(((1 - gap * (len(col) - 1)) / sum(widths[k] for k in col)
                 for col in columns if col), default=1)
    fig, ax = plt.subplots(figsize=(8.5, 5.2))
    ax.set(xlim=(-0.14, 2.14), ylim=(-0.06, 1.08))
    ax.axis("off")
    positions = {}
    for stage, col in enumerate(columns):
        top = 1.0
        for node in col:
            k = node[1]
            positions[node] = top
            height = widths[node] * scale
            color = group_colors[k] if stage == 1 else colors[k]
            ax.add_patch(Rectangle((stage - 0.01, top - height), 0.02, height, facecolor=color))
            label = groups[k] if stage == 1 else actions[k]
            align = ["right", "center", "left"][stage]
            ax.text(stage + [-0.025, 0, 0.025][stage], top - height / 2, label, ha=align,
                    va="center", fontsize=8, bbox=dict(facecolor="white", edgecolor="none", pad=0.6))
            top -= height + gap
    source_y, dest_y = positions.copy(), positions.copy()
    for src, dst, minimum, maximum in edges:
        color = colors[src[1] if src[0] == 0 else dst[1]]
        top0, top1 = source_y[src], dest_y[dst]
        x0, x1 = src[0] + 0.01, dst[0] - 0.01
        ribbon(ax, x0, x1, top0, top1, minimum * scale, color, 0.75)
        ribbon(ax, x0, x1, top0 - minimum * scale, top1 - minimum * scale,
               (maximum - minimum) * scale, color, 0.35)
        source_y[src] -= maximum * scale
        dest_y[dst] -= maximum * scale
    for stage, title in enumerate(["Lower setting", "Transition", "Higher setting"]):
        ax.text(stage, 1.045, title, ha="center", fontsize=10)
    ax.legend(handles=[Patch(color="#777777", alpha=a, label=l) for a, l in
                       [(0.75, "Minimum area"), (0.35, "Additional range to maximum")]],
              loc="upper center", bbox_to_anchor=(0.5, 0.02), ncol=2, frameon=False, fontsize=8)
    return fig
