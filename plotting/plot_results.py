"""Plot quantitative panels from the San Joaquin Valley land-use scenarios."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

from portfolio_maps import ACTIONS, DEFAULTS, DIMENSIONS, ModelGrid
from portfolio_maps import default_statistics, matched_codes, modal_statistics, transition_statistics
from transition_areas import draw_sankey, link_areas

MUTED = ["#A275AC", "#B75556", "#6BA66F", "#8F7A64", "#5571AC", "#78B4CA", "#D1895C", "#CBDD9B"]
MODAL = ["#CC79A7", "#D55E00", "#009E73", "#F0E442", "#0072B2", "#56B4E9", "#E69F00", "#B8C873"]
RETIRE = ["#313695", "#4575B4", "#74ADD1", "#ABD9E9", "#E0F3F8",
          "#FEE090", "#FDAE61", "#F46D43", "#D73027", "#A50026"]
PINK4 = ["#FFDAF1", "#FFA6BB", "#FC6A85", "#EF0054"]
PINK5 = ["#FFC9DF", "#FFA6BB", "#FF7F96", "#F95474", "#EF0054"]
TRANSITIONS = ["Same action", "Different action", "No action to action", "Action to no action"]
WATER = ["Less floodwater", "More floodwater"]


def save(fig, folder, name):
    fig.savefig(folder / f"{name}.pdf", bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)


def map_panel(ax, domain, classes, colors, title):
    # Both axes use the model's square 1,080 m cells in the native projected grid.
    cmap = ListedColormap(["#F2F1EE", *colors])
    cmap.set_bad("white")
    ax.imshow(np.ma.masked_where(~domain, classes), cmap=cmap,
              vmin=-0.5, vmax=len(colors) + 0.5, interpolation="nearest")
    ax.set_title(title, fontsize=10)
    ax.set_axis_off()


def legend(ax, labels, colors):
    ax.legend(handles=[Patch(facecolor=c, label=v) for v, c in zip(labels, colors)],
              loc="upper center", bbox_to_anchor=(0.5, 0.02), ncol=min(3, len(labels)),
              frameon=False, fontsize=8)


def fraction_panel(ax, domain, values, colors, title, extra=None):
    # Right-closed bins: a frequency of exactly 25% belongs to the first quartile.
    edges = np.linspace(0, 1, len(colors) + 1)
    bins = np.where(values > 0, np.searchsorted(edges[1:], values, side="left") + 1, 0)
    colors = list(colors)
    labels = [f"({a:.0%}, {b:.0%}]" for a, b in zip(edges[:-1], edges[1:])]
    if extra is not None:
        mask, label, color = extra
        bins[mask] = len(colors) + 1
        colors.append(color)
        labels.append(label)
    map_panel(ax, domain, bins, colors, title)
    return labels, colors


def draw_defaults(grid, output):
    regional, solutions = [], []
    for sid in DEFAULTS:
        chosen, codes = grid.selection(sid)
        table, classes = default_statistics(grid, sid, chosen, codes)
        regional.append(table)
        solutions.append(codes)
    plots = [
        ("Fig2_regional_retirement", slice(0, 3), "Retired cropland (km²)",
         ["Recharge basins", "Habitat restoration", "Other retirement"], ["#76969B", "#E39694", "#F1B665"]),
        ("Fig4_regional_groundwater", slice(3, 6), "Groundwater gain (million m³/year)",
         ["Recharge and avoided pumping on basin land", "Habitat restoration", "Other retirement"],
         ["#5571AC", "#B75556", "#D5AD2E"])]
    for name, columns, ylabel, labels, colors in plots:
        fig, axes = plt.subplots(1, 2, sharey=True, figsize=(8.2, 3.2), constrained_layout=True)
        for ax, table, title in zip(axes, regional, WATER):
            bottom = np.zeros(10)
            for values, color in zip(table[:, columns].T, colors):
                ax.bar(range(1, 11), values, bottom=bottom, color=color)
                bottom += values
            ax.set(xticks=range(1, 11), xlabel="Subregion", title=title)
        axes[0].set_ylabel(ylabel)
        fig.legend(handles=[Patch(facecolor=c, label=l) for l, c in zip(labels, colors)],
                   loc="upper center", bbox_to_anchor=(0.5, 1.12), ncol=3, frameon=False, fontsize=8)
        save(fig, output, name)

    fig, ax = plt.subplots(figsize=(4.2, 5))
    colors = ["#A7343B", "#FF7F50", "#8FBC8F"]
    map_panel(ax, grid.domain, classes, colors, "Permanent cropland retirement")
    legend(ax, ["Groundwater only", "Multipurpose", "Avoidable"], colors)
    save(fig, output, "Fig3A_retirement_classes")

    fig, axes = plt.subplots(1, 2, figsize=(7, 4.5))
    for ax, codes, title in zip(axes, solutions, WATER):
        map_panel(ax, grid.domain, codes, MUTED, title)
    fig.legend(handles=[Patch(facecolor=c, label=a) for a, c in zip(ACTIONS, MUTED)],
               loc="lower center", ncol=4, frameon=False, fontsize=8)
    save(fig, output, "FigS4_default_actions")

    counts = [np.count_nonzero(chosen[4:].any(axis=0) & (grid.regions == i)) for i in range(1, 11)]
    fig, ax = plt.subplots(figsize=(5, 2.8))
    ax.bar(range(1, 11), counts, color="#9EBCDA")
    ax.set(xticks=range(1, 11), xlabel="Subregion", ylabel="Selected recharge cells")
    save(fig, output, "FigS13B_selected_recharge_cells")


def draw_ensemble(grid, design, output):
    codes = np.stack([grid.selection(sid)[1] for sid in design.scen_id])
    mode, frequency, margin, no_second, fractions = modal_statistics(codes)
    locked = grid.read(grid.rasters / "locked_in_s1270.tif", 2) > 0
    retired = (np.isin(codes, [1, 4, 7]) | ((grid.ret > 0) & ~np.isin(codes, [3, 8]))).mean(axis=0)
    fig, ax = plt.subplots(figsize=(4.5, 5))
    labels, colors = fraction_panel(ax, grid.domain, retired, RETIRE, "Permanent retirement frequency",
                                   (locked & (retired == 0), "Natural or protected", "#CBDD9B"))
    legend(ax, labels, colors)
    save(fig, output, "Fig3B_retirement_frequency")

    fig, axes = plt.subplots(1, 3, sharey=True, figsize=(10, 3.2), constrained_layout=True)
    groups = [np.ones(len(design), dtype=bool), design.WAFR_source == "flood_min",
              design.WAFR_source == "flood_max"]
    order = [5, 2, 0, 3, 1, 7, 6, 4]
    for ax, group, title in zip(axes, groups, ["All scenarios", *WATER]):
        group_mode, group_freq = modal_statistics(codes[group])[:2]
        denominator = np.count_nonzero(group_mode)
        bottom = np.zeros(8)
        bins = np.searchsorted([0.25, 0.5, 0.75, 1], group_freq)
        for k in (3, 2, 1, 0):
            values = np.array([np.count_nonzero((group_mode == a + 1) & (bins == k)) for a in order])
            share = values * 100 / denominator if denominator else np.zeros(8)
            ax.bar(range(8), share, bottom=bottom, color=PINK4[k])
            bottom += share
        ax.set_xticks(range(8), labels=[ACTIONS[a] for a in order], rotation=70)
        ax.set_title(title, fontsize=10)
    axes[0].set_ylabel("Share of cells with a selected action (%)")
    fig.legend(handles=[Patch(facecolor=c, label=l) for c, l in zip(PINK4, ["(0%, 25%]", "(25%, 50%]", "(50%, 75%]", "(75%, 100%]"])],
               loc="upper center", bbox_to_anchor=(0.5, 1.13), ncol=4, frameon=False, fontsize=8)
    save(fig, output, "Fig5A_modal_action_shares")

    fig, axes = plt.subplots(1, 3, figsize=(11, 4.8))
    map_panel(axes[0], grid.domain, mode, MODAL, "Most frequent action")
    legend(axes[0], ACTIONS, MODAL)
    labels, colors = fraction_panel(axes[1], grid.domain, frequency, PINK4, "Modal action frequency")
    legend(axes[1], labels, colors)
    labels, colors = fraction_panel(axes[2], grid.domain, margin, RETIRE[1::2], "Breakeven score",
                                   (no_second, "No alternative action", "#CECECF"))
    legend(axes[2], labels, colors)
    save(fig, output, "Fig5_modal_action_maps")

    fig, axes = plt.subplots(2, 4, figsize=(9, 6.8))
    for ax, values, name in zip(axes.flat, fractions, ACTIONS):
        labels, colors = fraction_panel(ax, grid.domain, values, PINK4, name)
    fig.legend(handles=[Patch(facecolor=c, label=l) for l, c in zip(labels, colors)],
               loc="lower center", ncol=4, frameon=False)
    save(fig, output, "FigS7_action_frequencies")

    footprints = [grid.ag, grid.ret, grid.ret, grid.ag, grid.ret, grid.ica, grid.ag, grid.ret]
    areas = [np.nansum((codes == index) * area, axis=(1, 2)) / 100
             for index, area in enumerate(footprints, 1)]
    fig, ax = plt.subplots(figsize=(6, 3.4))
    boxes = ax.boxplot(areas, vert=False, whis=(0, 100), showmeans=True, patch_artist=True,
                       medianprops={"visible": False}, meanprops={"marker": "|", "markeredgecolor": "black"})
    for box, color in zip(boxes["boxes"], MUTED):
        box.set_facecolor(color)
    ax.set_yticks(range(1, 9), labels=ACTIONS)
    ax.invert_yaxis()
    ax.set_xlabel("Selected area (km²)")
    save(fig, output, "FigS6_action_areas")

    figures = ["Fig6_floodwater", "FigS8_habitat_target", "FigS9_groundwater_target",
               "FigS10_recharge_cost", "FigS11_infiltration_rate"]
    for name, dimension in zip(figures, DIMENSIONS):
        before, after = matched_codes(codes, design, dimension)
        change, freq = transition_statistics(before, after)
        fig = draw_sankey(link_areas(before, after, footprints), ACTIONS, MUTED)
        save(fig, output, name + "_area_transitions")
        fig, axes = plt.subplots(1, 2, figsize=(8, 4.8))
        colors = ["#ACC2D9", "#7DD2C3", "#E39694", "#805B87"]
        map_panel(axes[0], grid.domain, change, colors, "Most frequent transition")
        legend(axes[0], TRANSITIONS, colors)
        labels, colors = fraction_panel(axes[1], grid.domain, freq, PINK5, "Modal transition frequency")
        legend(axes[1], labels, colors)
        save(fig, output, name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path, help="input directory used by run_model.R")
    parser.add_argument("run", type=Path, help="output directory written by run_model.R")
    parser.add_argument("output", type=Path, help="new directory for PDF figures")
    parser.add_argument("--all", action="store_true", help="also plot the full 162-scenario analysis")
    args = parser.parse_args()
    design = pd.read_csv(Path(__file__).resolve().parents[1] / "config/scenarios.csv")
    grid = ModelGrid(args.inputs, args.run)
    needed = design.scen_id if args.all else DEFAULTS
    for sid in needed:
        if not (grid.rasters / f"soln_{sid}_GWR5.tif").is_file():
            parser.error(f"Missing solution for {sid}. Check the model output directory and scenario set.")
    args.output.mkdir(parents=True, exist_ok=False)
    plt.rcParams.update({"pdf.fonttype": 42, "font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
    draw_defaults(grid, args.output)
    if args.all:
        draw_ensemble(grid, design, args.output)


if __name__ == "__main__":
    main()
