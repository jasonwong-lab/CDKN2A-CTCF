#!/usr/bin/env python3
# Figure 4A.
import logging
import os
import sys

import matplotlib
matplotlib.use("Agg")

import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.transforms import blended_transform_factory
import numpy as np
import fanc
import fanc.plotting as fp

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s %(levelname)s %(message)s",
    datefmt="%H:%M:%S",
)
logger = logging.getLogger("score_combine")

PROJECT = os.environ.get("CDKN2B_PROJECT", "").strip()
if not PROJECT:
    raise SystemExit("Set CDKN2B_PROJECT to the analysis directory.")
JUICE = os.path.join(PROJECT, "FAN-C", "1.ImportFromJuicerNorm")
INS = os.path.join(PROJECT, "highRes", "insulation_25kb")
HERE = os.path.dirname(os.path.abspath(__file__))
LOCUS = "9:20000000-24000000"
# hg38 CDKN2B variant, chr9 g.22008768C>G
CDKN2B_BP = 22008768

WINDOW_LABELS = ["1Mb", "1.5Mb", "2Mb", "2.5Mb", "3Mb", "3.5Mb", "4Mb"]
WINDOW_TAGS = ["1mb", "1.5mb", "2mb", "2.5mb", "3mb", "3.5mb", "4mb"]
YTICK_LABS = ["1 Mb", "1.5 Mb", "2 Mb", "2.5 Mb", "3 Mb", "3.5 Mb", "4 Mb"]
LINE_COLORS = ["black", "#08306b", "#2171b5", "#6baed6", "grey", "#fd8d3c", "#a50f15"]

SAMPLES = [
    ("Skin fibroblast, affected heterozygote\n(M-III-9)", "2690_norm",
     os.path.join(JUICE, "2690_norm.hic@25kb@VC_SQRT"), 30),
    ("Skin fibroblast, unaffected heterozygote\n(M-III-12)", "2696_norm",
     os.path.join(JUICE, "2696_norm.hic@25kb@VC_SQRT"), 30),
    ("Normal skin fibroblast (BJ)\nreplicate 1", "BJ_replicate1",
     os.path.join(JUICE, "BJ_replicate1.hic@25kb@VC_SQRT"), 30),
    ("Normal skin fibroblast (BJ)\nreplicate 2", "BJ_replicate2",
     os.path.join(JUICE, "BJ_replicate2.hic@25kb@VC_SQRT"), 10),
]


def line_beds(prefix):
    return {
        lab: "{}.insulation_{}.bed".format(prefix, tag)
        for lab, tag in zip(WINDOW_LABELS, WINDOW_TAGS)
    }


def fix_heatmap_ylim(ax, params):
    """Show full 1 Mb and 4 Mb rows (FAN-C ylim clipped them to half a bin)."""
    p = np.asarray(params, dtype=float)
    half0 = (p[1] - p[0]) / 2.0
    half1 = (p[-1] - p[-2]) / 2.0
    ax.set_ylim(p[0] - half0, p[-1] + half1)
    ax.set_yticks(p)
    ax.set_yticklabels(YTICK_LABS)


def add_cdkn2b_triangle(ax, x, size=9):
    """Red triangle inside the axes so tick labels stay clear."""
    trans = blended_transform_factory(ax.transData, ax.transAxes)
    ax.plot(
        [x], [0.05], marker="v", markersize=size, color="#e31a1c",
        markeredgecolor="#111111", markeredgewidth=0.3, linestyle="none",
        transform=trans, clip_on=False, zorder=80,
    )


def restyle(ax, tick=13, label=14):
    ax.tick_params(axis="both", which="major", labelsize=tick, width=0.9, length=4.0)
    ax.xaxis.label.set_size(label)
    ax.yaxis.label.set_size(label)
    for spine in ax.spines.values():
        spine.set_linewidth(0.9)


def finish_lines(ax, ylim):
    lines = list(ax.get_lines())
    n = len(lines)
    for i, line in enumerate(lines):
        line.set_alpha(1.0)
        line.set_zorder(30 + (n - i))
        line.set_linewidth(1.3)
    old = ax.get_legend()
    if old is not None:
        old.remove()
    ax.set_ylim(*ylim)
    ax.set_ylabel("Insulation")


def plot_score_panel(fig, cell, hic, ins, prefix, vmax, name, region, line_ylim,
                     show_xlabels):
    wrap = gridspec.GridSpecFromSubplotSpec(
        3, 2, subplot_spec=cell,
        height_ratios=[5.6, 3.3, 3.3],
        width_ratios=[1.0, 0.045],
        hspace=0.10,
        wspace=0.06,
    )
    ax_tri = fig.add_subplot(wrap[0, 0])
    cax_tri = fig.add_subplot(wrap[0, 1])
    ax_hm = fig.add_subplot(wrap[1, 0], sharex=ax_tri)
    cax_hm = fig.add_subplot(wrap[1, 1])
    ax_ln = fig.add_subplot(wrap[2, 0], sharex=ax_tri)

    p_tri = fp.HicPlot(
        hic, vmin=0, vmax=vmax, ax=ax_tri, cax=cax_tri,
        draw_tick_labels=False, draw_tick_legend=False, draw_chromosome_label=False,
    )
    p_tri.plot(region)
    p_hm = fp.GenomicVectorArrayPlot(
        ins, colormap="RdBu_r", vmin=-1.2, vmax=1.2,
        genomic_format=True, colorbar_symmetry=0,
        ax=ax_hm, cax=cax_hm, aspect=None,
        draw_tick_labels=False, draw_tick_legend=False, draw_chromosome_label=False,
    )
    p_hm.plot(region)
    fix_heatmap_ylim(ax_hm, ins._parameters)
    ax_hm.set_aspect("auto")
    p_ln = fp.LinePlot(
        line_beds(prefix), fill=False, style="mid", show_legend=False,
        colors={lab: col for lab, col in zip(WINDOW_LABELS, LINE_COLORS)},
        ylim=line_ylim, ax=ax_ln,
        draw_tick_legend=False, draw_chromosome_label=True,
        draw_tick_labels=show_xlabels,
    )
    p_ln.plot(region)
    finish_lines(ax_ln, line_ylim)

    ax_tri.text(
        0.0, 1.06, name, transform=ax_tri.transAxes,
        fontsize=11, va="bottom", ha="left",
    )
    add_cdkn2b_triangle(ax_ln, CDKN2B_BP, size=9)
    if not show_xlabels:
        plt.setp(ax_ln.get_xticklabels(), visible=False)
        ax_ln.set_xlabel("")
    restyle(ax_tri)
    restyle(ax_hm)
    restyle(ax_ln)
    for cax in (cax_tri, cax_hm):
        restyle(cax, tick=11, label=12)
        cax.tick_params(labelsize=11)
    if p_tri.colorbar is not None:
        p_tri.colorbar.ax.tick_params(labelsize=11)
    if p_hm.colorbar is not None:
        p_hm.colorbar.ax.tick_params(labelsize=11)
    return ax_ln


def make_figure(region, line_ylim, stem, panel_letter=None):
    fig = plt.figure(figsize=(13.6, 14.2))
    outer = gridspec.GridSpec(
        2, 2, figure=fig,
        left=0.07, right=0.97, top=0.95, bottom=0.07,
        wspace=0.30, hspace=0.28,
    )
    for i, (name, file_label, hic_path, vmax) in enumerate(SAMPLES):
        logger.info("%s", name)
        row, col = divmod(i, 2)
        prefix = os.path.join(INS, file_label)
        hic = fanc.load(hic_path)
        ins = fanc.load(prefix + ".insulation")
        plot_score_panel(
            fig, outer[row, col], hic, ins, prefix, vmax, name,
            region, line_ylim, show_xlabels=True,
        )
        hic.close()
        ins.close()

    if panel_letter:
        fig.text(
            0.012, 0.975, panel_letter, fontsize=18, fontweight="bold",
            va="top", ha="left",
        )

    handles = [
        Line2D([0], [0], color=col, linewidth=1.3, label=lab)
        for col, lab in zip(LINE_COLORS, ["1 Mb", "1.5 Mb", "2 Mb", "2.5 Mb", "3 Mb", "3.5 Mb", "4 Mb"])
    ]
    fig.legend(
        handles=handles, loc="lower center", ncol=7,
        bbox_to_anchor=(0.52, 0.008), handlelength=1.8,
        columnspacing=1.1, fontsize=12, frameon=False,
    )
    out = os.path.join(HERE, stem + ".pdf")
    fig.savefig(out, dpi=600, bbox_inches="tight")
    plt.close(fig)
    logger.info("Wrote %s", out)


def main():
    _style()
    make_figure(LOCUS, (-1.5, 1.5), "figure_4A", panel_letter="A")
    return 0


def _style():
    matplotlib.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 13,
        "axes.labelsize": 14,
        "axes.titlesize": 14,
        "xtick.labelsize": 13,
        "ytick.labelsize": 13,
        "legend.fontsize": 12,
        "axes.linewidth": 0.9,
        "xtick.major.width": 0.9,
        "ytick.major.width": 0.9,
        "xtick.major.size": 4.0,
        "ytick.major.size": 4.0,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "savefig.dpi": 600,
        "figure.dpi": 300,
    })


if __name__ == "__main__":
    sys.exit(main())
