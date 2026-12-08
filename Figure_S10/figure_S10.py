#!/usr/bin/env python3
# Figure S10.
import logging
import os
import sys

import matplotlib
matplotlib.use("Agg")

import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.transforms import blended_transform_factory
import numpy as np
import fanc
import fanc.plotting as fp

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s %(levelname)s %(message)s",
    datefmt="%H:%M:%S",
)
logger = logging.getLogger("figure_s10")

PROJECT = os.environ.get("CDKN2B_PROJECT", "").strip()
if not PROJECT:
    raise SystemExit("Set CDKN2B_PROJECT to the analysis directory.")
JUICE = os.path.join(PROJECT, "FAN-C", "1.ImportFromJuicerNorm")
INS = os.path.join(PROJECT, "highRes", "insulation_25kb")
HERE = os.path.dirname(os.path.abspath(__file__))

REGION = "9:21500000-22500000"
ZOOM_Y = "9:21900000-22100000"
ZOOM_X = "9:22200000-22300000"
X0, X1 = 21.5, 22.5
A0, A1 = 21.90, 22.10
B0, B1 = 22.20, 22.30
# hg38 CDKN2B variant (chr9 g.22008768 C>G)
CDKN2B_MB = 22008768 / 1e6
CDKN2B_BP = 22008768

WINDOW_LABELS = ["1 Mb", "1.5 Mb", "2 Mb", "2.5 Mb", "3 Mb", "3.5 Mb", "4 Mb"]
WINDOW_TAGS = ["1mb", "1.5mb", "2mb", "2.5mb", "3mb", "3.5mb", "4mb"]
LINE_COLORS = ["#000000", "#08306b", "#2171b5", "#6baed6", "#969696", "#fd8d3c", "#a50f15"]
YTICK_LABS = ["1 Mb", "1.5 Mb", "2 Mb", "2.5 Mb", "3 Mb", "3.5 Mb", "4 Mb"]

SAMPLES = [
    ("Skin fibroblast, affected heterozygote (M-III-9)", "2690_norm",
     os.path.join(JUICE, "2690_norm.hic@25kb@VC_SQRT"), 30),
    ("Skin fibroblast, unaffected heterozygote (M-III-12)", "2696_norm",
     os.path.join(JUICE, "2696_norm.hic@25kb@VC_SQRT"), 30),
    ("Normal skin fibroblast (BJ) replicate 1", "BJ_replicate1",
     os.path.join(JUICE, "BJ_replicate1.hic@25kb@VC_SQRT"), 30),
    ("Normal skin fibroblast (BJ) replicate 2", "BJ_replicate2",
     os.path.join(JUICE, "BJ_replicate2.hic@25kb@VC_SQRT"), 10),
]


def as_array(m):
    arr = np.array(m, dtype=float)
    if np.ma.isMaskedArray(m):
        arr = np.ma.filled(np.ma.array(m, dtype=float), np.nan)
    return arr


def read_insulation(prefix, tag):
    path = os.path.join(INS, "{}.insulation_{}.bed".format(prefix, tag))
    mids, scores = [], []
    with open(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.split()
            chrom = parts[0].replace("chr", "")
            if chrom != "9":
                continue
            start = float(parts[1])
            end = float(parts[2])
            mid = (start + end) / 2.0
            if mid < X0 * 1e6 or mid > X1 * 1e6:
                continue
            val = parts[4]
            if val.lower() == "nan":
                continue
            score = float(val)
            if not np.isfinite(score):
                continue
            mids.append(mid / 1e6)
            scores.append(score)
    return np.array(mids), np.array(scores)


def add_contact_box(ax):
    style = dict(fill=False, edgecolor="#111111", linewidth=0.9, zorder=5)
    ax.add_patch(Rectangle((B0, A0), B1 - B0, A1 - A0, **style))
    ax.add_patch(Rectangle((A0, B0), A1 - A0, B1 - B0, **style))


def add_cdkn2b_triangle(ax, x, size=6.5, axis="x"):
    """Red triangle inside the axes so tick labels stay clear."""
    if axis == "x":
        trans = blended_transform_factory(ax.transData, ax.transAxes)
        ax.plot(
            [x], [0.045], marker="v", markersize=size, color="#e31a1c",
            markeredgecolor="#111111", markeredgewidth=0.25, linestyle="none",
            transform=trans, clip_on=False, zorder=80,
        )
    else:
        trans = blended_transform_factory(ax.transAxes, ax.transData)
        ax.plot(
            [0.05], [x], marker="<", markersize=size, color="#e31a1c",
            markeredgecolor="#111111", markeredgewidth=0.25, linestyle="none",
            transform=trans, clip_on=False, zorder=80,
        )


def shade_loci(ax):
    ax.axvspan(A0, A1, color="#111111", alpha=0.10, zorder=0)
    ax.axvspan(B0, B1, color="#111111", alpha=0.10, zorder=0)


def style_ax(ax):
    ax.tick_params(axis="both", which="both", pad=1.5)
    for spine in ax.spines.values():
        spine.set_linewidth(0.6)


def fix_heatmap_ylim(ax, params):
    """Show full 1 Mb and 4 Mb rows (FAN-C ylim clipped them to half a bin)."""
    p = np.asarray(params, dtype=float)
    half0 = (p[1] - p[0]) / 2.0
    half1 = (p[-1] - p[-2]) / 2.0
    ax.set_ylim(p[0] - half0, p[-1] + half1)
    ax.set_yticks(p)
    ax.set_yticklabels(YTICK_LABS)


def add_hm_cbar(fig, ax):
    pos = ax.get_position()
    cax = fig.add_axes([pos.x1 + 0.006, pos.y0, 0.012, pos.height])
    sm = matplotlib.cm.ScalarMappable(
        cmap="RdBu_r",
        norm=matplotlib.colors.Normalize(vmin=-1.2, vmax=1.2),
    )
    sm.set_array([])
    cb = fig.colorbar(sm, cax=cax, ticks=[-1.2, 0.0, 1.2])
    cb.ax.tick_params(labelsize=5.5, width=0.5, length=2.0)
    cb.outline.set_linewidth(0.5)
    return cb


def add_cbar(fig, im, ax, vmax):
    pos = ax.get_position()
    cax = fig.add_axes([pos.x1 + 0.006, pos.y0, 0.012, pos.height])
    ticks = [0, vmax / 2.0, vmax] if vmax <= 10 else [0, 10, 20, 30]
    cb = fig.colorbar(im, cax=cax, ticks=ticks)
    cb.ax.tick_params(labelsize=5.5, width=0.5, length=2.0)
    cb.outline.set_linewidth(0.5)
    return cb


def main():
    _style()
    os.makedirs(HERE, exist_ok=True)
    fig = plt.figure(figsize=(7.2, 9.4))
    outer = gridspec.GridSpec(
        2, 2, figure=fig,
        left=0.08, right=0.90, top=0.96, bottom=0.08,
        wspace=0.34, hspace=0.28,
    )

    map_track_triples = []
    zoom_ims = []
    hm_mappables = []
    for i, (name, prefix, hic_path, vmax) in enumerate(SAMPLES):
        logger.info("%s vmax=%s", name, vmax)
        row, col = divmod(i, 2)
        inner = gridspec.GridSpecFromSubplotSpec(
            3, 2, subplot_spec=outer[row, col],
            height_ratios=[2.20, 0.85, 0.85],
            width_ratios=[1.0, 0.40],
            hspace=0.08, wspace=0.18,
        )
        ax_m = fig.add_subplot(inner[0, 0])
        ax_z = fig.add_subplot(inner[0, 1])
        ax_hm = fig.add_subplot(inner[1, 0])
        ax_l = fig.add_subplot(inner[2, 0])

        hic = fanc.load(hic_path)
        mat = as_array(hic.matrix((REGION, REGION)))
        zmat = as_array(hic.matrix((ZOOM_Y, ZOOM_X)))
        hic.close()

        im = ax_m.imshow(
            mat, origin="upper", interpolation="nearest",
            cmap="Reds", vmin=0, vmax=vmax,
            extent=[X0, X1, X1, X0],
        )
        add_contact_box(ax_m)
        ax_m.set_xlim(X0, X1)
        ax_m.set_ylim(X1, X0)
        ax_m.set_box_aspect(1)
        ax_m.set_xticks([21.5, 22.0, 22.5])
        ax_m.set_yticks([21.5, 22.0, 22.5])
        plt.setp(ax_m.get_xticklabels(), visible=False)
        ax_m.set_ylabel("chr9 (Mb)" if col == 0 else "")
        ax_m.text(
            0.0, 1.06, name, transform=ax_m.transAxes,
            fontsize=8, va="bottom", ha="left",
        )
        add_cdkn2b_triangle(ax_m, CDKN2B_MB, size=6.5)
        style_ax(ax_m)
        ax_m.spines["top"].set_visible(True)
        ax_m.spines["right"].set_visible(True)

        ax_z.imshow(
            zmat, origin="upper", interpolation="nearest",
            cmap="Reds", vmin=0, vmax=vmax,
            extent=[B0, B1, A1, A0],
        )
        ax_z.set_xlim(B0, B1)
        ax_z.set_ylim(A1, A0)
        ax_z.set_box_aspect((A1 - A0) / (B1 - B0))
        ax_z.set_xticks([22.20, 22.30])
        ax_z.set_yticks([21.90, 22.10])
        ax_z.set_xlabel("chr9 (Mb)", fontsize=6)
        ax_z.set_ylabel("chr9 (Mb)", fontsize=6)
        ax_z.tick_params(labelsize=5.5)
        style_ax(ax_z)
        ax_z.spines["top"].set_visible(True)
        ax_z.spines["right"].set_visible(True)
        for spine in ax_z.spines.values():
            spine.set_linewidth(0.9)
        add_cdkn2b_triangle(ax_z, CDKN2B_MB, size=6.0, axis="y")
        zoom_ims.append((im, ax_z, vmax))

        ins = fanc.load(os.path.join(INS, prefix + ".insulation"))
        p_hm = fp.GenomicVectorArrayPlot(
            ins, colormap="RdBu_r", vmin=-1.2, vmax=1.2,
            genomic_format=True, colorbar_symmetry=0,
            ax=ax_hm, show_colorbar=False, aspect=None,
            draw_tick_labels=False, draw_tick_legend=False, draw_chromosome_label=False,
        )
        p_hm.plot(REGION)
        fix_heatmap_ylim(ax_hm, ins._parameters)
        ax_hm.set_xlim(X0 * 1e6, X1 * 1e6)
        plt.setp(ax_hm.get_xticklabels(), visible=False)
        ax_hm.set_xlabel("")
        ax_hm.tick_params(axis="x", length=0)
        ax_hm.tick_params(axis="y", labelsize=5.5, width=0.5, length=2.0)
        style_ax(ax_hm)
        ax_hm.spines["top"].set_visible(True)
        ax_hm.spines["right"].set_visible(True)
        hm_mappables.append(ax_hm)
        ins.close()
        add_cdkn2b_triangle(ax_hm, CDKN2B_BP, size=6.0)

        shade_loci(ax_l)
        # Draw 1.5-4 Mb first; 1 Mb last and on top
        for tag, color in zip(WINDOW_TAGS[1:], LINE_COLORS[1:]):
            mids, scores = read_insulation(prefix, tag)
            if mids.size == 0:
                continue
            order = np.argsort(mids)
            ax_l.plot(
                mids[order], scores[order], color=color, linewidth=0.7,
                solid_capstyle="butt", zorder=2,
            )
        mids, scores = read_insulation(prefix, "1mb")
        if mids.size:
            order = np.argsort(mids)
            ax_l.plot(
                mids[order], scores[order], color=LINE_COLORS[0], linewidth=1.35,
                solid_capstyle="butt", zorder=10,
            )
        ax_l.set_xlim(X0, X1)
        ax_l.set_ylim(-0.7, 1.2)
        ax_l.set_yticks([-0.5, 0.0, 0.5, 1.0])
        ax_l.set_xticks([21.5, 22.0, 22.5])
        ax_l.set_xlabel("chr9 (Mb)")
        ax_l.set_ylabel("Insulation" if col == 0 else "")
        style_ax(ax_l)
        add_cdkn2b_triangle(ax_l, CDKN2B_MB, size=6.5)
        map_track_triples.append((ax_m, ax_hm, ax_l))

    fig.canvas.draw()
    for ax_m, ax_hm, ax_l in map_track_triples:
        pm = ax_m.get_position()
        ax_m.set_box_aspect(None)
        ax_m.set_position(pm)
        ax_hm.set_aspect("auto")
        pl = ax_l.get_position()
        gap = 0.012
        bottom = pl.y0
        track_h = (pm.y0 - bottom - 2.0 * gap) / 2.0
        hm_y = pm.y0 - gap - track_h
        ax_hm.set_position([pm.x0, hm_y, pm.width, track_h])
        ax_l.set_position([pm.x0, bottom, pm.width, track_h])

    fig.canvas.draw()
    for ax_hm in hm_mappables:
        add_hm_cbar(fig, ax_hm)

    last_cb = None
    for im, ax_z, vmax in zoom_ims:
        last_cb = add_cbar(fig, im, ax_z, vmax)
    last_cb.set_label("Normalized contacts", fontsize=6.5)

    handles = [
        Line2D([0], [0], color=col, linewidth=1.35 if i == 0 else 0.8, label=lab)
        for i, (col, lab) in enumerate(zip(LINE_COLORS, WINDOW_LABELS))
    ]
    fig.legend(
        handles=handles, loc="lower center", ncol=7,
        bbox_to_anchor=(0.48, 0.012), handlelength=1.6,
        columnspacing=1.15, labelspacing=0.2,
    )

    out = os.path.join(HERE, "figure_S10.pdf")
    fig.savefig(out, dpi=600, bbox_inches="tight")
    plt.close(fig)
    logger.info("Wrote %s", out)
    return 0


def _style():
    matplotlib.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 7,
        "axes.labelsize": 7,
        "axes.titlesize": 8,
        "axes.linewidth": 0.6,
        "xtick.labelsize": 6.5,
        "ytick.labelsize": 6.5,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 2.5,
        "ytick.major.size": 2.5,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "savefig.dpi": 600,
        "figure.dpi": 300,
        "legend.fontsize": 6,
        "legend.frameon": False,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })


if __name__ == "__main__":
    sys.exit(main())
