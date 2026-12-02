# SPDX-License-Identifier: AGPL-3.0-or-later
"""matplotlib renderings of the comparison plots (data from :mod:`genodist.core.synteny`).

The web tool draws the same data as SVG (web_tool/js/plots.js) with the same colours:
forward-strand matches blue, reverse-strand (inverted) matches orange, identity in one blue hue.
"""

import math

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.collections import LineCollection, PolyCollection  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.ticker import FuncFormatter, MaxNLocator  # noqa: E402

INK = "#2b2b29"
MUTED = "#66655f"
GRID = "#e2e1dc"
TRACK = "#c9c8c2"
FORWARD = "#2a78d6"
REVERSE = "#eb6834"
POINT = "#2a78d6"
SURFACE = "#ffffff"
STRAND_LABELS = {"+": "same orientation", "-": "inverted"}
CONTIG_LINES_MAX = 200  # draw contig boundaries up to this many contigs

plt.rcParams.update({
    "font.size": 10, "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": GRID,
    "xtick.color": MUTED, "ytick.color": MUTED, "axes.titlesize": 12, "axes.titleweight": "bold",
    "axes.titlelocation": "left", "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
    "pdf.fonttype": 42,
})  # fmt: skip


def _bp(total: int) -> tuple[FuncFormatter, str]:
    if total >= 2_000_000:
        return FuncFormatter(lambda v, _: f"{v / 1e6:g}"), "Mb"
    return FuncFormatter(lambda v, _: f"{v / 1e3:g}"), "kb"


def _save(fig, outputs) -> None:
    for out in outputs:
        fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)


def _clean(ax) -> None:
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.tick_params(length=2)


def _strand_legend(ax, strands, **kw) -> None:
    handles = [Line2D([], [], color=FORWARD if s == "+" else REVERSE, lw=3, label=STRAND_LABELS[s])
               for s in ("+", "-") if s in strands]  # fmt: skip
    if len(handles) > 1:
        ax.legend(handles=handles, frameon=False, fontsize=9, **kw)


def _contig_lines(ax, axis: dict, orientation: str) -> None:
    contigs = axis["contigs"]
    if 1 < len(contigs) <= CONTIG_LINES_MAX:
        for _, start, _ in contigs[1:]:
            (ax.axvline if orientation == "x" else ax.axhline)(start, color=GRID, lw=0.6, zorder=0)


# ---------------------------------------------------------------- scatter ---
def scatter(data: dict, title: str, outputs) -> None:
    """Summary scatter plot (``synteny.scatter_points``); one point per genome pair."""
    fig, ax = plt.subplots(figsize=(6.4, 4.8))
    pts = data["points"]
    if pts:
        ax.scatter([p["x"] for p in pts], [p["y"] for p in pts], s=36, color=POINT, edgecolors=SURFACE,
                   linewidths=1.2, zorder=3)  # fmt: skip
    for key, line, ha in (("x_guide", ax.axvline, "left"), ("y_guide", ax.axhline, "right")):
        v = data.get(key)
        if v is None:
            continue
        line(v, color=MUTED, lw=0.8, zorder=1)
        if key == "x_guide":
            ax.text(v, 1.0, f" {v:g}%", transform=ax.get_xaxis_transform(), color=MUTED, fontsize=8, ha=ha, va="top")
        else:
            ax.text(1.0, v, f"{v:g}% ", transform=ax.get_yaxis_transform(), color=MUTED, fontsize=8, ha=ha, va="bottom")
    ax.grid(color=GRID, lw=0.6, zorder=0)
    ax.set_axisbelow(True)
    ax.set_xlabel(data["x_label"])
    ax.set_ylabel(data["y_label"])
    _clean(ax)
    n = len(pts)
    ax.set_title(f"{title} — {n} {'ordered ' if data.get('directed') else ''}pair{'s' if n != 1 else ''}")
    if not pts:
        ax.text(0.5, 0.5, "no pairs with a value", transform=ax.transAxes, ha="center", color=MUTED)
    _save(fig, outputs)


# ---------------------------------------------------------------- dot plot ---
def dotplot(data: dict, query: str, reference: str, subtitle: str, outputs) -> None:
    """Dot plot: reference on x, query on y; one line per alignment, coloured by orientation."""
    xt, yt = data["x"]["total"], data["y"]["total"]
    big = max(xt, yt, 1)
    w = 6.5
    h = min(9.0, max(3.0, w * yt / max(xt, 1)))
    fig, ax = plt.subplots(figsize=(w, h))
    segs = data["segments"]
    colours = [FORWARD if s[4] == "+" else REVERSE for s in segs]
    # round caps make every 1 kb fragment visible as a dot at genome scale
    lc = LineCollection([[(s[0], s[1]), (s[2], s[3])] for s in segs], colors=colours,
                        linewidths=1.6 if len(segs) < 20000 else 1.0, capstyle="round")  # fmt: skip
    ax.add_collection(lc)
    ax.set_xlim(0, xt)
    ax.set_ylim(0, yt)
    _contig_lines(ax, data["x"], "x")
    _contig_lines(ax, data["y"], "y")
    fmt, unit = _bp(big)
    ax.xaxis.set_major_formatter(fmt)
    ax.yaxis.set_major_formatter(fmt)
    ax.xaxis.set_major_locator(MaxNLocator(6))
    ax.yaxis.set_major_locator(MaxNLocator(6))
    ax.set_xlabel(f"{reference} ({unit})")
    ax.set_ylabel(f"{query} ({unit})")
    for side in ("top", "right"):
        ax.spines[side].set_visible(True)
    ax.set_title(f"{query} vs {reference}", pad=10 + 13 * (subtitle.count("\n") + 1))
    ax.text(0, 1.01, subtitle, transform=ax.transAxes, color=MUTED, fontsize=9, va="bottom")
    _strand_legend(ax, {s[4] for s in segs}, loc="upper left", bbox_to_anchor=(1.01, 1.0))
    if not segs:
        ax.text(0.5, 0.5, "no alignments", transform=ax.transAxes, ha="center", color=MUTED)
    _save(fig, outputs)


# --------------------------------------------------------- identity profile ---
def profile(data: dict, outputs) -> None:
    """Identity of every other genome along the reference: one small panel per genome."""
    tracks = data["tracks"]
    n = max(1, len(tracks))
    total = data["x"]["total"]
    observed = [b[2] for t in tracks for b in t["bins"] if b[2] is not None]
    lo = min(70.0, 5 * math.floor(min(observed) / 5)) if observed else 70.0
    fig, axes = plt.subplots(n, 1, figsize=(9.5, 1.15 * n + 1.3), sharex=True, squeeze=False)
    fig.subplots_adjust(hspace=0.45)
    for ax, t in zip(axes[:, 0], tracks):
        xs, ys = [], []
        for start, end, ident, _ in t["bins"]:
            y = ident if ident is not None else math.nan
            xs += [start, end]
            ys += [y, y]
        ax.fill_between(xs, lo, ys, color=FORWARD, alpha=0.12, lw=0)
        ax.plot(xs, ys, color=FORWARD, lw=1.2)
        ax.set_ylim(lo, 100)
        ax.set_xlim(0, total)
        ax.set_yticks([lo, (lo + 100) / 2, 100] if 100 - lo >= 20 else [lo, 100])
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
        ax.grid(axis="y", color=GRID, lw=0.6)
        _contig_lines(ax, data["x"], "x")
        _clean(ax)
        ident = "–" if t["identity"] is None else f"{t['identity']:.1f}%"
        ax.text(1.01, 0.62, t["name"], transform=ax.transAxes, fontsize=9, va="center")
        ax.text(1.01, 0.25, f"aligned {t['aligned']:.1f}%, identity {ident}", transform=ax.transAxes,
                fontsize=8, color=MUTED, va="center")  # fmt: skip
    fmt, unit = _bp(total)
    last = axes[-1, 0]
    last.xaxis.set_major_formatter(fmt)
    last.set_xlabel(f"{data['reference']} ({unit})")
    fig.supylabel("identity (%)", fontsize=10, color=INK)
    axes[0, 0].set_title(f"Identity along {data['reference']}", pad=18)
    axes[0, 0].text(0, 1.04, f"mean identity in {data['bin'] / 1000:g} kb windows; gaps = not aligned",
                    transform=axes[0, 0].transAxes, color=MUTED, fontsize=9, va="bottom")  # fmt: skip
    if not tracks:
        axes[0, 0].text(0.5, 0.5, "no other genomes", transform=axes[0, 0].transAxes, ha="center", color=MUTED)
    _save(fig, outputs)


# ----------------------------------------------------------- linear synteny ---
def linear(data: dict, title: str, subtitle: str, outputs) -> None:
    """Genomes as horizontal bars (common scale), with blocks between neighbours.

    Blue = same orientation, orange = inverted; opacity grows with identity.
    """
    genomes = data["genomes"]
    n = len(genomes)
    longest = max((g["total"] for g in genomes), default=1)
    fig, ax = plt.subplots(figsize=(10, 1.15 * n + 1.0))
    ys = [n - 1 - i for i in range(n)]
    bar = 0.09
    idents = [b[5] for link in data["links"] for b in link["blocks"]]
    lo = min(idents) if idents else 0.0

    def alpha(identity):
        t = (identity - lo) / (100.0 - lo) if 100.0 > lo else 1.0
        return 0.18 + 0.55 * max(0.0, min(1.0, t))

    strands = set()
    for link in data["links"]:
        yu, yl = ys[link["upper"]] - bar, ys[link["upper"] + 1] + bar
        polys, colours = [], []
        for u1, u2, l1, l2, strand, identity in link["blocks"]:
            strands.add(strand)
            lower = [(l2, yl), (l1, yl)] if strand == "+" else [(l1, yl), (l2, yl)]
            polys.append([(u1, yu), (u2, yu), *lower])
            base = FORWARD if strand == "+" else REVERSE
            colours.append(matplotlib.colors.to_rgba(base, alpha(identity)))
        ax.add_collection(PolyCollection(polys, facecolors=colours, edgecolors="none", zorder=1))
    for g, y in zip(genomes, ys):
        ax.add_patch(plt.Rectangle((0, y - bar), g["total"], 2 * bar, color=TRACK, lw=0, zorder=2))
        if 1 < len(g["contigs"]) <= CONTIG_LINES_MAX:
            for _, start, _ in g["contigs"][1:]:
                ax.plot([start, start], [y - bar, y + bar], color=SURFACE, lw=0.8, zorder=3)
        ax.text(-0.01 * longest, y, g["name"], ha="right", va="center", fontsize=10)
    ax.set_xlim(0, longest * 1.01)
    ax.set_ylim(-0.4, n - 0.6)
    ax.set_yticks([])
    fmt, unit = _bp(longest)
    ax.xaxis.set_major_formatter(fmt)
    ax.set_xlabel(f"position ({unit})")
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.set_title(title, pad=20)
    ax.text(0, 1.02, subtitle, transform=ax.transAxes, color=MUTED, fontsize=9, va="bottom")
    _strand_legend(ax, strands | {"+"}, loc="upper right", bbox_to_anchor=(1.0, -0.06), ncol=2)
    _save(fig, outputs)
