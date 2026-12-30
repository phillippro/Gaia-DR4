"""Shared Type IIn plotting style adapted from Rishabh Teja's plot_style.py.

Keep the original palette and legacy axis helper. For the Letter, call
apply_style(paper=True, columns=2) before creating figures.
"""
import matplotlib as mpl
from matplotlib.container import ErrorbarContainer
from matplotlib.ticker import AutoMinorLocator, MultipleLocator

# Original palette: ocean, teal, amber, coral, violet, slate.
PALETTE = ("#3264A8", "#209B8A", "#D99A28", "#D76561", "#8765B5", "#596979")
FILTER_COLORS = dict(zip(("B", "V", "gp", "rp", "ip"), PALETTE))
FILTER_COLORS.update({"c": "#596979", "o": "#B65B86"})
FILTER_COLORS.update({"U": "#9D4EDD", "UVW1": "#6A4C93",
                      "UVM2": "#B04EA0", "UVW2": "#3B2F80"})
FILTER_MARKERS = dict(zip(("B", "V", "gp", "rp", "ip"),
                          ("o", "s", "^", "D", "v")))

# Keep ground-based rp distinct from Gaia RP (upper-case).
FILTER_COLORS.update(dict(zip(("J", "H", "K", "W1", "W2", "G"), PALETTE)))
FILTER_MARKERS.update(dict(zip(("J", "H", "K", "W1", "W2", "G"),
                               ("o", "s", "^", "D", "v", "P"))))
FILTER_COLORS.update({"BP": PALETTE[0], "RP": "#B65B86"})
FILTER_MARKERS.update({"BP": "<", "RP": ">"})
for alias, canonical in {"g": "gp", "r": "rp", "i": "ip", "Ks": "K",
                         "Gaia_G": "G", "Gaia_BP": "BP", "Gaia_RP": "RP"}.items():
    FILTER_COLORS[alias] = FILTER_COLORS[canonical]
    FILTER_MARKERS[alias] = FILTER_MARKERS[canonical]

COMPONENT_COLORS = {
    "G_total": FILTER_COLORS["G"], "Halpha": PALETTE[3],
    "G_minus_blend": PALETTE[0],
    "echo_only": PALETTE[0], "mixed_total": PALETTE[3],
    "echo": PALETTE[1], "compact": PALETTE[2],
}
COMPONENT_LINESTYLES = {
    "G_total": "-", "Halpha": "--", "G_minus_blend": "-.",
    "echo_only": "-", "mixed_total": "--", "echo": "-.", "compact": ":",
}


def apply_style(paper=False, columns=2):
    """Original defaults, with a compact single/double-column paper mode."""
    if columns not in (1, 2):
        raise ValueError("columns must be 1 or 2")
    mpl.rcParams.update({
        "font.family": "serif", "font.size": 14,
        "mathtext.fontset": mpl.rcParamsDefault["mathtext.fontset"],
        "axes.prop_cycle": mpl.cycler(color=PALETTE),
        "axes.linewidth": 1.0, "axes.facecolor": "white",
        "figure.facecolor": "white", "figure.figsize": (10, 6),
        "lines.linewidth": 0.8, "lines.markersize": 4,
        "errorbar.capsize": 1.0, "axes.axisbelow": True,
        "axes.grid": True, "grid.color": "#AAB4C0",
        "grid.alpha": 0.25, "grid.linewidth": 0.5,
        "grid.linestyle": "-", "savefig.dpi": 300,
        "savefig.bbox": "tight", "legend.frameon": True,
        "legend.fancybox": True, "legend.framealpha": 0.7,
        "xtick.direction": "in", "ytick.direction": "in",
        "xtick.top": True, "ytick.right": True,
        "pdf.fonttype": 42, "ps.fonttype": 42,
        "xtick.major.size": 7, "ytick.major.size": 7,
        "xtick.minor.size": 3.5, "ytick.minor.size": 3.5,
        "xtick.major.width": 1.3, "ytick.major.width": 1.3,
        "xtick.minor.width": 0.7, "ytick.minor.width": 0.7,
        "axes.labelsize": 14, "axes.titlesize": 14,
        "xtick.labelsize": 14, "ytick.labelsize": 14,
        "legend.fontsize": 14,
    })
    if paper:
        # Set the width at creation; use constrained_layout for export.
        mpl.rcParams.update({
            "figure.figsize": (3.4, 2.7) if columns == 1 else (7.0, 4.4),
            "font.size": 9, "axes.labelsize": 10, "axes.titlesize": 10,
            "xtick.labelsize": 9, "ytick.labelsize": 9,
            "legend.fontsize": 9, "lines.linewidth": 1.2,
            "lines.markersize": 3.75, "axes.linewidth": 0.8,
            "mathtext.fontset": "dejavuserif",
            "xtick.major.size": 4, "ytick.major.size": 4,
            "xtick.minor.size": 2, "ytick.minor.size": 2,
            "xtick.major.width": 0.8, "ytick.major.width": 0.8,
            "xtick.minor.width": 0.6, "ytick.minor.width": 0.6,
            "legend.frameon": False, "savefig.bbox": None,
        })


def set_plotparams(ax_obj, xticks=None, yticks=None, grid=True, legend=False,
                   fs=None, ms=1.5, facecolor="white", linewidth=None):
    """Style after plotting. Explicit tick intervals apply only to linear axes.

    Leave fs and linewidth unset to preserve the selected style and artist
    widths. Pass linewidth explicitly only if all existing lines should match.
    """
    ax_obj.set_facecolor(facecolor)
    ax_obj.set_axisbelow(True)
    for axis, spacing in ((ax_obj.xaxis, xticks), (ax_obj.yaxis, yticks)):
        axis.set_ticks_position("both")
        if spacing is not None:
            if axis.get_scale() != "linear":
                raise ValueError("Explicit tick intervals require a linear axis")
            if len(spacing) != 2 or min(spacing) <= 0:
                raise ValueError("Tick intervals must be two positive values")
            axis.set_major_locator(MultipleLocator(spacing[0]))
            axis.set_minor_locator(MultipleLocator(spacing[1]))
        elif axis.get_scale() == "linear":
            axis.set_minor_locator(AutoMinorLocator())
    for axis in ("x", "y"):
        for which in ("major", "minor"):
            kw = {"axis": axis, "which": which, "direction": "in",
                  "length": mpl.rcParams[f"{axis}tick.{which}.size"],
                  "width": mpl.rcParams[f"{axis}tick.{which}.width"]}
            if fs is not None:
                kw["labelsize"] = fs
            ax_obj.tick_params(**kw)
    ax_obj.grid(False, which="both")
    if grid:
        ax_obj.grid(True, which="major", color="#AAB4C0", lw=0.5, alpha=0.25)
        ax_obj.grid(True, which="minor", color="#AAB4C0", lw=0.3, alpha=0.10)
    if linewidth is not None:
        for line in ax_obj.lines:
            line.set_linewidth(linewidth)
    if legend:
        handles, labels = ax_obj.get_legend_handles_labels()
        handles = [h[0] if isinstance(h, ErrorbarContainer) else h
                   for h in handles]
        ax_obj.legend(handles, labels, fontsize=fs or mpl.rcParams["legend.fontsize"],
                      markerscale=ms, frameon=mpl.rcParams["legend.frameon"],
                      fancybox=True, framealpha=0.7)

def label_panel(ax, label, x=0.035, y=0.96, **kwargs):
    """Place a 10 pt bold panel label inside the axes; override as needed."""
    style = dict(fontsize=10, fontweight="bold", ha="left", va="top",
                 transform=ax.transAxes)
    style.update(kwargs)
    return ax.text(x, y, label, **style)
