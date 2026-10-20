"""
Shared plotting style of the paper's figures
============================================

One place for the look every figure uses: drawn at the printed width (175 mm
for a full-width figure), 8 pt axis text, 7 pt source keys inside the panels
without frames, symbol axis labels (x, y_H2O, m with the gas as subscript),
open symbols for measured data and lines for the model, a cold-to-hot colour
map for temperature and a rainbow map for NaCl molality.

Figures 5 to 8 are drawn in a larger print (10 pt axis text, thicker lines,
larger symbols) so they stay readable at full page width; `large_print` sets
those sizes for the figures drawn inside it and restores the others after.
Every size below is read when a figure is drawn, so the larger print reaches
every helper.

Log axes get round tick values (decades when two or more fall in the range,
else 1-2-5 values), never odd values such as 19 or 34.
"""

from __future__ import annotations

import contextlib
import math
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

# =============================================================================
# Configuration
# =============================================================================

MM = 1.0 / 25.4
FULL_WIDTH_MM = 175.0
COLUMN_WIDTH_MM = 85.0
PT = 8.0                       # every axis text: ticks, axis titles, panel titles
KEY_PT = 7.0                   # source keys inside the panels
LINE_WIDTH = 1.1               # model lines (pt)
MARKER_SIZE = 4.0              # data symbols (pt)
MARKER_EDGE = 0.8
KEY_MARKER_SIZE = 3.0          # symbols in the source keys (pt)
KEY_MARKER_EDGE = 0.6
AXIS_LINE = 0.6                # axis lines and ticks (pt)
DPI = 600
#: the larger print of Figures 5-8
LARGE_PRINT = {"PT": 10.0, "KEY_PT": 8.5, "LINE_WIDTH": 1.5, "MARKER_SIZE": 5.5, "MARKER_EDGE": 1.0,
               "KEY_MARKER_SIZE": 4.2, "KEY_MARKER_EDGE": 0.8, "AXIS_LINE": 0.7}
OKABE_ITO = ("#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7")
#: symbol shapes, one per source (or NaCl level) within a panel group
MARKERS = ("o", "s", "^", "v", "D", "<", ">", "p", "h", "*", "P", "X", "d", "H", "8")
#: symbol colours when a figure colours its sources (Okabe-Ito without black and yellow)
SYMBOL_COLOURS = (OKABE_ITO[5], OKABE_ITO[6], OKABE_ITO[3], OKABE_ITO[1], OKABE_ITO[2], OKABE_ITO[7])
#: dash of the model line of each NaCl level, in level order
LINE_DASHES = ("-", "--", ":", "-.")
BAND_ALPHA = 0.18              # the pale NaCl band behind the lines and symbols
MUTED = "#52514e"              # panel notes (the AAD of a brine panel)
TEMP_MAP, TEMP_SPAN = "turbo", (0.05, 0.95)   # cold (blue) to hot (red), near-black ends trimmed
GAS_SYMBOL = {"H2": "H_2", "CH4": "CH_4", "CO2": "CO_2", "N2": "N_2", "H2S": "H_2S", "C2H6": "C_2H_6",
              "C3H8": "C_3H_8", "n-C4H10": "n{-}C_4H_{10}"}
#: the gas as printed in panel titles and keys (upright text)
GAS_TEXT = {"H2": "H$_2$", "CH4": "CH$_4$", "CO2": "CO$_2$", "N2": "N$_2$", "H2S": "H$_2$S", "C2H6": "C$_2$H$_6$",
            "C3H8": "C$_3$H$_8$", "n-C4H10": "n-C$_4$H$_{10}$"}
P_LABEL = "$P$ / MPa"
T_LABEL = "$T$ / K"
M_NACL_LABEL = "$m_{\\mathrm{NaCl}}$ / (mol kg$^{-1}$)"
YW_LABEL = "$y_{\\mathrm{H_2O}}$"
KEY_DATA = "open symbols = experimental data"


def rc() -> dict:
    """matplotlib settings for the current sizes."""
    return {"font.size": PT, "axes.labelsize": PT, "axes.titlesize": PT, "legend.fontsize": PT,
            "legend.title_fontsize": PT, "xtick.labelsize": PT, "ytick.labelsize": PT, "axes.linewidth": AXIS_LINE,
            "xtick.major.width": AXIS_LINE, "ytick.major.width": AXIS_LINE, "xtick.minor.width": AXIS_LINE * 0.75,
            "ytick.minor.width": AXIS_LINE * 0.75, "xtick.major.size": 3.5 if PT > 8.0 else 3.0,
            "ytick.major.size": 3.5 if PT > 8.0 else 3.0, "xtick.minor.size": 2.0 if PT > 8.0 else 1.8,
            "ytick.minor.size": 2.0 if PT > 8.0 else 1.8, "lines.linewidth": LINE_WIDTH, "savefig.dpi": DPI,
            "figure.dpi": 120, "axes.grid": False, "legend.frameon": False}


def setup():
    """pyplot with the shared style (fixed metadata so two runs give the same files)."""
    os.environ.setdefault("SOURCE_DATE_EPOCH", "0")
    plt.rcParams.update(rc())
    return plt


@contextlib.contextmanager
def large_print():
    """The LARGE_PRINT sizes (module sizes and matplotlib settings) inside the block, restored after."""
    g = globals()
    saved = {k: g[k] for k in LARGE_PRINT}
    saved_rc = {k: plt.rcParams[k] for k in rc()}
    g.update(LARGE_PRINT)
    plt.rcParams.update(rc())
    try:
        yield
    finally:
        g.update(saved)
        plt.rcParams.update(saved_rc)


# =============================================================================
# Labels and colours
# =============================================================================

def x_label(gas: str, k: int = 0) -> str:
    """x of the gas, times 10^k when the axis is scaled."""
    tail = f"\\times10^{{{k}}}" if k else ""
    return f"$x_{{\\mathrm{{{GAS_SYMBOL[gas]}}}}}{tail}$"


def m_label(gas: str) -> str:
    return f"$m_{{\\mathrm{{{GAS_SYMBOL[gas]}}}}}$ / (mol kg$^{{-1}}$)"


def temperature_colours(temperatures):
    """(colour map, normaliser): cold (blue) to hot (red) over the given temperatures."""
    from matplotlib.colors import LinearSegmentedColormap, Normalize

    base = plt.get_cmap(TEMP_MAP)
    lo, hi = TEMP_SPAN
    cmap = LinearSegmentedColormap.from_list("cold_hot", [base(lo + (hi - lo) * i / 32) for i in range(33)])
    return cmap, Normalize(vmin=min(temperatures), vmax=max(temperatures))


def molality_colours(m_max: float):
    """(colour map, normaliser): rainbow over NaCl molality 0 to m_max."""
    from matplotlib.colors import Normalize

    return plt.get_cmap("rainbow"), Normalize(vmin=0.0, vmax=m_max)


def scale_exponent(y_hi: float) -> int:
    """k such that 10^k * y_hi lies in [1, 10): the axis reads 'x 10^k'."""
    return -int(math.floor(math.log10(y_hi))) if y_hi > 0 else 0


# =============================================================================
# Log axes
# =============================================================================

def round_log_ticks(axis, lo: float, hi: float) -> None:
    """Decades when two or more fall in [lo, hi], else round 1-2-5 values (then 1-1.5-2-3-5-7)."""
    from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter

    decades = [e for e in range(math.floor(math.log10(lo)), math.ceil(math.log10(hi)) + 1) if lo <= 10.0 ** e <= hi]
    if len(decades) >= 2:
        return
    for mantissas in ((1.0, 2.0, 5.0), (1.0, 1.5, 2.0, 3.0, 5.0, 7.0),
                      (1.0, 1.2, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0)):
        ticks = [float(f"{mt * 10.0 ** e:.6g}") for e in range(math.floor(math.log10(lo)) - 1,
                                                               math.ceil(math.log10(hi)) + 1)
                 for mt in mantissas if lo <= mt * 10.0 ** e <= hi]
        if len(ticks) >= 3:
            break
    axis.set_major_locator(FixedLocator(ticks))
    axis.set_major_formatter(FuncFormatter(lambda v, _p: f"{v:g}"))
    axis.set_minor_formatter(NullFormatter())


def set_log_limits(ax, p_range, values) -> None:
    """Log-log axes: x over p_range, y from the drawn values widened by 1.25 each way, round ticks."""
    vals = [v for v in values if v is not None and v > 0]
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(*p_range)
    if vals:
        ax.set_ylim(min(vals) / 1.25, max(vals) * 1.25)
    for axis, (lo, hi) in ((ax.xaxis, ax.get_xlim()), (ax.yaxis, ax.get_ylim())):
        round_log_ticks(axis, lo, hi)


def segments(ax, xs, ys, **kwargs) -> None:
    """A line with gaps where the model gave no value (None)."""
    seg_x, seg_y = [], []
    for x, y in list(zip(xs, ys)) + [(None, None)]:
        if y is None:
            if len(seg_x) > 1:
                ax.plot(seg_x, seg_y, **kwargs)
            seg_x, seg_y = [], []
            continue
        seg_x.append(x)
        seg_y.append(y)
