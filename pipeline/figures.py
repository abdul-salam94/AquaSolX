"""
Figures 2-8 and the revised SI figures: data and drawings
======================================================================

Called by step 06. Each figure is built in its own worker process: its data
are written to output/figures/<figure>.csv (every model curve sample and every
data point, drawn or not, with the reason when not), a few printed numbers to
the figure notes, and the drawing to <figure>.png.

Common rules (every figure):
    * model values: this work with the coefficients of the run, stable root,
      evaluated at any state (a state the model cannot solve is a gap,
      never filled); mole fractions in the figures use
          x = m / (m + 1000/18.01528);
    * the fitted box of a gas and medium: the minimum and maximum T, P (and
      NaCl molality) of its calibration data points;
    * isotherms every 25 K from 273.15 K, inside the fitted temperature range
      widened by 12.5 K; a data point belongs to the nearest isotherm within
      12.5 K (a tie goes to the colder one);
    * at most 4 measurement series (or named parts of a series) per panel,
      the largest by points (for H2 the benchmark sources Wiebe and Gaddy
      1934, Chabab et al. 2020 and 2024 and Torin-Ollarves and Trusler 2021
      first; for n-C4H10 Le Breton and McKetta 1964 always kept);
    * a point is drawn at its panel temperature: value x model(panel T) /
      model(own T), so its distance from the line is its deviation from the
      model at its own state.

Figure 2 (CO2, H2S, H2, N2) and 3 (CH4, C2H6, C3H8, n-C4H10): fresh water,
dissolved gas and water content against pressure at the 3 most-measured
isotherms. Figure 4: the deviation of every calibration point against P and
T. Figure 5: salting-out ln(m0/m) against NaCl molality, up to 3 isotherms
per gas. Figures 6 (H2), 7 (CO2), 8 (H2S), S3 (CH4), S6 (N2): NaCl brine
against pressure, one panel per isotherm with at least 5 points above 1 MPa.
Figures S1, S2, S4, S5, S7-S10: the phase pair per gas with the NaCl band.

The drawing follows the paper's look (plot_style.py, figure_layout.py): open
symbols for data, one symbol per source within a figure, keys inside the
panels that print each source's name as the paper prints it, the colour key and colour bar once under the panels. In the brine
figures the symbol and the dash of a model line mean the NaCl level, the
colour the exact molality. Ties: at the source cap two series with equal
points go in alphabetical order of their series name; in the thinning of
Figure 5 points with equal NaCl molality and pressure follow their original
experimental point identifiers.
"""

from __future__ import annotations

import csv
import math
import re
import statistics
import sys
import warnings
from dataclasses import dataclass, replace
from functools import lru_cache
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from aquasolx import parameters
from aquasolx import salt_model as sm

from pipeline import shared

# =============================================================================
# Configuration
# =============================================================================

N_WATER = 1000.0 / 18.01528        # mole fraction <-> molality in the figures
ISO_BASE_K, ISO_STEP_K, ISO_TOL_K = 273.15, 25.0, 12.5
N_LOG, N_LIN = 20, 60              # linear-axis curves: 20 log samples below 1 MPa, 60 linear above
N_P = 60                           # log-axis curves: log-spaced samples over the box
N_BAND = 40                        # NaCl band: 41 molality levels from 0 to the fitted maximum
N_ISOTHERMS, MAX_SOURCES = 3, 4
STEP_REL_TOL = 1.0e-6
BENCHMARK = {"H2": ("wiebegaddy1934_water", "chabab2020_water", "chabab2024_water", "tot2021_water",
                     "chabab2020_nacl", "chabab2024_nacl", "tot2021_nacl")}
ALWAYS_DRAWN = {"n-C4H10": ("lebreton1964",)}
#: the gas order of the paper's figures and its lower-case sort keys
ORDER = ("CO2", "H2", "CH4", "N2", "H2S", "C2H6", "C3H8", "n-C4H10")
KEY = {g: g.lower().replace("-", "") for g in parameters.GASES}
BOTH_PHASES = {"fig2": ("CO2", "H2S", "H2", "N2"), "fig3": ("CH4", "C2H6", "C3H8", "n-C4H10")}
PHASE_CHANGE_RULE = ("H2S",)        # figure 2: H2S points above the pure-gas phase change are hidden
BRINE_FIGURE = {"H2": "fig6", "CO2": "fig7", "H2S": "fig8", "CH4": "figS3", "N2": "figS6"}
PHASE_PAIR = {"H2": "figS1", "CH4": "figS2", "CO2": "figS4", "N2": "figS5", "H2S": "figS7", "C2H6": "figS8",
              "C3H8": "figS9", "n-C4H10": "figS10"}
EXTRA_ISOTHERM = {"H2": 273.15}     # figure S1 adds the cold-water isotherm
DEV_CLIP, DEV_BAND = 100.0, 10.0    # figure 4: axis cut and shaded band, %
SALT_TEMPS, SALT_MIN_POINTS, SALT_MAX_PER_T = 3, 5, 15   # figure 5
BRINE_PANELS, BRINE_P_COUNT_MPA, BRINE_MIN_POINTS = 4, 1.0, 5  # figures 6-8, S3, S6
GROUP_STEP, MAX_GROUPS, MIN_GROUP_SPACING = 0.05, 6, 0.5      # salinity lines of the brine figures
#: the drawing (sizes in inches; aspect = panel height / width)
SHOWN = ("drawn", "model_refused")  # point statuses of a source kept by the source cap
BOTH_ASPECT = 0.47                  # figures 2 and 3: four gas rows near 200 mm tall
DEV_ASPECT, DEV_GAP_IN, DEV_VGAP_IN, DEV_TICK = 0.62, 0.50, 0.44, 50   # figure 4
DEV_LABEL = r"$100\,(m^{\mathrm{calc}} - m^{\mathrm{exp}})\,/\,m^{\mathrm{exp}}$ / %"
SALT_ASPECT, SALT_LEFT_IN, SALT_GAP_IN, SALT_TOP_IN, SALT_VGAP_IN = 0.46, 0.74, 0.48, 0.28, 0.50   # figure 5
SALT_KEY_COLS = 4
SECHENOV_LW, SECHENOV_DASH = 0.9, (0, (3, 2))
SECHENOV_LABEL = r"$\ln(m^{0}_{\mathrm{gas}}/m_{\mathrm{gas}})$"
#: brine figures: the panel aspect of the paper's 2 x 2 layout; figures 6-8 in large print
BRINE_ASPECT = ((11.1 * (1 - 0.75 / 11.1 - 0.07)) / 2.3) / ((12.4 - 1.8) / 2.28)
LARGE_BRINE = ("H2", "CO2", "H2S")
LARGE_LEFT_IN, LARGE_GAP_IN, LARGE_RIGHT_IN, LARGE_VGAP_IN = 0.74, 0.48, 0.20, 0.50
BRINE_KEY_COLS = 6
LEVEL_SPLIT, LEVEL_FINE, LEVEL_COARSE = 1.0, 0.1, 0.5   # NaCl key levels: 0.1 mol/kg steps below 1, 0.5 from 1
#: phase-pair figures: panel aspect; the band outside the salt-fitted range is lighter and hatched
PAIR_ASPECT = ((12.0 * 0.94 - 0.95) / (3 + 2 * 0.36)) / (11.0 * 0.82 / 2.3)
CONTOUR_LW, EXTRAP_ALPHA, EXTRAP_LINE_ALPHA = 0.5, 0.07, 0.4
EXTRAP_HATCH, HATCH_COLOUR, HATCH_LW = "////", "0.72", 0.45
POINT_HEADER = ["kind", "gas", "leg", "set", "T_iso_K", "T_K", "P_MPa", "m_NaCl", "x_model", "x_measured",
                "m_model", "m_measured", "deviation_pct", "status", "source", "data_row"]


def as_x(m):
    return None if m is None else m / (m + N_WATER)


# =============================================================================
# Model at one state (cached per worker process)
# =============================================================================

_CDIR: list = [None]


@lru_cache(maxsize=None)
def _solve(gas: str, T: float, P: float, m: float, root: str):
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return sm.solve(gas, T, P * 1.0e6, m, root=root, coefficients_dir=_CDIR[0], allow_extrapolation=True)
    except Exception:  # a state the model cannot solve is a gap in the figure, never filled
        return None


def model_m(gas: str, T: float, P: float, m: float = 0.0):
    r = _solve(gas, float(T), float(P), float(m), "stable")
    if r is None or not math.isfinite(r.m_gas) or r.m_gas <= 0.0:
        return None
    return r.m_gas


def model_x(gas, T, P, m=0.0):
    return as_x(model_m(gas, T, P, m))


def model_yw(gas: str, T: float, P: float, root: str = "stable"):
    r = _solve(gas, float(T), float(P), 0.0, root)
    return r.y_w if r is not None and 0.0 < r.y_w < 1.0 else None


def placed(value, own, panel):
    """A measured value moved to the panel temperature: value x panel / own (None when either is missing)."""
    if own is None or panel is None or not own > 0.0:
        return None
    return value * panel / own


# =============================================================================
# Data points, boxes, isotherms, source cap
# =============================================================================

@dataclass(frozen=True)
class Point:
    row: int          # data row number in its file
    source: str
    unit: str         # source, measurement series (and its part), the counting unit of the source cap
    T_K: float
    P_MPa: float
    m_salt: float
    value: float      # measured molality (solubility files) or water mole fraction (water content)
    label: str = ""   # the name in the figure keys: the source, and the part of its series where named
    point_id: str = ""  # original experimental identity, for tied salting-out samples

    @property
    def x_obs(self):
        return as_x(self.value)


@lru_cache(maxsize=1)
def article_point_metadata():
    """Original source identities and the names printed in the article's SI."""
    with open(shared.REPO_DIR / "data" / "article_point_metadata.csv", encoding="utf-8", newline="") as f:
        return {(r["leg"], r["gas"], int(r["data_row"])): r for r in csv.DictReader(f)}


def printed_names(names):
    """The approved drawings omit year letters; source identities remain distinct."""
    return [re.sub(r"\((\d{4})[a-z]\)", r"(\1)", name) for name in names]


def points(rows: list[dict], gas: str, use: str = "fit", measured: str = "m_gas_mol_per_kg") -> list[Point]:
    """Data points with the article's source identity and printed legend name."""
    out = []
    for i, r in enumerate(rows):
        if r["gas"] == gas and r["use"] == use:
            part = r.get("sub_series") or ""
            name = r.get("source_name") or r["source"]
            leg = "yw" if measured == "y_water" else ("brine" if "m_NaCl_mol_per_kg" in r else "freshwater")
            meta = article_point_metadata().get((leg, gas, i + 1)) if use == "fit" else None
            if meta and (abs(float(meta["T_K"]) - r["T_K"]) > 1e-5 or meta["series"] != r["series"]):
                meta = None
            unit = meta["source_id"] if meta else f"{r['source']}/{r['series']}" + (f"/{part}" if part else "")
            label = meta["source_label"] if meta else name + (f", {part}" if part else "")
            out.append(Point(i + 1, r["source"], unit,
                             r["T_K"], r["P_MPa"], r.get("m_NaCl_mol_per_kg") or 0.0, r[measured],
                             label, meta.get("point_id", "") if meta else ""))
    return out


class Box:
    """The fitted box of one gas and medium: minimum and maximum of its calibration data points."""

    def __init__(self, pts, brine: bool):
        self.brine = brine
        self.T = (min(p.T_K for p in pts), max(p.T_K for p in pts))
        self.P = (min(p.P_MPa for p in pts), max(p.P_MPa for p in pts))
        self.m = (min(p.m_salt for p in pts), max(p.m_salt for p in pts)) if brine else (0.0, 0.0)

    def outside(self, p) -> bool:
        out = not (self.T[0] <= p.T_K <= self.T[1] and self.P[0] <= p.P_MPa <= self.P[1])
        return out or (self.brine and not self.m[0] <= p.m_salt <= self.m[1])

    def isotherms(self) -> list[float]:
        lo, hi = self.T[0] - ISO_TOL_K, self.T[1] + ISO_TOL_K
        k = math.ceil((lo - ISO_BASE_K) / ISO_STEP_K - 1e-9)
        out = []
        while ISO_BASE_K + k * ISO_STEP_K <= hi + 1e-9:
            out.append(round(ISO_BASE_K + k * ISO_STEP_K, 2))
            k += 1
        return out

    def molalities(self) -> list[float]:
        return [float(i) for i in range(0, int(math.floor(self.m[1] + 1e-9)) + 1)]

    def pressure_grid(self) -> list[float]:
        lo, hi = self.P
        grid: list[float] = []
        top_log = min(1.0, hi)
        if lo < top_log:
            step = (math.log10(top_log) - math.log10(lo)) / N_LOG
            grid += [10.0 ** (math.log10(lo) + i * step) for i in range(N_LOG)]
            start = top_log
        else:
            start = lo
        grid += [start + (hi - start) * i / N_LIN for i in range(N_LIN + 1)]
        grid[0], grid[-1] = lo, hi
        return [min(max(p, lo), hi) for p in grid]

    def log_pressures(self) -> list[float]:
        lo, hi = self.P
        step = (math.log10(hi) - math.log10(lo)) / (N_P - 1)
        grid = [10.0 ** (math.log10(lo) + i * step) for i in range(N_P)]
        grid[0], grid[-1] = lo, hi
        return [min(max(p, lo), hi) for p in grid]

    def curve_inside(self, T, P, m) -> bool:
        ok = self.T[0] - ISO_TOL_K - 1e-9 <= T <= self.T[1] + ISO_TOL_K + 1e-9 and self.P[0] <= P <= self.P[1]
        return ok and (not self.brine or 0.0 <= m <= self.m[1])


def nearest_isotherm(T: float, isotherms):
    if not isotherms:
        return None
    best = min(isotherms, key=lambda t: (abs(t - T), t))
    return best if abs(best - T) <= ISO_TOL_K else None


def inbox(box: Box, pts) -> list[tuple]:
    """(point, its isotherm) for the points inside the box and within 12.5 K of an isotherm."""
    iso = box.isotherms()
    out = []
    for p in pts:
        if box.outside(p):
            continue
        t = nearest_isotherm(p.T_K, iso)
        if t is not None:
            out.append((p, t))
    return out


def isotherm_counts(box: Box, pts) -> dict:
    counts = {T: 0 for T in box.isotherms()}
    for p in pts:
        t = nearest_isotherm(p.T_K, box.isotherms())
        if t is not None:
            counts[t] += 1
    return counts


def ranked_isotherms(box: Box, pts, k: int) -> tuple[list[float], dict]:
    counts = isotherm_counts(box, pts)
    ranked = sorted(counts, key=lambda T: (-counts[T], T))
    return sorted(ranked[:k]), counts


def assigned(box: Box, pts, T: float) -> list:
    return [p for p, t in inbox(box, pts) if t == T]


def panel_sources(gas: str, pts) -> tuple[list, list]:
    """At most MAX_SOURCES series (benchmark and always-drawn first, then by points): (shown, kept)."""
    counts: dict = {}
    for p in pts:
        counts[p.unit] = counts.get(p.unit, 0) + 1
    order = sorted(counts, key=lambda s: (-counts[s], s))
    first = set(BENCHMARK.get(gas, ())) | set(ALWAYS_DRAWN.get(gas, ()))
    forced = [s for s in order if s.split("/")[0] in first]
    kept = forced + [s for s in order if s not in forced][:MAX_SOURCES - len(forced)]
    return [p for p in pts if p.unit in kept], kept


# =============================================================================
# Figures 2 and 3: both phases in fresh water
# =============================================================================

BOTH_HEADER = ["kind", "phase", "gas", "T_iso_K", "T_K", "P_MPa", "x_model", "x_measured", "y_w_model",
               "y_w_measured", "status", "source", "data_row", "model_at_panel_T", "plotted"]


def phase_change_pressure(found: list[dict]):
    steps = [f["P_lo"] for f in found if f["step"] and f["side"] == "pure gas"]
    return min(steps) if steps else None


def both_phases(name: str, gases, data: dict, preds: dict) -> dict:
    rows, notes, drawn = [], [], []
    for gas in gases:
        fit = points(data["freshwater"], gas)
        box = Box(fit, False)
        isotherms, counts = ranked_isotherms(box, fit, N_ISOTHERMS)
        x_at = {T: assigned(box, fit, T) for T in isotherms}
        curves, yw_curves, hidden_at = {}, {}, {}
        for T in isotherms:
            grid = box.pressure_grid()
            extra, found = sm.phase_switches(gas, T, grid, STEP_REL_TOL, _CDIR[0])
            curves[T] = sorted([(P, model_x(gas, T, P)) for P in grid] + [(P, model_x(gas, T, P)) for P in extra],
                               key=lambda s: s[0])
            yw_curves[T] = [(P, model_yw(gas, T, P)) for P, _x in curves[T]]
            P_k = phase_change_pressure(found) if gas in PHASE_CHANGE_RULE else None
            if P_k is not None:
                x_k = model_x(gas, T, P_k)
                hidden_at[T] = {p.row for p in x_at[T] if p.P_MPa > P_k or p.x_obs > x_k}
        x_kept, _k = panel_sources(gas, [p for T in isotherms for p in x_at[T]])
        hidden = set().union(*hidden_at.values()) if hidden_at else set()
        x_shown = [p for p in x_kept if p.row not in hidden]
        yws = points(data["water_content"], gas, measured="y_water")
        yw_at = [(p, t) for p, t in inbox(box, yws) if t in isotherms]
        y_shown, _ky = panel_sources(gas, [p for p, _t in yw_at])
        notes.append([name, "isotherms (K)", gas, "|".join(f"{T:.2f}" for T in isotherms)])
        for T in isotherms:
            for (P, x), (_P, y) in zip(curves[T], yw_curves[T]):
                rows.append(["curve", "both", gas, T, T, P, x, None, y, None,
                             "ok" if x is not None and y is not None else "refused", "", "", None, None])
            for p in x_at[T]:
                shown = p in x_shown
                own = as_x(preds[("freshwater", p.row)])
                panel = model_x(gas, T, p.P_MPa) if shown else None
                v = placed(p.x_obs, own, panel) if shown else None
                status = (("drawn" if v is not None else "model_refused") if shown else
                          "hidden_above_phase_change" if p in x_kept else "not_shown_source_cap")
                rows.append(["point", "liquid", gas, T, p.T_K, p.P_MPa, own, p.x_obs, None, None, status,
                             p.source, p.row, panel, v])
                if v is not None:
                    drawn.append(("liquid", gas, T, p.P_MPa, v, p.source))
            for p, t in yw_at:
                if t != T:
                    continue
                shown = p in y_shown
                own = model_yw(gas, p.T_K, p.P_MPa, "vapour")
                panel = model_yw(gas, T, p.P_MPa) if shown else None
                v = placed(p.value, own, panel) if shown else None
                status = ("drawn" if v is not None else "model_refused") if shown else "not_shown_source_cap"
                rows.append(["point", "gas", gas, T, p.T_K, p.P_MPa, None, None, own, p.value, status, p.source,
                             p.row, panel, v])
                if v is not None:
                    drawn.append(("gas", gas, T, p.P_MPa, v, p.source))
    return {"header": BOTH_HEADER, "rows": rows, "notes": notes, "drawn": drawn}


def draw_both_phases(fig_rows: list, gases, names: dict, path: Path) -> None:
    """A row per gas: dissolved gas (linear axes) and water content (log y) against pressure.

    Colour = isotherm (one cold-to-hot scale for the figure), symbol = source (one per source for
    the figure, different within a gas row); each panel keys the sources drawn on it, inside the
    panel; the temperature key once at the bottom."""
    from pipeline import figure_layout as fl
    from pipeline import plot_style as ps
    plt = ps.setup()
    fig, axes = fl.grid(plt, len(gases), 2, BOTH_ASPECT)
    all_T = sorted({r[3] for r in fig_rows if r[0] == "curve"})
    cmap, norm = ps.temperature_colours(all_T)
    groups, marks, keyed = [], [], {}
    for (ax_x, ax_y), gas in zip(axes, gases):
        mine = [r for r in fig_rows if r[2] == gas]
        curves = [r for r in mine if r[0] == "curve"]
        pts = [r for r in mine if r[0] == "point"]
        shown = [r for r in pts if r[10] in SHOWN]
        drawn = [r for r in pts if r[14] is not None]
        x_vals = [r[6] for r in curves if r[6] is not None] + [r[14] for r in drawn if r[1] == "liquid"]
        y_vals = [r[8] for r in curves if r[8] is not None] + [r[14] for r in drawn if r[1] == "gas"]
        k = ps.scale_exponent(max(x_vals))
        scale = 10.0 ** k
        for T in sorted({r[3] for r in curves}):
            c = [r for r in curves if r[3] == T]
            ps.segments(ax_x, [r[5] for r in c], [None if r[6] is None else r[6] * scale for r in c],
                        color=cmap(norm(T)), lw=ps.LINE_WIDTH, zorder=3)
            ps.segments(ax_y, [r[5] for r in c], [r[8] for r in c], color=cmap(norm(T)), lw=ps.LINE_WIDTH, zorder=3)
        for r in drawn:
            liquid = r[1] == "liquid"
            marks.append((ax_x if liquid else ax_y, r[5], r[14] * (scale if liquid else 1.0), names[(r[1], r[12])],
                          cmap(norm(r[3]))))
        counts: dict = {}
        for r in shown:
            counts[names[(r[1], r[12])]] = counts.get(names[(r[1], r[12])], 0) + 1
        groups.append((ps.GAS_TEXT[gas], counts))
        keyed[gas] = tuple({names[(r[1], r[12])] for r in shown if r[1] == phase} for phase in ("liquid", "gas"))
        P_max = max(r[5] for r in curves)
        for ax in (ax_x, ax_y):
            ax.set_xlim(0.0, P_max)
            ax.set_xlabel(ps.P_LABEL)
        ax_x.set_ylim(0.0, max(x_vals) * scale * 1.05)
        ax_y.set_yscale("log")
        ax_y.set_ylim(min(y_vals) / 1.25, max(y_vals) * 1.25)
        ax_x.set_ylabel(ps.x_label(gas, k))
        ax_y.set_ylabel(ps.YW_LABEL)
        ax_x.set_title(f"{ps.GAS_TEXT[gas]}, aqueous phase", loc="left")
        ax_y.set_title(f"{ps.GAS_TEXT[gas]}, non-aqueous phase", loc="left")
        if not any(r[1] == "gas" for r in pts):
            ax_y.text(0.5, 0.5, "no water-content data in the box", transform=ax_y.transAxes, ha="center",
                      va="center", color=ps.MUTED)
    style, entries = fl.figure_symbols(groups)
    for ax, P, y, src, colour in marks:
        ax.plot([P], [y], ls="none", marker=style[src][0], mfc="none", mec=colour, ms=ps.MARKER_SIZE,
                mew=ps.MARKER_EDGE, zorder=4)
    for (ax_x, ax_y), gas in zip(axes, gases):
        row = fl.group_entries(entries, ps.GAS_TEXT[gas])
        for ax, other, ids in ((ax_x, ax_y, keyed[gas][0]), (ax_y, ax_x, keyed[gas][1])):
            hs, ts = fl.symbol_handles(plt, [e for e in row if e[2] in ids], ms=ps.KEY_MARKER_SIZE,
                                       mew=ps.KEY_MARKER_EDGE)
            fl.inside_key((ax, other), hs, printed_names(ts))
    t_handles = [plt.Line2D([], [], color=cmap(norm(T)), lw=ps.LINE_WIDTH) for T in all_T]
    fl.bottom_key(fig, [(t_handles, [f"{T:.2f} K" for T in all_T], len(all_T),
                         "colour = temperature (lines = model); " + ps.KEY_DATA)])
    fl.save(fig, path)


# =============================================================================
# Figure 4: deviation of every calibration point
# =============================================================================

def deviation(data: dict, preds: dict) -> dict:
    rows, notes = [], []
    for leg, key in (("freshwater", "freshwater"), ("brine", "brine")):
        fits = {g: points(data[key], g) for g in ORDER}
        order = sorted(ORDER, key=lambda g: (-len(fits[g]), KEY[g]))
        n = drawn = band = above = below = 0
        for gas in order:
            for p in fits[gas]:
                m = preds[(key, p.row)]
                d = None if m is None else 100.0 * (m / p.value - 1.0)
                n += 1
                status = "drawn"
                if d is not None:
                    drawn += 1
                    band += abs(d) <= DEV_BAND
                    if d > DEV_CLIP:
                        above, status = above + 1, f"edge_above_+{DEV_CLIP:g}"
                    elif d < -DEV_CLIP:
                        below, status = below + 1, f"edge_below_-{DEV_CLIP:g}"
                else:
                    status = "drawn_model_refused"
                rows.append(["point", gas, leg, "fit", None, p.T_K, p.P_MPa, p.m_salt, as_x(m), p.x_obs, m,
                             p.value, d, status, p.source, p.row])
        medium = "fresh water" if leg == "freshwater" else "NaCl brine"
        notes += [["fig4", "data points", medium, n], ["fig4", "data points drawn", medium, drawn],
                  ["fig4", f"inside +/-{DEV_BAND:g} %", medium, band],
                  ["fig4", f"share inside +/-{DEV_BAND:g} % (%)", medium, 100.0 * band / drawn],
                  ["fig4", f"beyond +{DEV_CLIP:g} % (at the edge)", medium, above],
                  ["fig4", f"beyond -{DEV_CLIP:g} % (at the edge)", medium, below]]
    notes += [["fig4", "axis cut (%)", "all", DEV_CLIP], ["fig4", "shaded band (%)", "all", DEV_BAND]]
    return {"header": POINT_HEADER, "rows": rows, "notes": notes}


def draw_deviation(fig_rows: list, path: Path) -> None:
    """Rows fresh water and NaCl brine, columns P (log) and T; a point beyond the axis cut is a filled
    triangle on the panel edge, pointing outward; the gas key once at the bottom."""
    from matplotlib.patches import Patch

    from pipeline import figure_layout as fl
    from pipeline import plot_style as ps
    plt = ps.setup()
    fig, axes = fl.grid(plt, 2, 2, DEV_ASPECT, gap_in=DEV_GAP_IN, vgap_in=DEV_VGAP_IN)
    colour = dict(zip(ORDER, ps.OKABE_ITO))
    colour["C3H8"] = "#999999"                     # vermillion would read like H2's orange
    for i, leg in enumerate(("freshwater", "brine")):
        mine = [r for r in fig_rows if r[2] == leg and r[12] is not None]
        order = sorted(ORDER, key=lambda g: (-sum(r[1] == g for r in fig_rows if r[2] == leg), KEY[g]))
        for j, (col, label, scale) in enumerate(((6, ps.P_LABEL, "log"), (5, ps.T_LABEL, "linear"))):
            ax = axes[i, j]
            ax.axhspan(-DEV_BAND, DEV_BAND, color="0.88", lw=0, zorder=0)
            ax.axhline(0.0, color="0.35", lw=ps.LINE_WIDTH * 0.7, zorder=1)
            for gas in order:
                pts = [r for r in mine if r[1] == gas]
                inner = [r for r in pts if abs(r[12]) <= DEV_CLIP]
                ax.plot([r[col] for r in inner], [r[12] for r in inner], ls="none", marker="o",
                        ms=ps.MARKER_SIZE * 0.8, mfc="none", mec=colour[gas], mew=0.6, alpha=0.75, zorder=3)
                for sign, mk in ((1.0, "^"), (-1.0, "v")):
                    edge = [r[col] for r in pts if sign * r[12] > DEV_CLIP]
                    if edge:
                        ax.plot(edge, [sign * DEV_CLIP] * len(edge), ls="none", marker=mk, ms=ps.MARKER_SIZE,
                                mfc=colour[gas], mec=colour[gas], mew=0.4, clip_on=False, zorder=4)
            ax.set_xscale(scale)
            lo, hi = min(r[col] for r in mine), max(r[col] for r in mine)
            if scale == "log":
                ax.set_xlim(lo / 1.3, hi * 1.3)
                ps.round_log_ticks(ax.xaxis, *ax.get_xlim())
            else:
                ax.set_xlim(lo - 0.03 * (hi - lo), hi + 0.03 * (hi - lo))
            ax.set_ylim(-DEV_CLIP, DEV_CLIP)
            ax.set_yticks([float(v) for v in range(-int(DEV_CLIP), int(DEV_CLIP) + 1, DEV_TICK)])
            ax.set_title("fresh water" if leg == "freshwater" else "NaCl brine", loc="left")
            ax.set_xlabel(label if i == 1 else "")
            ax.set_ylabel(DEV_LABEL if j == 0 else "")
    handles = [plt.Line2D([], [], ls="none", marker="o", ms=ps.MARKER_SIZE, mfc="none", mec=colour[g],
                          mew=ps.MARKER_EDGE) for g in ORDER]
    handles += [Patch(color="0.88", lw=0), plt.Line2D([], [], ls="none", marker="^", ms=ps.MARKER_SIZE, mfc="0.35",
                                                       mec="0.35")]
    texts = [ps.GAS_TEXT[g] for g in ORDER] + [f"±{DEV_BAND:g} %", f"beyond ±{DEV_CLIP:g} % (at the edge)"]
    fl.bottom_key(fig, [(handles, texts, 5, "colour = gas; " + ps.KEY_DATA)])
    fl.save(fig, path)


# =============================================================================
# Figure 5: salting-out
# =============================================================================

SALT_HEADER = ["kind", "gas", "T_iso_K", "T_K", "P_MPa", "P_rep_MPa", "m_NaCl", "m_measured", "m_model_fresh",
               "m_model_brine", "ratio_measured", "ratio_model", "status", "reason", "sort_rank", "source",
               "data_row"]


def _thin(pts) -> tuple[list, dict]:
    order = sorted(pts, key=lambda p: (p.m_salt, p.P_MPa, p.point_id or str(p.row)))
    rank = {p.row: i for i, p in enumerate(order)}
    n = len(order)
    if n <= SALT_MAX_PER_T:
        return order, rank
    picks = [round(i * (n - 1) / (SALT_MAX_PER_T - 1)) for i in range(SALT_MAX_PER_T)]
    return [order[k] for k in picks], rank


def _temperature_view(gas, at_T, kept):
    capped = [p for p in at_T if p.unit in kept]
    fresh_of = {p.row: model_m(gas, p.T_K, p.P_MPa) for p in capped}
    eligible = [p for p in capped if fresh_of[p.row] is not None]
    shown, rank = _thin(eligible)
    P_rep = statistics.median(p.P_MPa for p in shown) if shown else None
    return {"capped": capped, "fresh_of": fresh_of, "shown": shown, "rank": rank, "P_rep": P_rep}


def salting_out(data: dict, preds: dict) -> dict:
    rows, notes, placed_of = [], [], {}
    temps_of = {}
    for gas in ORDER:
        fit = points(data["brine"], gas)
        box = Box(fit, True)
        _all, counts = ranked_isotherms(box, fit, len(box.isotherms()))
        chosen, at = [], {}
        for T in sorted(counts, key=lambda T: (-counts[T], T)):
            if len(chosen) == SALT_TEMPS:
                break
            if counts[T] < SALT_MIN_POINTS:
                continue
            at_T = assigned(box, fit, T)
            trial = {**at, T: at_T}
            _s, kept = panel_sources(gas, [p for t in trial for p in trial[t]])
            view = _temperature_view(gas, at_T, kept)
            if view["P_rep"] is None or model_m(gas, T, view["P_rep"]) is None:
                continue
            chosen.append(T)
            at[T] = at_T
        temps = sorted(chosen)
        temps_of[gas] = temps
        pooled = [p for T in temps for p in at[T]]
        _s, kept = panel_sources(gas, pooled)
        for T in temps:
            v = _temperature_view(gas, at[T], kept)
            P_rep, shown_rows = v["P_rep"], {p.row for p in v["shown"]}
            levels = [box.m[1] * i / N_BAND for i in range(N_BAND)] + [box.m[1]]
            curve = [(m, model_m(gas, T, P_rep, m)) for m in levels]
            ref = curve[0][1]
            for p in v["shown"]:      # drawn at the line's ratio at its molality x its measured / model ratio
                line_at_m = model_m(gas, T, P_rep, p.m_salt)
                placed_of[(gas, T, p.row)] = placed(p.value, preds[("brine", p.row)],
                                                    None if line_at_m is None else line_at_m / ref)
            for m, mg in curve:
                rows.append(["curve", gas, T, T, P_rep, P_rep, m, None, ref, mg, None,
                             None if mg is None else mg / ref, "ok" if mg is not None else "refused", "", None, "", ""])
            m1, mg1 = curve[1]
            if mg1 is not None:
                notes.append(["fig5", f"Sechenov coefficient at low salt, {T:.2f} K (kg/mol)", gas,
                              math.log(ref / mg1) / m1])
            for p in sorted(at[T], key=lambda p: (p.m_salt, p.P_MPa, p.point_id or str(p.row))):
                pred, fresh = preds[("brine", p.row)], v["fresh_of"].get(p.row)
                if p.unit not in kept:
                    status, reason = "not_shown", "source_cap"
                elif fresh is None:
                    status, reason = "not_shown", "model_refused_fresh"
                elif p.row in shown_rows:
                    status, reason = "shown", ""
                else:
                    status, reason = "not_shown", f"thinned_max_{SALT_MAX_PER_T}_per_T"
                rows.append(["point", gas, T, p.T_K, p.P_MPa, P_rep, p.m_salt, p.value, fresh, pred,
                             None if fresh is None else p.value / fresh,
                             None if pred is None or fresh is None else pred / fresh, status, reason,
                             v["rank"].get(p.row), p.source, p.row])
        for p in fit:
            if p in pooled:
                continue
            rows.append(["point", gas, nearest_isotherm(p.T_K, box.isotherms()), p.T_K, p.P_MPa, None, p.m_salt,
                         p.value, None, preds[("brine", p.row)], None, None, "not_shown", "other_isotherm", None,
                         p.source, p.row])
        notes.append(["fig5", "isotherms (K)", gas, "|".join(f"{T:.2f}" for T in temps)])
    common = set.intersection(*(set(t) for t in temps_of.values()))
    notes.append(["fig5", "isotherm common to every gas (K)", "all", "|".join(f"{T:.2f}" for T in sorted(common))])
    # the CH4 Blount and Price (1982) points shown below zero (measured brine above the fresh-water model)
    blount = [r for r in rows if r[0] == "point" and r[1] == "CH4" and r[12] == "shown" and r[15] == "Blount1982"
              and r[10] is not None and r[10] > 1.0]
    for r in blount:
        notes.append(["fig5", "CH4 Blount1982 point below zero: m NaCl (mol/kg)", f"row {r[16]}", r[6]])
        notes.append(["fig5", "CH4 Blount1982 point below zero: above the model (%)", f"row {r[16]}",
                      100.0 * (r[7] / r[9] - 1.0)])
    return {"header": SALT_HEADER, "rows": rows, "notes": notes, "placed": placed_of}


def draw_salting_out(fig_rows: list, placed_of: dict, names: dict, path: Path) -> None:
    """A panel per gas (4 x 2, large print): the model line ln(m0/m) per isotherm, the dashed
    Sechenov line through 0 with the model's slope at the first salt level, and the shown points
    at -ln(placed ratio); colour = isotherm, symbol = source (keyed inside each gas panel)."""
    from pipeline import figure_layout as fl
    from pipeline import plot_style as ps
    plt = ps.setup()
    temps = sorted({r[2] for r in fig_rows if r[0] == "curve"})
    cmap, norm = ps.temperature_colours(temps)
    shown = [r for r in fig_rows if r[0] == "point" and r[12] == "shown"]
    groups = []
    for gas in ORDER:
        counts: dict = {}
        for r in shown:
            if r[1] == gas:
                counts[names[("brine", r[16])]] = counts.get(names[("brine", r[16])], 0) + 1
        groups.append((ps.GAS_TEXT[gas], counts))
    with ps.large_print():
        fig, axes = fl.grid(plt, 4, 2, SALT_ASPECT, left_in=SALT_LEFT_IN, gap_in=SALT_GAP_IN, top_in=SALT_TOP_IN,
                            vgap_in=SALT_VGAP_IN)
        style, entries = fl.figure_symbols(groups)
        for ax, gas in zip(axes.flat, ORDER):
            curves = [r for r in fig_rows if r[0] == "curve" and r[1] == gas]
            m_max = max(r[6] for r in curves)
            for T in sorted({r[2] for r in curves}):
                c = [r for r in curves if r[2] == T]
                colour, ref = cmap(norm(T)), c[0][8]
                ps.segments(ax, [r[6] for r in c], [None if r[9] is None else math.log(ref / r[9]) for r in c],
                            color=colour, lw=ps.LINE_WIDTH, zorder=3)
                if c[1][9] is not None:
                    k_s = math.log(ref / c[1][9]) / c[1][6]
                    ax.plot([0.0, m_max], [0.0, k_s * m_max], color=colour, lw=SECHENOV_LW, ls=SECHENOV_DASH, zorder=2)
                for r in shown:
                    v = placed_of.get((gas, T, r[16])) if r[1] == gas and r[2] == T else None
                    if v is not None:
                        ax.plot([r[6]], [-math.log(v)], ls="none", marker=style[names[("brine", r[16])]][0],
                                mfc="none", mec=colour, ms=ps.MARKER_SIZE, mew=ps.MARKER_EDGE, alpha=0.9, zorder=4)
            ax.set_ylim(bottom=min(0.0, ax.get_ylim()[0]))
            ax.set_xlim(-0.02 * m_max, 1.02 * m_max)
            ax.axhline(0.0, color="0.6", lw=0.6, ls=":", zorder=2)
            ax.set_title(ps.GAS_TEXT[gas], loc="left")
        fl.share_labels(axes, ps.M_NACL_LABEL, SECHENOV_LABEL)
        for ax, gas in zip(axes.flat, ORDER):
            hs, ts = fl.symbol_handles(plt, fl.group_entries(entries, ps.GAS_TEXT[gas]), ms=ps.KEY_MARKER_SIZE,
                                       mew=ps.KEY_MARKER_EDGE)
            fl.inside_key((ax,), hs, printed_names(ts))
        t_handles = [plt.Line2D([], [], color=cmap(norm(T)), lw=ps.LINE_WIDTH) for T in temps]
        t_handles.append(plt.Line2D([], [], color="0.3", lw=SECHENOV_LW, ls=SECHENOV_DASH))
        fl.bottom_key(fig, [(t_handles, [f"{T:.2f} K" for T in temps] + ["Sechenov line"], SALT_KEY_COLS,
                             "colour = temperature (solid lines = model); " + ps.KEY_DATA)])
        fl.save(fig, path)


# =============================================================================
# Figures 6-8, S3, S6: one gas in NaCl brine
# =============================================================================

def _salinity_key(m: float) -> int:
    return int(math.floor(m / GROUP_STEP + 0.5))


def merged_groups(pts) -> tuple[list, dict]:
    """At most 6 salinity groups at least 0.5 mol/kg apart: ([(index, mean m, n)], {row: index})."""
    raw: dict = {}
    for p in pts:
        raw.setdefault(_salinity_key(p.m_salt), []).append(p.m_salt)
    groups = [(k, sum(v) / len(v), len(v)) for k, v in sorted(raw.items())]
    anchors: list = []
    for _k, m, _n in sorted(groups, key=lambda g: (-g[2], g[1])):
        if len(anchors) < MAX_GROUPS and all(abs(m - a) >= MIN_GROUP_SPACING for a in anchors):
            anchors.append(m)
    anchors.sort()
    home = {k: min(range(len(anchors)), key=lambda i: (abs(m - anchors[i]), i)) for k, m, _n in groups}
    members: dict = {i: [] for i in range(len(anchors))}
    group_of = {}
    for p in pts:
        i = home[_salinity_key(p.m_salt)]
        members[i].append(p.m_salt)
        group_of[p.row] = i
    return [(i, sum(v) / len(v), len(v)) for i, v in members.items()], group_of


def brine(gas: str, data: dict, preds: dict) -> dict:
    name = BRINE_FIGURE[gas]
    fit = points(data["brine"], gas)
    box = Box(fit, True)
    high = [p for p in fit if p.P_MPa > BRINE_P_COUNT_MPA]
    _r, counts = ranked_isotherms(box, high, len(box.isotherms()))
    ranked = sorted(counts, key=lambda T: (-counts[T], T))
    isotherms = sorted(T for T in ranked[:BRINE_PANELS] if counts[T] >= BRINE_MIN_POINTS)
    rows, notes = [], [[name, "panel isotherms (K)", gas, "|".join(f"{T:.2f}" for T in isotherms)]]
    levels = [box.m[1] * i / N_BAND for i in range(N_BAND)] + [box.m[1]]
    for T in isotherms:
        at_T = assigned(box, fit, T)
        shown, _kept = panel_sources(gas, at_T)
        sel, orig = [], {}
        for p in shown:
            v = placed(p.value, preds[("brine", p.row)], model_m(gas, T, p.P_MPa, p.m_salt))
            orig[p.row] = p.value
            if v is not None:
                sel.append(replace(p, value=v))

        def curve(kind, m):
            for P in box.log_pressures():
                mg = model_m(gas, T, P, m)
                rows.append([kind, gas, "brine", "fit", T, T, P, m, as_x(mg), None, mg, None, None,
                             "ok" if mg is not None else "refused", "", None, None])
        for m in levels:
            curve("band", m)
        groups, _group_of = merged_groups(sel)
        for _i, m, _n in groups:
            curve("line", m)
        for p in sel:
            own = preds[("brine", p.row)]
            m0 = orig[p.row]
            rows.append(["point", gas, "brine", "fit", T, p.T_K, p.P_MPa, p.m_salt, as_x(own), as_x(m0), own, m0,
                         None if own is None else 100.0 * (own / m0 - 1.0), "drawn" if own is not None else
                         "drawn_model_refused", p.source, p.row, p.value])
        for p in at_T:
            if p in shown:
                continue
            own = preds[("brine", p.row)]
            rows.append(["point", gas, "brine", "fit", T, p.T_K, p.P_MPa, p.m_salt, as_x(own), p.x_obs, own, p.value,
                         None if own is None else 100.0 * (own / p.value - 1.0),
                         "not_shown_source_cap" if own is not None else "not_shown_source_cap_model_refused",
                         p.source, p.row, None])
    return {"header": POINT_HEADER + ["m_plotted"], "rows": rows, "notes": notes}


def level_of(m: float) -> float:
    """The key's rounded NaCl molality of a salinity line at mean m: 0.1 mol/kg steps below 1 mol/kg,
    0.5 mol/kg from 1 up (half up)."""
    step = LEVEL_FINE if m < LEVEL_SPLIT else LEVEL_COARSE
    return float(f"{math.floor(m / step + 0.5) * step:.1f}")


def figure_levels(lines_by_T: dict) -> dict:
    """{level: (symbol, dash)} over every panel's salinity lines, in level order; one rounded level
    keeps one symbol and one dash in every panel. Two lines of one panel on one level, a level of 0,
    or more levels than symbols are errors (a symbol is never reused)."""
    levels: set = set()
    for T, means in lines_by_T.items():
        mine = [level_of(m) for m in means]
        if len(set(mine)) != len(mine) or any(lv <= 0.0 for lv in mine):
            raise RuntimeError(f"T = {T:.2f} K: salinity lines {means} do not give distinct key levels {mine}")
        levels.update(mine)
    from pipeline import plot_style as ps
    if len(levels) > len(ps.MARKERS):
        raise RuntimeError(f"{len(levels)} NaCl levels exceed the {len(ps.MARKERS)} symbols")
    return {lv: (ps.MARKERS[k], ps.LINE_DASHES[k % len(ps.LINE_DASHES)]) for k, lv in enumerate(sorted(levels))}


def draw_brine(fig_rows: list, gas: str, path: Path) -> None:
    """A log-log panel per isotherm: the pale NaCl band (0 to the fitted maximum), one model line per
    salinity group, the drawn points (symbol and dash = rounded NaCl level, colour = exact molality),
    the panel's AAD; the NaCl key and colour bar once at the bottom. Figures 6-8 in large print."""
    import contextlib

    from matplotlib.cm import ScalarMappable
    from matplotlib.legend_handler import HandlerTuple

    from pipeline import figure_layout as fl
    from pipeline import plot_style as ps
    plt = ps.setup()
    temps = sorted({r[4] for r in fig_rows if r[0] == "band"})
    if not temps:
        return
    m_max = max(r[7] for r in fig_rows if r[0] == "band")
    P_max = max(r[6] for r in fig_rows if r[0] == "band")
    cmap, mnorm = ps.molality_colours(m_max)
    panels = {}
    for T in temps:
        drawn = [r for r in fig_rows if r[0] == "point" and r[4] == T and r[16] is not None]
        groups, group_of = merged_groups([Point(r[15], "", "", r[5], r[6], r[7], r[16]) for r in drawn])
        panels[T] = (drawn, groups, group_of)
    style = figure_levels({T: [m for _i, m, _n in panels[T][1]] for T in temps})
    large = gas in LARGE_BRINE
    with ps.large_print() if large else contextlib.nullcontext():
        margins = dict(left_in=LARGE_LEFT_IN, gap_in=LARGE_GAP_IN, right_in=LARGE_RIGHT_IN,
                       vgap_in=LARGE_VGAP_IN) if large else {}
        fig, axes = fl.grid(plt, math.ceil(len(temps) / 2), min(2, len(temps)), BRINE_ASPECT, **margins)
        for ax in axes.flat[len(temps):]:
            ax.set_visible(False)
        for ax, T in zip(axes.flat, temps):
            mine = [r for r in fig_rows if r[4] == T]
            drawn, groups, group_of = panels[T]
            levels = sorted({r[7] for r in mine if r[0] == "band"})
            band = [[r for r in mine if r[0] == "band" and r[7] == m] for m in levels]
            for lo, hi, m_lo, m_hi in zip(band, band[1:], levels, levels[1:]):
                mask = [a[10] is not None and b[10] is not None for a, b in zip(lo, hi)]
                ax.fill_between([a[6] for a in lo], [a[10] if ok else float("nan") for a, ok in zip(lo, mask)],
                                [b[10] if ok else float("nan") for b, ok in zip(hi, mask)], where=mask,
                                color=cmap(mnorm(0.5 * (m_lo + m_hi))), alpha=ps.BAND_ALPHA, lw=0, zorder=1)
            for _i, m, _n in groups:
                c = [r for r in mine if r[0] == "line" and r[7] == m]
                ps.segments(ax, [r[6] for r in c], [r[10] for r in c], color=cmap(mnorm(m)), lw=ps.LINE_WIDTH,
                            ls=style[level_of(m)][1], zorder=3)
            mean_of = {i: m for i, m, _n in groups}
            for r in drawn:
                ax.plot([r[6]], [r[16]], ls="none", marker=style[level_of(mean_of[group_of[r[15]]])][0], mfc="none",
                        mec=cmap(mnorm(r[7])), ms=ps.MARKER_SIZE, mew=ps.MARKER_EDGE, zorder=4)
            ax.text(0.97, 0.04, f"AARD = {sum(abs(r[12]) for r in drawn) / len(drawn):.1f} %",
                    transform=ax.transAxes, ha="right", va="bottom", color=ps.MUTED)
            p_lo = min(r[6] for r in drawn)
            values = [r[10] for b in band for r in b if r[6] >= p_lo] + [r[16] for r in drawn if r[6] >= p_lo]
            ps.set_log_limits(ax, (p_lo, P_max), values)
            ax.set_title(f"$T$ = {T:.2f} K", loc="left")
            ax.set_xlabel(ps.P_LABEL)
            ax.set_ylabel(ps.m_label(gas))
        for ax, T in zip(axes.flat, temps):
            names = sorted({article_point_metadata()[("brine", gas, r[15])]["source_label"]
                            for r in panels[T][0]})
            blank = [plt.Line2D([], [], ls="none", marker="none") for _ in names]
            fl.inside_key((ax,), blank, printed_names(names))
        if large:
            fl.share_labels(axes, ps.P_LABEL, ps.m_label(gas))
        pairs = [(plt.Line2D([], [], ls="none", marker=style[lv][0], mfc="none", mec=cmap(mnorm(lv)),
                             ms=ps.MARKER_SIZE, mew=ps.MARKER_EDGE),
                  plt.Line2D([], [], color=cmap(mnorm(lv)), lw=ps.LINE_WIDTH, ls=style[lv][1])) for lv in sorted(style)]
        renderer = fig.canvas.get_renderer()
        shown = [a for a in fig.axes if a.get_visible()]
        span = (max(a.get_position().x1 for a in shown) - min(a.get_position().x0 for a in shown)) * fig.bbox.width
        for ncols in range(min(len(pairs), BRINE_KEY_COLS), 0, -1):     # as many columns as fit the panel span
            keys = fl.bottom_key(fig, [(pairs, [f"{lv:g}" for lv in sorted(style)], ncols,
                                        "open symbols = experimental data; lines = model; "
                                        "$m_{\\mathrm{NaCl}}$ / (mol kg$^{-1}$), rounded")],
                                 handler_map={tuple: HandlerTuple(ndivide=None, pad=0.8)}, handlelength=3.0)
            if keys[-1].get_window_extent(renderer).width <= span + 1.0:
                break
            for k in keys:
                k.remove()
        fl.bottom_colorbar(fig, keys[-1], ScalarMappable(norm=mnorm, cmap=cmap), ps.M_NACL_LABEL)
        fl.save(fig, path)


# =============================================================================
# Figures S1, S2, S4, S5, S7-S10: phase pair with the NaCl band
# =============================================================================

PAIR_HEADER = ["kind", "panel", "gas", "T_iso_K", "T_K", "P_MPa", "m_NaCl", "x_model", "x_measured", "y_w_model",
               "y_w_measured", "status", "source", "data_row", "model_at_panel_T", "plotted"]


def phase_pair(gas: str, data: dict, preds: dict) -> dict:
    name = PHASE_PAIR[gas]
    fit = points(data["freshwater"], gas)
    fbox, bbox = Box(fit, False), Box(points(data["brine"], gas), True)
    isotherms, _counts = ranked_isotherms(fbox, fit, N_ISOTHERMS)
    if gas in EXTRA_ISOTHERM and EXTRA_ISOTHERM[gas] not in isotherms:
        isotherms = sorted(isotherms + [EXTRA_ISOTHERM[gas]])
    yws = points(data["water_content"], gas, measured="y_water")
    yw_in = inbox(fbox, yws)
    levels = [bbox.m[1] * i / N_BAND for i in range(N_BAND)] + [bbox.m[1]]
    wholes = [float(k) for k in range(1, int(math.floor(bbox.m[1] + 1e-9)) + 1)]
    rows, notes = [], [[name, "isotherms (K)", gas, "|".join(f"{T:.2f}" for T in isotherms)]]
    inside = {T: [bbox.curve_inside(T, P, 0.0) for P in fbox.log_pressures()] for T in isotherms}
    for T in isotherms:
        grid = fbox.log_pressures()
        extra, _found = sm.phase_switches(gas, T, grid, STEP_REL_TOL, _CDIR[0])
        for P in sorted(grid + extra):
            x, y = model_x(gas, T, P), model_yw(gas, T, P)
            rows.append(["line", "both", gas, T, T, P, 0.0, x, None, y, None,
                         "ok" if x is not None and y is not None else "refused", "", None, None, None])
        for kind, ms in (("band", levels), ("contour", wholes)):
            for m in ms:
                for P in fbox.log_pressures():
                    x = model_x(gas, T, P, m)
                    status = "refused" if x is None else ("ok" if bbox.curve_inside(T, P, m) else
                                                          "extrapolated_outside_salt_range")
                    rows.append([kind, "liquid", gas, T, T, P, m, x, None, None, None, status, "", None, None, None])
        x_at = assigned(fbox, fit, T)
        x_shown, _k = panel_sources(gas, x_at)
        y_shown, _k2 = panel_sources(gas, [p for p, t in yw_in if t == T])
        for p in x_shown:
            own, at_T = model_x(gas, p.T_K, p.P_MPa), model_x(gas, T, p.P_MPa)
            v = placed(p.x_obs, own, at_T)
            rows.append(["point", "liquid", gas, T, p.T_K, p.P_MPa, 0.0, own, p.x_obs, None, None,
                         "drawn" if v is not None else "model_refused", p.source, p.row, at_T, v])
        for p in y_shown:
            own, at_T = model_yw(gas, p.T_K, p.P_MPa, "vapour"), model_yw(gas, T, p.P_MPa)
            v = placed(p.value, own, at_T)
            rows.append(["point", "gas", gas, T, p.T_K, p.P_MPa, 0.0, None, None, own, p.value,
                         "drawn" if v is not None else "model_refused", p.source, p.row, at_T, v])
    return {"header": PAIR_HEADER, "rows": rows, "notes": notes, "inside": inside, "salt_box": (bbox.T, bbox.P)}


def draw_phase_pair(fig_rows: list, gas: str, inside_of: dict, salt_box: tuple, names: dict, path: Path) -> None:
    """A row per isotherm, log-log: left the dissolved gas with the NaCl band (pale inside the
    salt-fitted range; lighter and hatched where the model is extrapolated outside it) and thin
    lines at whole molalities, right the water content; the fresh-water model in black; filled
    symbols, shape and colour = source (keyed inside the panels); the line key and the NaCl colour
    bar once at the bottom."""
    from matplotlib.cm import ScalarMappable
    from matplotlib.patches import Patch

    from pipeline import figure_layout as fl
    from pipeline import plot_style as ps
    plt = ps.setup()
    temps = sorted({r[3] for r in fig_rows if r[0] == "line"})
    fig, axes = fl.grid(plt, len(temps), 2, PAIR_ASPECT)
    m_max = max(r[6] for r in fig_rows if r[0] == "band")
    cmap, mnorm = ps.molality_colours(m_max)
    shown = [r for r in fig_rows if r[0] == "point" and r[11] in SHOWN]
    tally: dict = {}
    for r in shown:
        tally[names[(r[1], r[13])]] = tally.get(names[(r[1], r[13])], 0) + 1
    style, entries = fl.figure_symbols([(None, tally)], coloured=True)
    any_outside = any(not ok for mask in inside_of.values() for ok in mask)

    def fill(ax, lo, hi, sel, **kwargs):
        mask = [ok and a[7] is not None and b[7] is not None for a, b, ok in zip(lo, hi, sel)]
        if any(mask):
            ax.fill_between([a[5] for a in lo], [a[7] if ok else float("nan") for a, ok in zip(lo, mask)],
                            [b[7] if ok else float("nan") for b, ok in zip(hi, mask)], where=mask, lw=0, zorder=1,
                            **kwargs)

    for (ax_x, ax_y), T in zip(axes, temps):
        mine = [r for r in fig_rows if r[3] == T]
        inside = inside_of[T]
        ext = [not inside[i] or (i > 0 and not inside[i - 1]) or (i + 1 < len(inside) and not inside[i + 1])
               for i in range(len(inside))]          # the boundary neighbours join both fills: no gap
        levels = sorted({r[6] for r in mine if r[0] == "band"})
        band = [[r for r in mine if r[0] == "band" and r[6] == m] for m in levels]
        for lo, hi, m_lo, m_hi in zip(band, band[1:], levels, levels[1:]):
            fill(ax_x, lo, hi, inside, color=cmap(mnorm(0.5 * (m_lo + m_hi))), alpha=ps.BAND_ALPHA)
            fill(ax_x, lo, hi, ext, color=cmap(mnorm(0.5 * (m_lo + m_hi))), alpha=EXTRAP_ALPHA)
        fill(ax_x, band[0], band[-1], ext, facecolor="none", edgecolor=HATCH_COLOUR, hatch=EXTRAP_HATCH,
             hatch_linewidth=HATCH_LW)
        for m in sorted({r[6] for r in mine if r[0] == "contour"}):
            c = [r for r in mine if r[0] == "contour" and r[6] == m]
            for sel, alpha in ((inside, None), (ext, EXTRAP_LINE_ALPHA)):
                ps.segments(ax_x, [r[5] for r in c], [r[7] if ok else None for r, ok in zip(c, sel)],
                            color=cmap(mnorm(m)), lw=CONTOUR_LW, zorder=2, alpha=alpha)
        line = [r for r in mine if r[0] == "line"]
        for ax, col in ((ax_x, 7), (ax_y, 9)):
            ps.segments(ax, [r[5] for r in line], [r[col] for r in line], color="black", lw=ps.LINE_WIDTH, zorder=3)
        values = {ax_x: [r[7] for r in line], ax_y: [r[9] for r in line]}
        for r in mine:
            if r[0] == "point" and r[15] is not None:
                ax = ax_x if r[1] == "liquid" else ax_y
                marker, colour = style[names[(r[1], r[13])]]
                ax.plot([r[5]], [r[15]], ls="none", marker=marker, mfc=colour, mec="0.15", mew=0.4,
                        ms=ps.MARKER_SIZE, zorder=4)
                values[ax].append(r[15])
        values[ax_x] += [r[7] for b in band for r in b]
        for ax in (ax_x, ax_y):
            vals = [v for v in values[ax] if v is not None and v > 0]
            ax.set_xscale("log")
            ax.set_yscale("log")
            ax.set_xlim(min(r[5] for r in line), max(r[5] for r in line))
            ax.set_ylim(min(vals) / 1.25, max(vals) * 1.25)
            ax.set_xlabel(ps.P_LABEL)
        ax_x.set_ylabel(ps.x_label(gas))
        ax_y.set_ylabel(ps.YW_LABEL)
        ax_x.set_title(f"{ps.GAS_TEXT[gas]}, aqueous phase, $T$ = {T:.2f} K", loc="left")
        ax_y.set_title(f"{ps.GAS_TEXT[gas]}, non-aqueous phase, $T$ = {T:.2f} K", loc="left")
    for (ax_x, ax_y), T in zip(axes, temps):
        for ax, other, phase in ((ax_x, ax_y, "liquid"), (ax_y, ax_x, "gas")):
            ids = {names[(r[1], r[13])] for r in shown if r[3] == T and r[1] == phase}
            hs, ts = fl.symbol_handles(plt, [e for e in entries if e[2] in ids], filled=True, ms=ps.KEY_MARKER_SIZE,
                                       mew=ps.KEY_MARKER_EDGE * 0.5)
            fl.inside_key((ax, other), hs, printed_names(ts))
    handles, texts = [plt.Line2D([], [], color="black", lw=ps.LINE_WIDTH)], ["model, fresh water"]
    if any_outside:
        (T_lo, T_hi), (P_lo, P_hi) = salt_box
        handles.append(Patch(facecolor=(0.5, 0.5, 0.5, EXTRAP_ALPHA * 2), edgecolor=HATCH_COLOUR, hatch=EXTRAP_HATCH,
                             lw=0, hatch_linewidth=HATCH_LW))
        texts.append(f"band outside the salt-fitted range ($T$ {T_lo:.2f}-{T_hi:.2f} K, $P$ {P_lo:.4g}-{P_hi:.4g} MPa)")
    keys = fl.bottom_key(fig, [(handles, texts, 1, "symbols = experimental data (shape and colour = source); "
                                                    "band = model with NaCl, colour bar")])
    fl.bottom_colorbar(fig, keys[-1], ScalarMappable(norm=mnorm, cmap=cmap), ps.M_NACL_LABEL)
    fl.save(fig, path)


# =============================================================================
# One figure per worker; the step entry
# =============================================================================

def key_names(data: dict) -> dict:
    """The key name of every calibration data point, by (panel side, data row): liquid (fresh water), gas
    (water content) and brine."""
    names = {}
    for side, key, measured in (("liquid", "freshwater", "m_gas_mol_per_kg"), ("gas", "water_content", "y_water"),
                                ("brine", "brine", "m_gas_mol_per_kg")):
        for gas in parameters.GASES:
            names.update({(side, p.row): p.label for p in points(data[key], gas, measured=measured)})
    return names


def build_figure(name: str, data: dict, preds: dict, coefficients_dir, out: Path) -> dict:
    """Build, write and draw one figure; returns its notes (worker-process entry)."""
    _CDIR[0] = coefficients_dir
    if name in BOTH_PHASES:
        res = both_phases(name, BOTH_PHASES[name], data, preds)
        draw = lambda path: draw_both_phases(res["rows"], BOTH_PHASES[name], key_names(data), path)
    elif name == "fig4":
        res = deviation(data, preds)
        draw = lambda path: draw_deviation(res["rows"], path)
    elif name == "fig5":
        res = salting_out(data, preds)
        draw = lambda path: draw_salting_out(res["rows"], res["placed"], key_names(data), path)
    elif name in BRINE_FIGURE.values():
        gas = next(g for g, f in BRINE_FIGURE.items() if f == name)
        res = brine(gas, data, preds)
        draw = lambda path: draw_brine(res["rows"], gas, path)
    else:
        gas = next(g for g, f in PHASE_PAIR.items() if f == name)
        res = phase_pair(gas, data, preds)
        draw = lambda path: draw_phase_pair(res["rows"], gas, res["inside"], res["salt_box"], key_names(data), path)
    stem = PRINTED_NAMES.get(name, name)
    shared.write_table(out / f"{stem}.csv", res["header"], res["rows"])
    draw(out / f"{stem}.png")
    return {"name": name, "rows": len(res["rows"]), "notes": res["notes"]}


FIGURES = (["fig2", "fig3", "fig4", "fig5"] + list(BRINE_FIGURE.values()) + list(PHASE_PAIR.values()))
PRINTED_NAMES = dict(zip(
    ['figS1','figS2','figS3','figS4','figS5','figS6','figS7','figS8','figS9','figS10'],
    ['figS7.1','figS8.1','figS8.2','figS9.1','figS10.1','figS10.2','figS11.1','figS12.1','figS13.1','figS14.1']))


def run(ctx: dict, out: Path) -> list:
    """Step 06 entry: every figure, in parallel; writes figure_notes.csv beside the tables."""
    data = {k: ctx["data"][k] for k in ("freshwater", "brine", "water_content")}
    preds = {}
    for key, medium in (("freshwater", "fresh water"), ("brine", "NaCl brine")):
        for gas in parameters.GASES:
            rows = [i + 1 for i, r in enumerate(data[key]) if r["gas"] == gas and r["use"] == "fit"]
            for row, p in zip(rows, ctx["calibration"][gas][medium], strict=True):
                preds[(key, row)] = p["m_this_work"]
    out.mkdir(parents=True, exist_ok=True)
    tasks = [(name, data, preds, ctx["coefficients_dir"], out) for name in FIGURES]
    results = shared.run_tasks(build_figure, tasks, ctx.get("workers", 1))
    notes = [n for r in results for n in r["notes"]]
    notes = [[PRINTED_NAMES.get(n[0], n[0]), *n[1:]] for n in notes]
    shared.write_table(out.parent / "tables" / "figure_notes.csv", ["Figure", "Quantity", "Gas or panel", "Value"],
                       notes)
    print(f"Figures written: {len(results)} ({sum(r['rows'] for r in results)} data rows)")
    return results
