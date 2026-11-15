"""Figure 9: the article's six mixture examples from regenerated A-9 rows.

The Dhima CH4 + n-butane panel uses the reservoir subset T >= 323 K and
P >= 10 MPa, consistently with Table 8. Reproduce the calculation rows first,
then run this module to write fig9.png (600 dpi) and fig9.pdf (vector).
"""
from __future__ import annotations

import csv
import json
from decimal import Decimal
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
INSTRUMENT = REPO / "output/article_mixture"
OUTPUT = REPO / "output/figures"
NAME = "fig9"
FRESH_SOURCES = {
    "dhima_c2": "dhima1998_ch4c2h6",
    "dhima_c4": "dhima1998_ch4c4_",
    "dhima_co2": "dhima1999_ch4co2",
    "hayashi": "hayashi2014",
}
PANEL_IDS = (*FRESH_SOURCES, "gao", "hp")


def read_rows(relative: str) -> list[dict]:
    with (INSTRUMENT / relative).open(encoding="utf-8", newline="") as stream:
        next(stream)  # instrument provenance comment
        return list(csv.DictReader(stream))


def reliable(row: dict, prefix: str) -> bool:
    """Exact fresh-water row filter of the old combined figure (before reservoir cut)."""
    if not (row["source_id"].startswith(prefix) and row["analyte"] == "ch4"
            and row["status"] == "scored" and row["extrapolated"] == "False"
            and row["fwr_in_scope"] == "True" and not row["bank_printed_defect"]
            and row["m_nacl"] == "0"):
        return False
    if len(Decimal(row["observed_value"]).normalize().as_tuple().digits) < 3:
        return False
    return min(json.loads(row["comp_values"]).values()) > 0


def load_panel_rows() -> dict[str, list[dict]]:
    """The plotted A-9 rows, with a common mole-fraction/MPa/K representation.

    Gao uses S_orig, R0_replenished, total gas (including extrapolated rows).
    Hassanpouryouzband uses scored CO2, a_salt_free, 283.15 K. Both are the
    original combined figure's selections; no new systems are introduced.
    """
    mixture = read_rows("R2.2/MIXTURE-ROWS.csv")
    panels = {}
    for key, prefix in FRESH_SOURCES.items():
        selected = [r for r in mixture if reliable(r, prefix)]
        if key == "dhima_c4":
            selected = [r for r in selected if float(r["T_K"]) >= 323
                        and float(r["P_MPa"]) >= 10]
        panels[key] = [dict(P=float(r["P_MPa"]), T=float(r["T_K"]),
                            xo=float(r["observed_value"]), xc=float(r["calc"]),
                            y=json.loads(r["comp_values"])["ch4"], out=False)
                       for r in selected]
    feed = read_rows("R2.2-brine-full4/FEED-ROWS.csv")
    panels["gao"] = [dict(P=float(r["P_MPa"]), T=float(r["T_K"]),
                          xo=float(r["observed"]), xc=float(r["calc"]),
                          out="extrapolated" in r["flags"])
                     for r in feed if r["source"].startswith("Gao1997")
                     and r["scenario"] == "S_orig" and r["mode"] == "R0_replenished"
                     and r["analyte"] == "total"]
    brine = read_rows("R2.2-brine/BRINE-ROWS.csv")
    panels["hp"] = [dict(P=float(r["P_MPa"]), T=float(r["T_K"]),
                         xo=float(r["observed"]), xc=float(r["calc"]), salt=r["salt"],
                         out="extrapolated" in r["flags"])
                    for r in brine if r["source"].startswith("HP2019-S")
                    and r["scenario"] == "a_salt_free" and r["analyte"] == "co2"
                    and r["status"] == "scored" and abs(float(r["T_K"]) - 283.15) < 0.01]
    for key, rows in panels.items():
        if not rows:
            raise ValueError(f"Figure 9: no A-9 rows for {key}; stop this panel")
    return panels


def aard(rows: list[dict]) -> float:
    """AARD (%) recomputed from measured and calculated values, not stored deviations."""
    return sum(abs(100 * (r["xc"] - r["xo"]) / r["xo"]) for r in rows) / len(rows)


def clusters(rows: list[dict], gap: float) -> list[list[dict]]:
    """Old figure's near-constant gas-composition groups, retaining each row's prediction."""
    groups = []
    for row in sorted(rows, key=lambda r: r["y"]):
        if not groups or row["y"] - groups[-1][-1]["y"] > gap:
            groups.append([])
        groups[-1].append(row)
    return groups


def main() -> None:
    from pipeline import article_style as cc
    from matplotlib.lines import Line2D

    plt = cc.setup(__doc__)
    panels = load_panel_rows()
    # Fail rather than silently changing the caption/layout if a frozen source changes.
    for key, rows in panels.items():
        if key != "dhima_c4" and aard(rows) > 10:
            raise ValueError(f"Figure 9: {key} A-9 AARD {aard(rows):.6f}% exceeds 10%; drop and review caption")
    titles = [
        "CH$_4$ + C$_2$H$_6$, fresh water\nDhima et al. (1998), $T$ = 344.15 K",
        "CH$_4$ + n-C$_4$H$_{10}$, fresh water\nDhima et al. (1998), $T$ = 344.15 K",
        "CH$_4$ + CO$_2$, fresh water\nDhima et al. (1999), $T$ = 344.15 K",
        "CH$_4$ + CO$_2$, fresh water\nHayashi (2014), $T$ = 333.0 to 333.3 K",
        "natural gas in 5 mass % NaHCO$_3$ brine\nGao et al. (1997)",
        "CO$_2$ in NaCl brine, $T$ = 283.15 K\nHassanpouryouzband et al. (2019)",
    ]
    fig, axes = plt.subplots(3, 2, figsize=(cc.FULL_MM * cc.MM, 197 * cc.MM))
    fig.subplots_adjust(left=17 / 175, right=1 - 3 / 175, bottom=22 / 197,
                        top=1 - 11 / 197, wspace=0.32, hspace=0.64)
    colors = cc.SYMBOL_COLOURS

    def draw_group(ax, rows, color, marker):
        rows = sorted(rows, key=lambda r: r["P"])
        px = [r["P"] for r in rows]
        ax.plot(px, [r["xc"] * 1e3 for r in rows], color=color, lw=cc.LW,
                marker="_" if len(rows) == 1 else None, zorder=2)
        for row in rows:
            ax.plot(row["P"], row["xo"] * 1e3, "^" if row["out"] else marker,
                    mfc="none", mec=color, ms=cc.MS, mew=cc.MEW, zorder=3)

    for ax, key, title in zip(axes.flat, PANEL_IDS, titles):
        rows = panels[key]
        handles = []
        if key in FRESH_SOURCES:
            gap = {"dhima_c2": 0.02, "dhima_c4": 0.02, "dhima_co2": 0.05, "hayashi": 0.065}[key]
            groups = sorted(clusters(rows, gap), key=lambda g: -sum(r["y"] for r in g) / len(g))
            marker = {"dhima_c2": "o", "dhima_c4": "^", "dhima_co2": "s", "hayashi": "v"}[key]
            for color, group in zip(colors, groups):
                draw_group(ax, group, color, marker)
                mean_y = sum(r["y"] for r in group) / len(group)
                handles.append(Line2D([], [], color=color, marker=marker, mfc="none",
                                      ms=cc.KEY_MS, mew=cc.KEY_MEW,
                                      label=rf"$y_{{\mathrm{{CH_4}}}}$ = {mean_y:.2f}"))
        elif key == "gao":
            for color, temp in zip(colors, sorted({r["T"] for r in rows})):
                draw_group(ax, [r for r in rows if r["T"] == temp], color, "o")
                handles.append(Line2D([], [], color=color, label=rf"$T$ = {temp:.2f} K"))
        else:
            for color, salt in zip(colors, sorted({r["salt"] for r in rows}, key=lambda s: float(s.split()[0]))):
                group = sorted([r for r in rows if r["salt"] == salt], key=lambda r: r["P"])
                px, ob = [r["P"] for r in group], [r["xo"] * 1e3 for r in group]
                ax.plot(px, [r["xc"] * 1e3 for r in group], color=color, lw=cc.LW)
                # Old figure's representative relative bar (printed expanded uncertainties 11.5-13%).
                ax.errorbar(px, ob, yerr=[0.12 * v for v in ob], fmt="o", mfc="none",
                            mec=color, ecolor=color, ms=cc.MS, mew=cc.MEW,
                            elinewidth=0.6, capsize=1.5, capthick=0.6, ls="none", zorder=3)
                handles.append(Line2D([], [], color=color, label=salt.replace(" wt%", " mass %")))
        ax.set_title(title, loc="left", fontsize=cc.PT, pad=4)
        ax.set_xlabel(r"$P$ / MPa")
        gas = "gas" if key == "gao" else "CO_2" if key == "hp" else "CH_4"
        ax.set_ylabel(rf"$x_{{\mathrm{{{gas}}}}} \times 10^{{3}}$")
        ax.set_xlim(0, max(r["P"] for r in rows) * 1.08)
        ax.set_ylim(0, max(max(r["xc"], r["xo"] * (1.12 if key == "hp" else 1)) for r in rows) * 1.45e3)
        ax.grid(False)
        ax.legend(handles=handles, loc="upper left", frameon=False, fontsize=cc.KEY_PT,
                  handletextpad=0.3, labelspacing=0.25, borderaxespad=0.2)
    fig.text(17 / 175, 0.035, "open symbols: data; lines: model at measured gas composition", fontsize=cc.KEY_PT)
    fig.text(17 / 175, 0.016, r"Gao: triangles outside fitted range; Hassanpouryouzband: $\pm$12 % bars",
             fontsize=cc.KEY_PT)
    fig.canvas.draw()
    OUTPUT.mkdir(parents=True, exist_ok=True)
    with (OUTPUT / f'{NAME}.csv').open('w',encoding='utf-8',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=['panel','P','T','xo','xc','y','salt','out'])
        writer.writeheader()
        writer.writerows(dict(panel=key,**row) for key,rows in panels.items() for row in rows)
    png = cc.save(fig, OUTPUT / NAME)
    plt.close(fig)
    for key, rows in panels.items():
        print(f"{key}: A-9 AARD = {aard(rows):.12f}%; n = {len(rows)}")
    print("wrote", png.as_posix())
    print("wrote", png.with_suffix(".pdf").as_posix())


if __name__ == "__main__":
    main()
