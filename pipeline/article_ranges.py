"""The second lines of R1 Tables 4 and 6, on each model's stated range.

Where no validity range is stated, use its fitted-data range. Bounds are
closed, without rounding or tolerance. Multiple rectangles form a union.
The Burgoyne-Nielsen CO2/H2S screen omits points within 10% of pure-gas
saturation pressure, as in the article comparison.
"""
import json
from decimal import Decimal
from functools import lru_cache
from pipeline import shared


@lru_cache(maxsize=1)
def ranges():
    return json.loads((shared.REPO_DIR / "data/article_comparison_ranges.json").read_text(encoding="utf-8"))


@lru_cache(maxsize=None)
def saturation(gas, T):
    from CoolProp.CoolProp import PropsSI
    if T >= PropsSI("Tcrit", gas) or T < PropsSI("Ttriple", gas):
        return None
    return PropsSI("P", "T", T, "Q", 0, gas)


def inside(cell, point):
    T, P, m = (Decimal(repr(float(point[k]))) for k in ("T_K", "P_MPa", "m_NaCl"))
    P *= 1000000
    if not any(all(Decimal(lo) <= value <= Decimal(hi)
                   for key, value in (("t", T), ("p", P), ("m", m))
                   for lo, hi in [rect[key]]) for rect in cell["rects"]):
        return False
    if cell["medium"] == "NaCl brine" and m <= 0:
        return False
    if "BN_VLLE" in cell["rules"]:
        ps = saturation(cell["gas"], float(T))
        if ps is not None and abs(float(P) - ps) / ps <= 0.10:
            return False
    return True


def scores(gas, medium, model, points):
    cell = next((r for r in ranges() if (r["gas"], r["medium"], r["model"]) == (gas, medium, model)), None)
    if cell is None:
        return ["", None, None, None, None]
    selected = [p for p in points if inside(cell, p)]
    successful = [p for p in selected if p["dev_pct"].get(model) is not None]
    mean_abs = lambda key: (sum(abs(key(p)) for p in successful) / len(successful) if successful else None)
    return [cell["limit_class"], len(selected), len(successful),
            mean_abs(lambda p: p["dev_pct"][model]), mean_abs(lambda p: p["dev_this_work_pct"])]
