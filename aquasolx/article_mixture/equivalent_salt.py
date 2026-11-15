"""Weisenberger-Schumpe bicarbonate-equivalent NaCl conversion for the article cases."""
import math
from . import brine as bs
R = 8.314462618
LN10 = math.log(10.0)
# log10 scale, m3/kmol (= L/mol). JPL 15-10 Table 5-5 (p.5-61) for all but HCO3 (see HCO3 note).
H_ION = {"Na": 0.1143, "K": 0.0922, "Ca": 0.1762, "Mg": 0.1694, "Cl": 0.0318, "CO3": 0.1423, "SO4": 0.1117}
HCO3 = {"ws": 0.0967, "jpl": 0.0549}      # Engel 1996 Table 1 (ln 0.2227) vs JPL Table 5-5 (0.0549)
# JPL Table 5-4 (p.5-53): 100*hG0 (m3/kmol), 1000*hT (m3/kmol/K); hG = hG0 + hT (T - 298.15)
H_GAS = {"ch4": (0.22, -0.524), "c2h6": (1.20, -0.601), "c3h8": (2.40, -0.702), "nc4h10": (2.97, -0.726),
         "n2": (-0.10, -0.605), "co2": (-1.72, -0.338)}
WS_TMAX = 363.15


def hG(g, T):
    a, b = H_GAS[g]
    return a / 100.0 + b / 1000.0 * (T - 298.15)


def hG_mix(comp, T):
    w = {g: v for g, v in comp.items() if g in H_GAS and v}
    t = sum(w.values())
    return sum(hG(g, T) * v for g, v in w.items()) / t


def m_equiv(ions, comp, T, hco3="ws", h_ion=None, h_gas=None):
    """NaCl molality with the same log salting-out factor: sum (h_i + hG) m_i = (h_Na + h_Cl + 2 hG) m_eq."""
    h = dict(H_ION); h["HCO3"] = HCO3[hco3]
    if h_ion:
        h.update(h_ion)
    g = hG_mix(comp, T) if h_gas is None else h_gas
    num = sum((h[i] + g) * m for i, m in ions.items() if m)
    return num / (h["Na"] + h["Cl"] + 2 * g)


GAS_NAMES = {"Na+": "Na", "K+": "K", "Ca2+": "Ca", "Mg2+": "Mg", "Cl-": "Cl", "HCO3-": "HCO3", "SO4^2-": "SO4", "CO3^2-": "CO3"}
TANG_RHO = {"1": 1.041, "2": 1.004, "3": 1.020, "4": 1.056, "5": 1.033}   # Table 1, g/cm3 at 293 K
MW_NAHCO3 = 84.007


def gao_ions(r):
    return {"Na": r["m_salt"], "HCO3": r["m_salt"]}


def tang_ions(r):
    sc = dict((n, (i, mn)) for n, i, rule, mn in bs.tang_scen(r))
    pw = 1.0 / (1.0 - r["tds_mgkg"] / 1e6)
    mol = {GAS_NAMES[k]: (v or 0.0) / 1000.0 / bs.MWI[k] * pw for k, v in r["mg"].items()}
    return mol


