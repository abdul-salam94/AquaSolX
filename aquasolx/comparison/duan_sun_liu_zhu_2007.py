"""
Duan, Sun, Liu and Zhu (2007): H2S solubility in water and NaCl brine
=====================================================================

Paper: Z. Duan, R. Sun, R. Liu and C. Zhu, "Accurate Thermodynamic Model for
the Calculation of H2S Solubility in Pure Water and Brines", Energy & Fuels 21
(2007) 2056-2065, DOI 10.1021/ef070040p.

Two models:
    duan_sun_liu_zhu_2007_h2s     x_gas: the H2S molality of Eq. (6), reported
                                  as the salt-free mole fraction;
    duan_sun_liu_zhu_2007_h2s_ks  k_s = 2 lambda_H2S-Na + m zeta_H2S-Na-Cl
                                  (natural log, molality).

Equations (T in K, P total pressure in bar):
    y_H2S = (P - P_H2O) / P                                                   (Eq. 4)
    ln m_H2S = ln(y_H2S phi_H2S P) - mu/RT - 2 lambda m - zeta m^2            (Eq. 6)
    Par(T, P) = c1 + c2 T + c3/T + c4 T^2 + c5/(680 - T) + c6 P
                + c7 P/(680 - T) + c8 P^2/T                                   (Eq. 7, Table 2)
    phi_H2S: the Duan, Moller and Weare (1996) pure-H2S equation of state
    (Appendix A, Table A1), T_c = 373.6 K, P_c = 90.08 bar.

P_H2O is the vapour pressure of the NaCl solution from Shibue (2003), the
paper's own source; it reproduces the printed brine tables. The paper does not
say which root is used where the equation of state has more than one; the root
of lowest Gibbs energy (lowest ln phi) is taken. Where P <= P_H2O the paper
prints .0000 and the model returns no value.

Stated validity: 273-500 K, 0-200 bar, 0-6 mol/kg NaCl.
"""

from __future__ import annotations

import math
from types import MappingProxyType
from typing import Optional

from .. import water_properties as wp
from . import duan_moller_weare_eos as dmw
from .interface import Box, ComparisonModel, x_from_molality


# =============================================================================
# Printed coefficients
# =============================================================================

# Table 2 (printed p. 2058); blank cells are "" (zero).
TABLE_2_PRINTED = MappingProxyType({
    "mu": MappingProxyType({"c1": "42.564957", "c2": "-8.6260377E-2", "c3": "-6084.3775", "c4": "6.8714437E-5",
                            "c5": "-102.76849", "c6": "8.4482895E-4", "c7": "-1.0590768", "c8": "3.5665902E-3"}),
    "lambda_Na": MappingProxyType({"c1": "8.5004999E-2", "c2": "3.5330378E-5", "c3": "-1.5882605", "c4": "",
                                   "c5": "", "c6": "1.1894926E-5", "c7": "", "c8": ""}),
    "zeta_NaCl": MappingProxyType({"c1": "-1.0832589E-2", "c2": "", "c3": "", "c4": "", "c5": "", "c6": "",
                                   "c7": "", "c8": ""}),
})

# Table A1 (printed p. 2064).
TABLE_A1_PRINTED = MappingProxyType({
    "a1": "5.2386075E-2", "a2": "-2.7463906E-1", "a3": "-9.6760173E-2", "a4": "1.3618104E-2",
    "a5": "-8.8681753E-2", "a6": "4.1176908E-2", "a7": "3.6354018E-4", "a8": "2.2719194E-3",
    "a9": "-7.6962514E-4", "a10": "-2.1948579E-5", "a11": "-1.1707631E-4", "a12": "4.0756926E-5",
    "a13": "5.7582260E-2", "a14": "1.00", "a15": "0.06",
})


def _coeffs(column) -> tuple:
    return tuple(float(column[f"c{i}"] or 0.0) for i in range(1, 9))


MU_COEFFS = _coeffs(TABLE_2_PRINTED["mu"])
LAMBDA_COEFFS = _coeffs(TABLE_2_PRINTED["lambda_Na"])
ZETA_COEFFS = _coeffs(TABLE_2_PRINTED["zeta_NaCl"])
A_COEFFS = tuple(float(TABLE_A1_PRINTED[f"a{i}"]) for i in range(1, 16))

H2S_TC_K = 373.6
H2S_PC_BAR = 90.08

BOX = Box(T_min_K=273.15, T_max_K=500.0, P_min_Pa=0.0, P_max_Pa=200.0e5, m_min=0.0, m_max=6.0)


# =============================================================================
# Par(T, P)
# =============================================================================

def par(coeffs: tuple, T_K: float, P_bar: float) -> float:
    """Eq. (7); T in K, P total pressure in bar."""
    c1, c2, c3, c4, c5, c6, c7, c8 = coeffs
    d = 680.0 - T_K
    return (c1 + c2 * T_K + c3 / T_K + c4 * T_K**2 + c5 / d
            + c6 * P_bar + c7 * P_bar / d + c8 * P_bar**2 / T_K)


def mu0_over_RT(T_K: float, P_bar: float) -> float:
    """mu/RT of dissolved H2S."""
    return par(MU_COEFFS, T_K, P_bar)


def lambda_h2s_na(T_K: float, P_bar: float) -> float:
    """lambda_H2S-Na."""
    return par(LAMBDA_COEFFS, T_K, P_bar)


def zeta_h2s_nacl(T_K: float, P_bar: float) -> float:
    """zeta_H2S-Na-Cl."""
    return par(ZETA_COEFFS, T_K, P_bar)


# =============================================================================
# Pure-H2S fugacity coefficient
# =============================================================================

def eos_roots(T_K: float, P_bar: float) -> list[float]:
    """Every positive reduced-volume root at (T, P), smallest first (logarithmic scan + bisection)."""
    tr = T_K / H2S_TC_K
    pr = P_bar / H2S_PC_BAR
    if pr <= 0.0:
        raise ValueError("EOS pressure must be positive")

    def residual(vr: float) -> float:
        return tr * dmw.z(A_COEFFS, vr, tr) / vr - pr

    ideal = tr / pr
    lo, hi = 0.05, max(ideal * 100.0, 10.0)
    n = 2000
    roots: list[float] = []
    v_prev = lo
    f_prev = residual(v_prev)
    for i in range(1, n + 1):
        v = lo * (hi / lo) ** (i / n)
        f = residual(v)
        if math.isfinite(f_prev) and math.isfinite(f) and (f_prev < 0.0) != (f < 0.0):
            roots.append(dmw.bisect(residual, v_prev, v, f_prev))
        v_prev, f_prev = v, f
    return roots


def fugacity_coefficient_h2s(T_K: float, P_bar: float) -> tuple[float, dict]:
    """Pure-H2S fugacity coefficient on the lowest-Gibbs-energy root.

    Raises:
        ValueError: no root with positive Z.
    """
    tr = T_K / H2S_TC_K
    candidates = []
    for vr in eos_roots(T_K, P_bar):
        z = dmw.z(A_COEFFS, vr, tr)
        if z > 0.0 and math.isfinite(z):
            candidates.append((dmw.ln_phi(A_COEFFS, vr, tr), vr, z))
    if not candidates:
        raise ValueError("Eq. (A1) has no positive-Z root")
    ln_phi, vr, z = min(candidates)
    return math.exp(ln_phi), {"Vr": vr, "Z_H2S": z, "ln_phi_H2S": ln_phi, "eos_root_count": float(len(candidates))}


# =============================================================================
# H2S molality
# =============================================================================

def molality_h2s(T_K: float, P_bar: float, m_NaCl: float) -> tuple[Optional[float], dict]:
    """Dissolved H2S molality from Eqs. (4), (6) and (7).

    Returns:
        (m_H2S in mol/kg water, diagnostics), or (None, {"note": ...}) where
        P <= P_H2O.
    """
    if P_bar <= 0.0:
        return None, {"note": "total pressure must be positive"}
    p_h2o = wp.p_sat_brine_shibue_bar(T_K, m_NaCl)
    y = (P_bar - p_h2o) / P_bar
    if y <= 0.0:
        return None, {"note": "total pressure is not above the Eq. (4) water vapour pressure (paper prints .0000)",
                      "P_H2O_bar": p_h2o}
    phi, diag = fugacity_coefficient_h2s(T_K, P_bar)
    mu = mu0_over_RT(T_K, P_bar)
    lam = lambda_h2s_na(T_K, P_bar)
    zeta = zeta_h2s_nacl(T_K, P_bar)
    m_gas = y * phi * P_bar * math.exp(-mu - 2.0 * lam * m_NaCl - zeta * m_NaCl**2)
    diag.update({"m_gas": m_gas, "P_H2O_bar": p_h2o, "y_H2S": y, "phi_H2S": phi, "mu0_over_RT": mu,
                 "lambda_Na": lam, "zeta_NaCl": zeta, "P_bar": P_bar})
    return m_gas, diag


# =============================================================================
# Models
# =============================================================================

class DuanSunLiuZhu2007H2S(ComparisonModel):
    """Duan, Sun, Liu and Zhu (2007), H2S solubility (x_gas)."""

    name = "duan_sun_liu_zhu_2007_h2s"
    citation = "Duan, Sun, Liu & Zhu (2007), Energy & Fuels 21, 2056-2065, DOI 10.1021/ef070040p"
    quantity = "x_gas"
    gases = ("H2S",)
    boxes = BOX

    def _predict(self, gas, T_K, P_Pa, m_NaCl):
        m_gas, diag = molality_h2s(T_K, P_Pa * 1.0e-5, m_NaCl)
        if m_gas is None:
            return None, str(diag.get("note", "no finite molality")), {}
        return x_from_molality(m_gas), "Duan, Sun, Liu & Zhu (2007) Eqs. (4)-(7), Appendix A", diag


class DuanSunLiuZhu2007H2SKs(ComparisonModel):
    """Duan, Sun, Liu and Zhu (2007), effective Sechenov coefficient k_s = 2 lambda + m zeta."""

    name = "duan_sun_liu_zhu_2007_h2s_ks"
    citation = DuanSunLiuZhu2007H2S.citation + " -- effective k_s"
    quantity = "k_s"
    gases = ("H2S",)
    boxes = BOX

    def _predict(self, gas, T_K, P_Pa, m_NaCl):
        P_bar = P_Pa * 1.0e-5
        lam, zeta = lambda_h2s_na(T_K, P_bar), zeta_h2s_nacl(T_K, P_bar)
        return 2.0 * lam + m_NaCl * zeta, "Eq. (6) effective k_s; natural-log molality basis", {"lambda_Na": lam, "zeta_Na_Cl": zeta, "P_bar": P_bar}


MODELS = (DuanSunLiuZhu2007H2S(), DuanSunLiuZhu2007H2SKs())
