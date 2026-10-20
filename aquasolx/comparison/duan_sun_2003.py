"""
Duan and Sun (2003): CO2 solubility in water and NaCl brine
===========================================================

Paper: Z. Duan and R. Sun, Chemical Geology 193 (2003) 257-271,
DOI 10.1016/S0009-2541(02)00263-2.

Two models:
    duan_sun_2003     x_gas: the CO2 molality of Eq. (6), reported as the
                      salt-free mole fraction x = m / (m + 55.508);
    duan_sun_2003_ks  k_s: the effective Sechenov coefficient of the Pitzer
                      salt term, k_s = 2 lambda + m zeta (natural log, molality).

Equations (T in K, P total pressure in bar inside):
    y_CO2 = (P - P_H2O) / P                                        (Eq. 4)
    ln m_CO2 = ln(y_CO2 phi_CO2 P) - mu/RT - 2 lambda m - zeta m^2  (Eq. 6)
    Par(T, P) = c1 + c2 T + c3/T + c4 T^2 + c5/(630 - T) + c6 P + c7 P ln T
                + c8 P/T + c9 P/(630 - T) + c10 P^2/(630 - T)^2 + c11 T ln P  (Eq. 7)
    phi_CO2: the Duan, Moller and Weare (1992) pure-CO2 equation of state
    (Appendix A), T_c = 31.05 C, P_c = 73.825 bar (DMW 1992 Table 2).
    P_H2O: the paper's Appendix B water vapour-pressure correlation.

Volume root: below the CO2 critical temperature with more than one root, the
liquid (smallest) root is taken at or above the CO2 saturation pressure and
the vapour (largest) root below it; the saturation pressure used only for
this choice is the Span and Wagner (1996) value from CoolProp (the paper
prints no CO2 saturation correlation). Otherwise the root closest to the
ideal-gas volume is taken.

Stated validity: 273-533 K, 0-2000 bar, 0-4.3 mol/kg NaCl.
"""

from __future__ import annotations

import math
from types import MappingProxyType
from typing import Optional

from . import duan_moller_weare_eos as dmw
from .interface import LN10, Box, ComparisonModel, x_from_molality


# =============================================================================
# Printed coefficients
# =============================================================================

# Table 2 (printed p. 260): Par(T, P) coefficients c1..c11; blank cells are zero.
TABLE_2 = MappingProxyType({
    "mu0_rt": ("28.9447706", "-0.0354581768", "-4770.67077", "1.02782768e-5", "33.8126098",
               "9.04037140e-3", "-1.14934031e-3", "-0.307405726", "-0.0907301486", "9.32713393e-4", ""),
    "lambda_na": ("-0.411370585", "6.07632013e-4", "97.5347708", "", "", "", "",
                  "-0.0237622469", "0.0170656236", "", "1.41335834e-5"),
    "zeta_nacl": ("3.36389723e-4", "-1.98298980e-5", "", "", "", "", "",
                  "2.12220830e-3", "-5.24873303e-3", "", ""),
})

# Table A1 (printed p. 269): the pure-CO2 equation of state constants a1..a15.
TABLE_A1 = MappingProxyType({
    "a1": "8.99288497e-2", "a2": "-4.94783127e-1", "a3": "4.77922245e-2",
    "a4": "1.03808883e-2", "a5": "-2.82516861e-2", "a6": "9.49887563e-2",
    "a7": "5.20600880e-4", "a8": "-2.93540971e-4", "a9": "-1.77265112e-3",
    "a10": "-2.51101973e-5", "a11": "8.93353441e-5", "a12": "7.88998563e-5",
    "a13": "-1.66727022e-2", "a14": "1.39800000e+0", "a15": "2.96000000e-2",
})

# Table B1 (printed p. 270): water vapour-pressure correlation c1..c5.
TABLE_B1 = MappingProxyType({
    "c1": "-38.640844", "c2": "5.8948420", "c3": "59.876516", "c4": "26.654627", "c5": "10.637097",
})

MU0_COEFFS = tuple(float(v or 0.0) for v in TABLE_2["mu0_rt"])
LAMBDA_COEFFS = tuple(float(v or 0.0) for v in TABLE_2["lambda_na"])
ZETA_COEFFS = tuple(float(v or 0.0) for v in TABLE_2["zeta_nacl"])
A_COEFFS = tuple(float(TABLE_A1[f"a{i}"]) for i in range(1, 16))
B_COEFFS = tuple(float(TABLE_B1[f"c{i}"]) for i in range(1, 6))

# CO2 critical constants of the equation of state: Duan, Moller and Weare (1992), Table 2.
CO2_TC_K = 31.05 + 273.15
CO2_PC_BAR = 73.825
# Water critical constants of the Appendix B correlation.
WATER_TC_K = 647.29
WATER_PC_BAR = 220.85

BOX = Box(T_min_K=273.15, T_max_K=533.15, P_min_Pa=0.0, P_max_Pa=2000e5, m_min=0.0, m_max=4.3)


# =============================================================================
# Par(T, P) and water vapour pressure
# =============================================================================

def par(coeffs: tuple, T_K: float, P_bar: float) -> float:
    """Eq. (7), P in bar (total pressure).

    Raises:
        ValueError: P <= 0 while the ln P term is non-zero.
    """
    if P_bar <= 0.0 and coeffs[10] != 0.0:
        raise ValueError("Par(T,P) contains ln(P), so P must be positive")
    log_p_term = coeffs[10] * T_K * math.log(P_bar) if coeffs[10] else 0.0
    d = 630.0 - T_K
    return (coeffs[0] + coeffs[1] * T_K + coeffs[2] / T_K + coeffs[3] * T_K**2
            + coeffs[4] / d + coeffs[5] * P_bar + coeffs[6] * P_bar * math.log(T_K)
            + coeffs[7] * P_bar / T_K + coeffs[8] * P_bar / d
            + coeffs[9] * P_bar**2 / d**2 + log_p_term)


def water_vapour_pressure_bar(T_K: float) -> float:
    """Pure-water vapour pressure, Appendix B Eq. (B1), bar.

    Raises:
        ValueError: T at or above the water critical temperature of the correlation.
    """
    t = (T_K - WATER_TC_K) / WATER_TC_K
    if t >= 0.0:
        raise ValueError("Appendix B correlation is only used below water critical temperature")
    bracket = 1.0 + B_COEFFS[0] * (-t)**1.9 + B_COEFFS[1] * t + B_COEFFS[2] * t**2
    bracket += B_COEFFS[3] * t**3 + B_COEFFS[4] * t**4
    return WATER_PC_BAR * T_K / WATER_TC_K * bracket


# =============================================================================
# Pure-CO2 fugacity coefficient
# =============================================================================

def _eos_z(vr: float, T_K: float) -> float:
    return dmw.z(A_COEFFS, vr, T_K / CO2_TC_K)


def _bisect_root(func, lo: float, hi: float, flo: float, fhi: float) -> float:
    for _ in range(180):
        mid = 0.5 * (lo + hi)
        fmid = func(mid)
        if abs(fmid) < 2e-13 or (hi - lo) < 2e-13 * max(1.0, mid):
            return mid
        if flo * fmid <= 0.0:
            hi, fhi = mid, fmid
        else:
            lo, flo = mid, fmid
    return 0.5 * (lo + hi)


def _co2_saturation_pressure_bar(T_K: float) -> float:
    """CO2 saturation pressure (Span and Wagner 1996, CoolProp), bar; used only to choose the root."""
    import CoolProp.CoolProp as CP

    return float(CP.PropsSI("P", "T", float(T_K), "Q", 0, "CO2")) * 1.0e-5


def _eos_roots(T_K: float, P_bar: float) -> list[float]:
    """Positive reduced-volume roots of the equation of state (logarithmic scan + bisection)."""
    tr = T_K / CO2_TC_K
    pr = P_bar / CO2_PC_BAR
    if pr <= 0.0:
        raise ValueError("EOS pressure must be positive")

    def residual(vr: float) -> float:
        return tr * _eos_z(vr, T_K) / vr - pr

    ideal = max(tr / pr, 1.0e-5)
    lo = max(ideal * 1.0e-4, 1.0e-6)
    hi = max(ideal * 1.0e4, 1.0e3)
    n = 900
    roots: list[float] = []
    previous_v = lo
    try:
        previous_f = residual(previous_v)
        for i in range(1, n + 1):
            v = lo * (hi / lo) ** (i / n)
            f = residual(v)
            if math.isfinite(previous_f) and math.isfinite(f) and previous_f * f < 0.0:
                root = _bisect_root(residual, previous_v, v, previous_f, f)
                if not roots or abs(root - roots[-1]) > 1.0e-7 * max(1.0, root):
                    roots.append(root)
            previous_v, previous_f = v, f
    except (OverflowError, ValueError):
        return roots
    return roots


def fugacity_coefficient_co2(T_K: float, P_bar: float) -> tuple[float, dict]:
    """Pure-CO2 fugacity coefficient and equation-of-state diagnostics (Appendix A).

    Args:
        T_K: temperature, K.
        P_bar: pressure, bar.

    Returns:
        (phi_CO2, dict of Vr, Z_CO2, ln_phi_CO2, eos_root_count).

    Raises:
        ValueError: no positive root, or a non-positive Z.
    """
    roots = _eos_roots(T_K, P_bar)
    if not roots:
        raise ValueError("EOS root search found no positive reduced-volume root")
    ideal = (T_K / CO2_TC_K) / (P_bar / CO2_PC_BAR)
    if T_K < CO2_TC_K and len(roots) > 1:
        if P_bar >= _co2_saturation_pressure_bar(T_K):
            vr = roots[0]
        else:
            vr = roots[-1]
    else:
        vr = min(roots, key=lambda value: abs(value - ideal))

    z = _eos_z(vr, T_K)
    if z <= 0.0 or not math.isfinite(z):
        raise ValueError("EOS root has non-positive compressibility")
    ln_phi = dmw.ln_phi(A_COEFFS, vr, T_K / CO2_TC_K)
    return math.exp(ln_phi), {"Vr": vr, "Z_CO2": z, "ln_phi_CO2": ln_phi, "eos_root_count": float(len(roots))}


# =============================================================================
# CO2 molality
# =============================================================================

def molality_co2(T_K: float, P_bar: float, m_NaCl: float) -> tuple[Optional[float], dict]:
    """Dissolved CO2 molality from Eqs. (4), (6) and (7).

    Args:
        T_K: temperature, K.
        P_bar: total pressure, bar.
        m_NaCl: NaCl molality, mol/kg water.

    Returns:
        (m_CO2 in mol/kg water, diagnostics), or (None, {"note": reason}).
    """
    if P_bar <= 0.0:
        return None, {"note": "total pressure must be positive"}
    try:
        p_h2o = water_vapour_pressure_bar(T_K)
    except (OverflowError, ValueError, ZeroDivisionError) as exc:
        return None, {"note": f"water-pressure evaluation failed: {exc}"}
    y = (P_bar - p_h2o) / P_bar
    if y <= 0.0:
        return None, {"note": "total pressure is not above water vapour pressure"}
    try:
        phi, diag = fugacity_coefficient_co2(T_K, P_bar)
        lam = par(LAMBDA_COEFFS, T_K, P_bar)
        zeta = par(ZETA_COEFFS, T_K, P_bar)
        mu = par(MU0_COEFFS, T_K, P_bar)
    except (OverflowError, ValueError, ZeroDivisionError) as exc:
        return None, {"note": f"EOS/Par evaluation failed: {exc}"}
    log_m = math.log(y * P_bar) + math.log(phi) - mu - 2.0 * lam * m_NaCl - zeta * m_NaCl**2
    if log_m > 700.0:
        return None, {"note": "molality exponential overflow"}
    m_gas = math.exp(log_m)
    diag.update({"P_H2O_bar": p_h2o, "y_CO2": y, "mu0_RT": mu, "lambda_Na": lam, "zeta_NaCl": zeta})
    return m_gas, diag


# =============================================================================
# Models
# =============================================================================

class DuanSun2003(ComparisonModel):
    """Duan and Sun (2003), CO2 solubility (x_gas)."""

    name = "duan_sun_2003"
    citation = "Duan & Sun (2003), Chemical Geology 193, 257-271, DOI 10.1016/S0009-2541(02)00263-2"
    quantity = "x_gas"
    gases = ("CO2",)
    boxes = BOX

    def _predict(self, gas, T_K, P_Pa, m_NaCl):
        m_gas, diag = molality_co2(T_K, P_Pa * 1.0e-5, m_NaCl)
        if m_gas is None:
            return None, str(diag.get("note", "no finite molality")), {}
        return x_from_molality(m_gas), "Duan & Sun (2003) Eqs. (4)-(7), Appendix A", {"m_gas": m_gas, **diag}


class DuanSun2003Ks(ComparisonModel):
    """Duan and Sun (2003), effective Sechenov coefficient k_s = 2 lambda + m zeta."""

    name = "duan_sun_2003_ks"
    citation = DuanSun2003.citation + " -- effective k_s"
    quantity = "k_s"
    gases = ("CO2",)
    boxes = BOX

    def _predict(self, gas, T_K, P_Pa, m_NaCl):
        P_bar = P_Pa * 1.0e-5
        try:
            lam = par(LAMBDA_COEFFS, T_K, P_bar)
            zeta = par(ZETA_COEFFS, T_K, P_bar)
        except (OverflowError, ValueError, ZeroDivisionError) as exc:
            return None, f"Par evaluation failed: {exc}", {}
        ks = 2.0 * lam + m_NaCl * zeta
        return ks, "Eq. (6); natural-log molality basis", {"lambda_Na": lam, "zeta_NaCl": zeta, "k_s_log10_basis": ks / LN10}


MODELS = (DuanSun2003(), DuanSun2003Ks())
