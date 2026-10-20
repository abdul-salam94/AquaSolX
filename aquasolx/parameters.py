"""
Parameter tables: coefficients, critical properties and limits
==============================================================

Scope: reads the per-gas coefficient files and the limits table from a folder
(default: the repository's ``published/`` folder) into plain Python objects.
A refit written in the same format can be used instead by passing its folder
as ``coefficients_dir``; the files in ``published/`` are never written by the
engine.

Files read (CSV, one header line, values at full precision):

    freshwater_coefficients.csv  gas, eta, tau_cm3_per_g, beta_cm3_K05_per_g,
                                 Gamma_cm3_per_g_bar, kij, Gamma_mode
    salt_coefficients.csv        gas, shape, lambda_c1..lambda_c10, zeta_c1..zeta_c10
    critical_properties.csv      component, Tc_K, Pc_Pa, omega
    limits.csv                   gas, T_min_K, T_max_K, P_min_Pa, P_max_Pa,
                                 m_NaCl_max_mol_per_kg, core_T_max_K,
                                 validation_T_max_K, excluded_above_K

Units: eta dimensionless, tau in cm^3/g, beta in cm^3 K^0.5/g, Gamma in
cm^3/(g bar) (the Henry-constant units); k_ij dimensionless; the salt
coefficients c1..c10 enter Par(T, P) with T in K and P in bar.

The gases are named as in the paper: H2, CH4, CO2, N2, H2S, C2H6, C3H8,
n-C4H10. Names are matched without regard to case or hyphens.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

from .equation_of_state import Component
from .freshwater_model import FreshwaterConstants


# =============================================================================
# Constants
# =============================================================================

#: The eight gases of the model, in the paper's order.
GASES = ("H2", "CH4", "CO2", "N2", "H2S", "C2H6", "C3H8", "n-C4H10")
WATER = "H2O"

#: Default coefficient folder: ``<repository>/published``.
DEFAULT_COEFFICIENTS_DIR = Path(__file__).resolve().parent.parent / "published"

_N_SALT_TERMS = 10
_FRESHWATER_COLUMNS = ("gas", "eta", "tau_cm3_per_g", "beta_cm3_K05_per_g",
                       "Gamma_cm3_per_g_bar", "kij", "Gamma_mode")
_SALT_COLUMNS = (("gas", "shape")
                 + tuple(f"lambda_c{k}" for k in range(1, _N_SALT_TERMS + 1))
                 + tuple(f"zeta_c{k}" for k in range(1, _N_SALT_TERMS + 1)))
_CRITICAL_COLUMNS = ("component", "Tc_K", "Pc_Pa", "omega")
_LIMITS_COLUMNS = ("gas", "T_min_K", "T_max_K", "P_min_Pa", "P_max_Pa",
                   "m_NaCl_max_mol_per_kg", "core_T_max_K", "validation_T_max_K",
                   "excluded_above_K")


# =============================================================================
# Gas names
# =============================================================================

def _key(name: str) -> str:
    return str(name).strip().lower().replace("-", "")


_GAS_BY_KEY = {_key(g): g for g in GASES}


def gas_name(name: str) -> str:
    """Return the paper's name of a gas.

    Args:
        name: gas name in any case, with or without hyphen (e.g. "co2", "nC4H10").

    Returns:
        the name as in GASES.

    Raises:
        ValueError: unknown gas.
    """
    try:
        return _GAS_BY_KEY[_key(name)]
    except KeyError:
        raise ValueError(f"Unknown gas: {name!r}. Supported: {list(GASES)}") from None


# =============================================================================
# Data classes
# =============================================================================

@dataclass(frozen=True)
class SaltCoefficients:
    """NaCl salt term of one gas.

    Attributes:
        shape: salt-term shape number (1-5, paper Section 3.3).
        lambda_c: c1..c10 of lambda_g in Par(T, P).
        zeta_c: c1..c10 of zeta_g in Par(T, P).
    """

    shape: int
    lambda_c: tuple
    zeta_c: tuple


@dataclass(frozen=True)
class GasLimits:
    """Validity limits of one gas.

    Attributes:
        T_min_K, T_max_K: fitted temperature range, K.
        P_min_Pa, P_max_Pa: fitted pressure range, Pa.
        m_NaCl_max: largest fitted NaCl molality, mol/kg water.
        core_T_max_K: top of the core temperature tier, K.
        validation_T_max_K: top of the reduced-accuracy tier, K (a warning above core_T_max_K).
        excluded_above_K: temperatures above this are refused, K.
    """

    T_min_K: float
    T_max_K: float
    P_min_Pa: float
    P_max_Pa: float
    m_NaCl_max: float
    core_T_max_K: float
    validation_T_max_K: float
    excluded_above_K: float


@dataclass(frozen=True)
class CoefficientSet:
    """Everything the engine reads from one coefficient folder.

    Attributes:
        directory: the folder the files were read from.
        freshwater: gas -> FreshwaterConstants.
        Gamma_mode: gas -> "zero" (Gamma fixed at zero) or "fitted".
        salt: gas -> SaltCoefficients.
        components: component name -> Component (the gases and H2O).
        limits: gas -> GasLimits.
    """

    directory: Path
    freshwater: dict
    Gamma_mode: dict
    salt: dict
    components: dict
    limits: dict


# =============================================================================
# Readers
# =============================================================================

def _read_table(path: Path, columns: tuple) -> list[dict]:
    if not path.is_file():
        raise FileNotFoundError(f"coefficient file not found: {path}")
    with open(path, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        missing = [c for c in columns if c not in (reader.fieldnames or [])]
        if missing:
            raise ValueError(f"{path.name}: missing columns {missing}; expected {list(columns)}")
        rows = list(reader)
    return rows


def _per_gas(rows: list[dict], path: Path) -> dict:
    out = {}
    for row in rows:
        gas = gas_name(row["gas"])
        if gas in out:
            raise ValueError(f"{path.name}: gas {gas} listed twice")
        out[gas] = row
    missing = [g for g in GASES if g not in out]
    if missing:
        raise ValueError(f"{path.name}: no row for {missing}")
    return out


@lru_cache(maxsize=None)
def _load(directory: str) -> CoefficientSet:
    folder = Path(directory)

    path = folder / "freshwater_coefficients.csv"
    fresh_rows = _per_gas(_read_table(path, _FRESHWATER_COLUMNS), path)
    freshwater, gamma_mode = {}, {}
    for gas, row in fresh_rows.items():
        freshwater[gas] = FreshwaterConstants(
            eta=float(row["eta"]), tau=float(row["tau_cm3_per_g"]),
            beta=float(row["beta_cm3_K05_per_g"]), Gamma=float(row["Gamma_cm3_per_g_bar"]),
            kij=float(row["kij"]),
        )
        mode = row["Gamma_mode"].strip()
        if mode not in ("zero", "fitted"):
            raise ValueError(f"{path.name}: Gamma_mode of {gas} must be 'zero' or 'fitted'; got {mode!r}")
        gamma_mode[gas] = mode

    path = folder / "salt_coefficients.csv"
    salt_rows = _per_gas(_read_table(path, _SALT_COLUMNS), path)
    salt = {}
    for gas, row in salt_rows.items():
        salt[gas] = SaltCoefficients(
            shape=int(row["shape"]),
            lambda_c=tuple(float(row[f"lambda_c{k}"]) for k in range(1, _N_SALT_TERMS + 1)),
            zeta_c=tuple(float(row[f"zeta_c{k}"]) for k in range(1, _N_SALT_TERMS + 1)),
        )

    path = folder / "critical_properties.csv"
    components = {}
    for row in _read_table(path, _CRITICAL_COLUMNS):
        name = row["component"].strip()
        name = WATER if _key(name) == _key(WATER) else gas_name(name)
        components[name] = Component(name=name, Tc_K=float(row["Tc_K"]),
                                     Pc_Pa=float(row["Pc_Pa"]), omega=float(row["omega"]))
    missing = [c for c in (WATER,) + GASES if c not in components]
    if missing:
        raise ValueError(f"{path.name}: no row for {missing}")

    path = folder / "limits.csv"
    limit_rows = _per_gas(_read_table(path, _LIMITS_COLUMNS), path)
    limits = {
        gas: GasLimits(
            T_min_K=float(row["T_min_K"]), T_max_K=float(row["T_max_K"]),
            P_min_Pa=float(row["P_min_Pa"]), P_max_Pa=float(row["P_max_Pa"]),
            m_NaCl_max=float(row["m_NaCl_max_mol_per_kg"]),
            core_T_max_K=float(row["core_T_max_K"]),
            validation_T_max_K=float(row["validation_T_max_K"]),
            excluded_above_K=float(row["excluded_above_K"]),
        )
        for gas, row in limit_rows.items()
    }

    return CoefficientSet(directory=folder, freshwater=freshwater, Gamma_mode=gamma_mode,
                          salt=salt, components=components, limits=limits)


def load_coefficients(coefficients_dir: str | Path | None = None) -> CoefficientSet:
    """Read a coefficient folder (cached per folder for the session).

    Args:
        coefficients_dir: folder holding the four CSV files; None uses
            DEFAULT_COEFFICIENTS_DIR (the repository's ``published/``).

    Returns:
        CoefficientSet.

    Raises:
        FileNotFoundError: a file is missing.
        ValueError: a column, gas or value is missing or invalid.
    """
    folder = DEFAULT_COEFFICIENTS_DIR if coefficients_dir is None else Path(coefficients_dir)
    return _load(str(folder.resolve()))


def clear_cache() -> None:
    """Forget the coefficient folders read so far (use after editing a file)."""
    _load.cache_clear()
