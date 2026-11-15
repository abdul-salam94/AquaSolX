"""
Pure component definitions and binary mixture builder for PR-EOS.

This module defines H2, CH4, CO2, N2, and C2H6 with critical properties
and alpha function parameters, and provides a helper to build the
Peng-Robinson EOS (src/pr_eos.py) for any binary/alpha combination.

Critical Properties
-------------------
All critical properties are taken from the DIPPR 801 database
(Design Institute for Physical Property Research), as compiled in:

    Daubert, T. E., & Danner, R. P. (1989). "Physical and Thermodynamic
    Properties of Pure Chemicals: Data Compilation." Taylor & Francis,
    Washington, DC. (DIPPR Project 801)

Cross-checked against NIST Chemistry WebBook:
    Linstrom, P. J., & Mallard, W. G. (Eds.). "NIST Chemistry WebBook,
    NIST Standard Reference Database Number 69." National Institute of
    Standards and Technology, Gaithersburg, MD.
    https://webbook.nist.gov/chemistry/

Acentric factors from:
    Poling, B. E., Prausnitz, J. M., & O'Connell, J. P. (2001).
    "The Properties of Gases and Liquids." 5th ed., McGraw-Hill, New York.
    Table A-1.

Alpha Function Parameters
-------------------------
See src/alpha_functions.py for full equation references.

Soave kappa:
    kappa = 0.37464 + 1.54226*omega - 0.26992*omega^2
    Reference: Peng & Robinson (1976), Eq. (5).

Graboski-Daubert:
    H2: alpha = 1.202 * exp(-0.30228 * Tr) — Graboski & Daubert (1978) [Ref. 2]
    Others: standard Soave kappa
    Encoded as [kappa, is_h2_flag].

Boston-Mathias:
    Same kappa as Soave. The function handles Tr > 1 internally.
    Reference: Boston & Mathias (1980) [Ref. 3].

Twu91:
    Component-specific [L, M, N] parameters.
    Reference: Twu, Coon & Cunningham (1995) [Ref. 4].

    For the generalized TwuPR95 correlation (used as default when
    component-specific values unavailable):
        alpha = alpha0(Tr) + omega * (alpha1(Tr) - alpha0(Tr))
    with universal L, M, N from:
        Twu, C. H., Coon, J. E., & Cunningham, J. R. (1995). "A new
        generalized alpha function for a cubic equation of state. Part 1.
        Peng-Robinson equation." Fluid Phase Equilibria, 105(1), 49-59.
        doi:10.1016/0378-3812(94)02601-V
"""

import numpy as np

from .alpha_functions import (
    alpha_soave,
    alpha_graboski_daubert,
    alpha_boston_mathias,
    alpha_twu,
    soave_kappa,
)


# =============================================================================
# CRITICAL PROPERTIES [DIPPR 801 / NIST WebBook / Poling et al. (2001)]
# =============================================================================
# Format: (Tc [K], Pc [bar], omega, Mw [g/mol], Vc [cm3/mol], Zc)
#
# Notes on H2:
#   - Tc, Pc, Vc are for NORMAL hydrogen (3:1 ortho:para equilibrium mixture)
#   - omega = -0.219 from Poling et al. (2001), Table A-1
#   - The negative acentric factor is unique among common gases
#
PROPERTIES = {
    'H2': {
        'Tc': 33.15,      # K — NIST WebBook (normal H2)
        'Pc': 12.96,      # bar — NIST WebBook (1.296 MPa)
        'w': -0.219,      # Poling et al. (2001), Table A-1
        'Mw': 2.016,      # g/mol
        'Vc': 64.2,       # cm3/mol — DIPPR 801
        'Zc': 0.305,      # DIPPR 801
    },
    'CH4': {
        'Tc': 190.56,     # K — NIST WebBook
        'Pc': 45.99,      # bar — NIST WebBook (4.599 MPa)
        'w': 0.011,       # Poling et al. (2001), Table A-1
        'Mw': 16.043,     # g/mol
        'Vc': 98.6,       # cm3/mol — DIPPR 801
        'Zc': 0.286,      # DIPPR 801
    },
    'CO2': {
        'Tc': 304.13,     # K — NIST WebBook
        'Pc': 73.77,      # bar — NIST WebBook (7.377 MPa)
        'w': 0.224,       # Poling et al. (2001), Table A-1
        'Mw': 44.010,     # g/mol
        'Vc': 94.1,       # cm3/mol — DIPPR 801
        'Zc': 0.274,      # DIPPR 801
    },
    'N2': {
        'Tc': 126.19,     # K — NIST WebBook
        'Pc': 33.98,      # bar — NIST WebBook (3.398 MPa)
        'w': 0.037,       # Poling et al. (2001), Table A-1
        'Mw': 28.014,     # g/mol
        'Vc': 89.2,       # cm3/mol — DIPPR 801
        'Zc': 0.289,      # DIPPR 801
    },
    'C2H6': {
        'Tc': 305.32,     # K — NIST WebBook
        'Pc': 48.72,      # bar — NIST WebBook (4.872 MPa)
        'w': 0.099,       # Poling et al. (2001), Table A-1
        'Mw': 30.070,     # g/mol
        'Vc': 145.5,      # cm3/mol — DIPPR 801
        'Zc': 0.279,      # DIPPR 801
    },
    'C3H8': {
        'Tc': 369.89,     # K — NIST WebBook / thermo
        'Pc': 42.51,      # bar — thermo (4.251 MPa)
        'w': 0.152,       # Poling et al. (2001)
        'Mw': 44.096,     # g/mol
        'Vc': 200.0,      # cm3/mol — DIPPR 801
        'Zc': 0.276,      # DIPPR 801
    },
    'C4H10': {
        'Tc': 425.12,     # K — NIST WebBook
        'Pc': 37.96,      # bar — thermo (3.796 MPa)
        'w': 0.201,       # Poling et al. (2001)
        'Mw': 58.122,     # g/mol
        'Vc': 254.9,      # cm3/mol — DIPPR 801
        'Zc': 0.274,      # DIPPR 801
    },
    'iC4H10': {
        'Tc': 407.81,     # K — NIST WebBook
        'Pc': 36.29,      # bar — thermo (3.629 MPa)
        'w': 0.184,       # Poling et al. (2001)
        'Mw': 58.122,     # g/mol
        'Vc': 257.7,      # cm3/mol — DIPPR 801
        'Zc': 0.276,      # DIPPR 801
    },
    'C5H12': {
        'Tc': 469.70,     # K — NIST WebBook
        'Pc': 33.67,      # bar — thermo (3.367 MPa)
        'w': 0.251,       # Poling et al. (2001)
        'Mw': 72.149,     # g/mol
        'Vc': 311.5,      # cm3/mol — DIPPR 801
        'Zc': 0.269,      # DIPPR 801
    },
    'iC5H12': {
        'Tc': 460.43,     # K — NIST WebBook
        'Pc': 33.81,      # bar — thermo (3.381 MPa)
        'w': 0.229,       # Poling et al. (2001)
        'Mw': 72.149,     # g/mol
        'Vc': 306.0,      # cm3/mol — DIPPR 801
        'Zc': 0.271,      # DIPPR 801
    },
    'C6H14': {
        'Tc': 507.82,     # K — NIST WebBook
        'Pc': 30.44,      # bar — thermo (3.044 MPa)
        'w': 0.300,       # Poling et al. (2001)
        'Mw': 86.175,     # g/mol
        'Vc': 369.5,      # cm3/mol — DIPPR 801
        'Zc': 0.266,      # DIPPR 801
    },
    'C7H16': {            # n-heptane: predicted in S3a (CGR.07), never fitted (D32)
        'Tc': 540.13,     # K — REFPROP / Span & Wagner (2003), ruling D37
        'Pc': 27.36,      # bar — REFPROP / Span & Wagner (2003), ruling D37
        'w': 0.349,       # REFPROP, ruling D37
        'Mw': 100.202,    # g/mol — `chemicals` (C7H16)
        'Vc': 429.18,     # cm3/mol — `chemicals` Helmholtz-EOS entry (not used by the EOS)
        'Zc': 0.2615,     # Pc*Vc/(R*Tc) with the values above (not used by the EOS)
    },
    'C8H18': {
        'Tc': 568.70,     # K — NIST WebBook
        'Pc': 24.90,      # bar — NIST (2.490 MPa)
        'w': 0.399,       # Poling et al. (2001), Table A-1
        'Mw': 114.229,    # g/mol
        'Vc': 492.0,      # cm3/mol — DIPPR 801
        'Zc': 0.259,      # DIPPR 801
    },
    'C10H22': {
        'Tc': 617.70,     # K — NIST WebBook
        'Pc': 21.03,      # bar — NIST (2.103 MPa)
        'w': 0.492,       # Poling et al. (2001), Table A-1
        'Mw': 142.282,    # g/mol
        'Vc': 624.0,      # cm3/mol — DIPPR 801
        'Zc': 0.256,      # DIPPR 801
    },
    'C2H4': {
        'Tc': 282.35,     # K — NIST WebBook
        'Pc': 50.42,      # bar — NIST (5.042 MPa)
        'w': 0.087,       # Poling et al. (2001), Table A-1
        'Mw': 28.054,     # g/mol
        'Vc': 131.0,      # cm3/mol — DIPPR 801
        'Zc': 0.281,      # DIPPR 801
    },
    'C3H6': {
        'Tc': 365.57,     # K — NIST WebBook
        'Pc': 46.65,      # bar — NIST (4.665 MPa)
        'w': 0.137,       # Poling et al. (2001), Table A-1
        'Mw': 42.080,     # g/mol
        'Vc': 181.0,      # cm3/mol — DIPPR 801
        'Zc': 0.275,      # DIPPR 801
    },
    'CO': {
        'Tc': 132.86,     # K — NIST WebBook
        'Pc': 34.94,      # bar — thermo (3.494 MPa)
        'w': 0.050,       # Poling et al. (2001)
        'Mw': 28.010,     # g/mol
        'Vc': 92.2,       # cm3/mol — DIPPR 801
        'Zc': 0.292,      # DIPPR 801
    },
    'H2S': {
        'Tc': 373.10,     # K — NIST WebBook
        'Pc': 90.00,      # bar — thermo (9.000 MPa)
        'w': 0.100,       # Poling et al. (2001)
        'Mw': 34.081,     # g/mol
        'Vc': 98.1,       # cm3/mol — DIPPR 801
        'Zc': 0.285,      # DIPPR 801
    },
    'He': {
        'Tc': 5.20,       # K — NIST WebBook
        'Pc': 2.28,       # bar — thermo (0.228 MPa)
        'w': -0.384,      # Poling et al. (2001) — quantum gas
        'Mw': 4.003,      # g/mol
        'Vc': 57.5,       # cm3/mol — DIPPR 801
        'Zc': 0.304,      # DIPPR 801
    },
    'Ar': {
        'Tc': 150.69,     # K — NIST WebBook
        'Pc': 48.63,      # bar — thermo (4.863 MPa)
        'w': -0.002,      # Poling et al. (2001)
        'Mw': 39.948,     # g/mol
        'Vc': 74.6,       # cm3/mol — DIPPR 801
        'Zc': 0.290,      # DIPPR 801
    },
    'Ne': {
        'Tc': 44.40,      # K — NIST WebBook
        'Pc': 26.62,      # bar — thermo (2.662 MPa)
        'w': -0.036,      # Poling et al. (2001)
        'Mw': 20.180,     # g/mol
        'Vc': 41.5,       # cm3/mol — DIPPR 801
        'Zc': 0.299,      # DIPPR 801
    },
    'NH3': {
        'Tc': 405.56,     # K — NIST WebBook
        'Pc': 113.63,     # bar — thermo (11.363 MPa)
        'w': 0.256,       # Poling et al. (2001)
        'Mw': 17.031,     # g/mol
        'Vc': 73.0,       # cm3/mol — DIPPR 801
        'Zc': 0.246,      # DIPPR 801
    },
    'O2': {
        'Tc': 154.58,     # K — NIST WebBook
        'Pc': 50.43,      # bar — thermo (5.043 MPa)
        'w': 0.022,       # Poling et al. (2001)
        'Mw': 31.999,     # g/mol
        'Vc': 73.4,       # cm3/mol — DIPPR 801
        'Zc': 0.288,      # DIPPR 801
    },
    'H2O': {
        'Tc': 647.14,     # K — NIST WebBook
        'Pc': 220.64,     # bar — NIST (22.064 MPa)
        'w': 0.345,       # Poling et al. (2001)
        'Mw': 18.015,     # g/mol
        'Vc': 55.9,       # cm3/mol — DIPPR 801
        'Zc': 0.229,      # DIPPR 801
    },
}


# =============================================================================
# ALPHA FUNCTION PARAMETERS
# =============================================================================
# Each entry maps: component_name -> alpha_params value passed to the alpha function

def _soave_kappa_val(omega):
    """Compute Soave kappa from acentric factor. Ref: Peng & Robinson (1976)."""
    return 0.37464 + 1.54226 * omega - 0.26992 * omega**2


# --- Soave: alpha_params = kappa (scalar) ---
ALPHA_PARAMS_SOAVE = {
    name: _soave_kappa_val(props['w'])
    for name, props in PROPERTIES.items()
}
# H2: kappa = 0.37464 + 1.54226*(-0.219) - 0.26992*(-0.219)^2 = 0.02394
# CH4: kappa = 0.39158
# CO2: kappa = 0.70657
# N2: kappa = 0.43133
# C2H6: kappa = 0.52468

# --- Graboski-Daubert: alpha_params = [kappa, is_h2_flag] ---
ALPHA_PARAMS_GD = {
    name: [_soave_kappa_val(props['w']), 0.0]
    for name, props in PROPERTIES.items()
}
ALPHA_PARAMS_GD['H2'] = [0.0, 1.0]  # flag=1.0 triggers GD exponential

# --- Boston-Mathias: alpha_params = kappa (same as Soave) ---
ALPHA_PARAMS_BM = {
    name: _soave_kappa_val(props['w'])
    for name, props in PROPERTIES.items()
}

# --- Twu91: alpha_params = [L, M, N] ---
# Component-specific values. For H2, no widely published values for standard
# PR-EOS exist in the open literature. We use the generalized TwuPR95
# correlation as a starting point.
#
# Generalized TwuPR95 (Twu, Coon & Cunningham, 1995):
#   alpha = alpha0(Tr) + omega * (alpha1(Tr) - alpha0(Tr))
# where alpha_i uses universal L_i, M_i, N_i.
# We precompute effective [L, M, N] per component, but since this is
# a two-term interpolation (not a single Twu91 form), we implement
# the generalized version as a separate function.
#
# The Twu alpha form and its parameters are retained from the vendored source.
# They are not used by the article mixture path, which selects the Soave form
# in coupling.py (_ext_eos). The parameter sources and consistency limits are
# recorded below; these values are not an article-mixture fit.

# Generalized TwuPR95 universal constants (supercritical branch Tr > 1)
# From Twu, Coon & Cunningham (1995), Table 1
_TWU95_SUP = {
    'L0': 0.401219, 'M0': 4.963070, 'N0': -0.2,
    'L1': 0.024955, 'M1': 1.248089, 'N1': -8.0,
}
# Generalized TwuPR95 universal constants (subcritical branch Tr <= 1)
_TWU95_SUB = {
    'L0': 0.125283, 'M0': 0.911807, 'N0': 1.948150,
    'L1': 0.511614, 'M1': 0.784054, 'N1': 2.812520,
}

# NOTE: The Twu91 component-specific form alpha = Tr^(N*(M-1)) * exp(L*(1-Tr^(N*M)))
# requires L > 0, 0 < M < 1, N > 0 for thermodynamic consistency
# (Le Guennec et al., 2016). The generalized TwuPR95 supercritical
# parameters violate this (N0 < 0, M0 > 1), which is expected since
# they were fitted without these constraints.
#
# Retained component-specific Twu91 values (unused by the article mixture path):
ALPHA_PARAMS_TWU = {
    # Format: [L, M, N]
    # H2: Aspen HYSYS values — best pure H2 Psat fit (0.81% AAD)
    # NOTE: Violates Le Guennec consistency (M=1.4878 > 1)
    # Source: Patrikiadou (2023), Table 18
    'H2':   [0.4409, 1.4878, 0.5200],
    # All others: Bell, Satyro & Lemmon (2018) / NIST TDE
    # Source: thermo library, PRTwu_ibell_2018.json
    'CH4':    [0.152824, 0.909320, 1.805638],
    'CO2':    [0.646068, 0.827943, 0.957676],
    'N2':     [0.127192, 0.891189, 1.997277],
    'C2H6':   [0.493862, 0.883979, 0.922382],
    'C3H8':   [0.813734, 0.929511, 0.683736],
    'C4H10':  [0.465153, 0.847493, 1.201038],
    'iC4H10': [1.112109, 0.999118, 0.543987],
    'C5H12':  [0.795756, 0.879371, 0.863657],
    'iC5H12': [0.907033, 0.876373, 0.708697],
    'C6H14':  [0.623167, 0.831836, 1.134875],
    'C7H16':  [0.570752, 0.814692, 1.301566],  # Bell, Satyro & Lemmon (2018) row 'heptane' (CAS 142-82-5), CGR.07 A1
    'C8H18':  [0.351758, 0.824878, 2.054954],  # Bell, Satyro & Lemmon (2018) SI row 2334 'octane' (replaces [0.740463, 0.862297, 0.960891], absent from that source)
    'C10H22': [0.537341, 0.798958, 1.641584],  # Bell & Lemmon (2018) / NIST TDE
    'C2H4':   [0.276405, 0.869553, 1.498553],  # Retained vendored values; Bell 2018 has no row for this species; unused by the paper
    'C3H6':   [0.604987, 0.892028, 0.850326],  # Retained vendored values; Bell 2018 has no row for this species; unused by the paper
    'CO':     [0.993819, 0.999990, 0.416562],
    'H2S':    [0.897092, 0.956503, 0.555634],
    # He: NOT in Bell database — use generalized Twu95 via omega fallback
    'He':     [0.100000, 0.900000, 1.500000],  # retained vendored values; unused by the article mixture path
    'Ar':     [0.339322, 0.861139, 0.825186],
    'Ne':     [0.260097, 0.947354, 1.117500],
    'NH3':    [0.279439, 0.857556, 1.978890],
    'O2':     [0.240606, 0.889530, 1.267816],
    'H2O':    [0.532354, 0.878018, 1.491389],
}


# --- Twu95 generalized: alpha_params = omega (acentric factor) ---
ALPHA_PARAMS_TWU95 = {
    name: props['w']
    for name, props in PROPERTIES.items()
}


# =============================================================================
# Generalized TwuPR95 alpha function
# =============================================================================
def alpha_twu_generalized(T, k, Tc):
    """
    Generalized TwuPR95 alpha function using acentric factor interpolation.

    alpha = alpha0(Tr) + omega * (alpha1(Tr) - alpha0(Tr))

    where alpha_i(Tr) = Tr^(Ni*(Mi-1)) * exp(Li*(1-Tr^(Ni*Mi)))

    Separate parameter sets for subcritical (Tr <= 1) and supercritical (Tr > 1).

    Reference: Twu, Coon & Cunningham (1995), Tables 1 and 2.

    Parameters
    ----------
    T : float
        Temperature [K]
    k : np.ndarray
        Acentric factors for each component (shape: (nc,))
    Tc : np.ndarray
        Critical temperatures [K] (shape: (nc,))

    Returns
    -------
    alpha : np.ndarray
        Alpha values for each component
    """
    omega = k
    Tr = T / Tc

    def _twu_term(Tr_val, L, M, N):
        return Tr_val**(N * (M - 1.0)) * np.exp(L * (1.0 - Tr_val**(N * M)))

    # Subcritical
    a0_sub = _twu_term(Tr, _TWU95_SUB['L0'], _TWU95_SUB['M0'], _TWU95_SUB['N0'])
    a1_sub = _twu_term(Tr, _TWU95_SUB['L1'], _TWU95_SUB['M1'], _TWU95_SUB['N1'])
    alpha_sub = a0_sub + omega * (a1_sub - a0_sub)

    # Supercritical
    a0_sup = _twu_term(Tr, _TWU95_SUP['L0'], _TWU95_SUP['M0'], _TWU95_SUP['N0'])
    a1_sup = _twu_term(Tr, _TWU95_SUP['L1'], _TWU95_SUP['M1'], _TWU95_SUP['N1'])
    alpha_sup = a0_sup + omega * (a1_sup - a0_sup)

    return np.where(Tr <= 1.0, alpha_sub, alpha_sup)


# =============================================================================
# ALPHA FUNCTION REGISTRY
# =============================================================================
ALPHA_FUNCTIONS = {
    'soave': {
        'func': alpha_soave,
        'params': ALPHA_PARAMS_SOAVE,
        'label': 'Soave (1972)',
        'ref': 'Peng & Robinson (1976), Ind. Eng. Chem. Fundam., 15, 59-64',
    },
    'graboski_daubert': {
        'func': alpha_graboski_daubert,
        'params': ALPHA_PARAMS_GD,
        'label': 'Graboski-Daubert (1978)',
        'ref': 'Graboski & Daubert (1978), Ind. Eng. Chem. Proc. Des. Dev., 17, 443-448',
    },
    'boston_mathias': {
        'func': alpha_boston_mathias,
        'params': ALPHA_PARAMS_BM,
        'label': 'Boston-Mathias (1980)',
        'ref': 'Boston & Mathias (1980), 2nd Int. Conf. Phase Equilibria, Berlin',
    },
    'twu': {
        'func': alpha_twu,
        'params': ALPHA_PARAMS_TWU,
        'label': 'Twu91 (1991)',
        'ref': 'Twu, Bluck, Cunningham & Coon (1991), Fluid Phase Equilibria, 69, 33-50',
    },
    'twu95': {
        'func': alpha_twu_generalized,
        'params': ALPHA_PARAMS_TWU95,
        'label': 'Twu95 generalized (1995)',
        'ref': 'Twu, Coon & Cunningham (1995), Fluid Phase Equilibria, 105, 49-59',
    },
}


# =============================================================================
# COMPONENT AND MIXTURE BUILDER
# =============================================================================
def make_binary_eos(comp1_name, comp2_name, alpha_name, kij=0.0):
    """
    Peng-Robinson EOS for a binary mixture with a given alpha function and
    k_ij (src/pr_eos.py).

    Parameters
    ----------
    comp1_name, comp2_name : str
        Component names (e.g. 'H2', 'CH4'); H2 is component 1 by convention
    alpha_name : str
        Alpha function: 'soave', 'boston_mathias', 'twu95', 'twu'
    kij : float
        Binary interaction parameter (default 0.0)

    Returns
    -------
    eos : CubicEOS
    mix : None (kept for the call sites that unpack two values)
    """
    from .pr_eos import make_pr_binary
    return make_pr_binary(comp1_name, comp2_name, alpha_name, kij=kij), None


# =============================================================================
# CONVENIENCE: List all binary systems for the study
# =============================================================================
BINARY_SYSTEMS = [
    ('H2', 'CH4'),     # Essential — primary cushion gas
    ('H2', 'CO2'),     # Essential — contaminant
    ('H2', 'N2'),      # Essential — contaminant / cushion gas
    ('H2', 'C2H6'),    # Important — depleted gas reservoir component
    ('H2', 'C3H8'),    # Important — depleted gas reservoir
    ('H2', 'C4H10'),   # Heavier hydrocarbon
    ('H2', 'iC4H10'),  # Heavier hydrocarbon (branched)
    ('H2', 'C5H12'),   # Heavier hydrocarbon
    ('H2', 'C6H14'),   # Heavier hydrocarbon
    ('H2', 'C8H18'),   # Heavier hydrocarbon (n-octane)
    ('H2', 'C10H22'),  # Heavier hydrocarbon (n-decane)
    ('H2', 'C2H4'),    # Olefin (ethylene)
    ('H2', 'C3H6'),    # Olefin (propylene)
    ('H2', 'CO'),      # Syngas component
    ('H2', 'H2S'),     # Sour gas contaminant
    ('H2', 'He'),      # Light gas
    ('H2', 'Ar'),      # Inert gas
    ('H2', 'Ne'),      # Inert gas
    ('H2', 'NH3'),     # Hydrogen carrier
]

ALPHA_NAMES = ['soave', 'boston_mathias', 'twu95', 'twu']

# Mapping from component names to Excel sheet names in supplementary files
SHEET_NAME_MAP = {
    'CH4': 'CH4+H2',
    'N2': 'N2+H2',
    'CO2': 'CO2+H2',
    'C2H6': 'C2H6+H2',
    'C3H8': 'C3H8+H2',
    'C4H10': 'C4H10+H2',
    'iC4H10': 'iC4H10+H2',
    'C5H12': 'C5H12+H2',
    'iC5H12': 'iC5H12+H2',
    'C6H14': 'C6H14+H2',
    'C8H18': 'C8H18+H2',
    'C10H22': 'C10H22+H2',
    'O2': 'O2+H2',
    'CO': 'CO+H2',
    'H2O': 'H2O+H2',
    'H2S': 'H2S+H2',
    'He': 'He+H2',
    'Ar': 'Ar+H2',
    'Ne': 'Ne+H2',
    'NH3': 'NH3+H2',
}

def binary_tag(partner):
    """Return the standard file tag for an H2-partner binary, e.g. 'h2co2'."""
    return f"h2{partner.lower().replace('c', 'c')}"
