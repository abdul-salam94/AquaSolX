"""
Alpha functions for the Peng-Robinson Equation of State.

This module implements four alpha functions for the cubic EOS (src/pr_eos.py).
All functions follow the callable signature:

    alpha_eos(T, k, Tc) -> np.ndarray

where:
    T  : float — temperature [K]
    k  : np.ndarray — alpha parameters (shape depends on function)
    Tc : np.ndarray — critical temperatures [K], one per component

Each function returns an array of alpha values, one per component.

References
----------
[1] Soave, G. (1972). "Equilibrium constants from a modified
    Redlich-Kwong equation of state." Chemical Engineering Science,
    27(6), 1197-1203. doi:10.1016/0009-2509(72)80096-4

[2] Graboski, M. S., & Daubert, T. E. (1978). "A Modified Soave
    Equation of State for Phase Equilibrium Calculations. 1. Hydrocarbon
    Systems." Industrial & Engineering Chemistry Process Design and
    Development, 17(4), 443-448. doi:10.1021/i260068a009

[3] Boston, J. F., & Mathias, P. M. (1980). "Phase Equilibria in a
    Third-Generation Process Simulator." Proceedings of the 2nd
    International Conference on Phase Equilibria and Fluid Properties
    in the Chemical Industry, West Berlin, 17-21 March, pp. 823-849.
    (Also: ASPEN Technology documentation)

[4] Twu, C. H., Coon, J. E., & Cunningham, J. R. (1995). "A new
    generalized alpha function for a cubic equation of state. Part 1.
    Peng-Robinson equation." Fluid Phase Equilibria, 105(1), 49-59.
    doi:10.1016/0378-3812(94)02601-V

[5] Le Guennec, Y., Privat, R., & Jaubert, J.-N. (2016). "Development
    of the translated-consistent tc-PR and tc-RK cubic equations of
    state for a safe and accurate prediction of volumetric, energetic
    and saturation properties of pure compounds in the sub- and super-
    critical domains." Fluid Phase Equilibria, 429, 301-312.
    doi:10.1016/j.fluid.2016.09.003

[6] Peng, D.-Y., & Robinson, D. B. (1976). "A New Two-Constant
    Equation of State." Industrial & Engineering Chemistry Fundamentals,
    15(1), 59-64. doi:10.1021/i160057a011
"""

import numpy as np


# =============================================================================
# 1. SOAVE (1972) — Standard alpha function [Ref. 1, 6]
# =============================================================================
def alpha_soave(T, k, Tc):
    """
    Standard Soave alpha function for Peng-Robinson EOS.

    Equation:
        alpha(T) = [1 + kappa * (1 - sqrt(Tr))]^2

    where Tr = T / Tc, and kappa is computed from the acentric factor:
        kappa = 0.37464 + 1.54226*omega - 0.26992*omega^2

    Reference: Soave (1972) [Ref. 1], adapted for PR-EOS by Peng & Robinson
    (1976) [Ref. 6]. The kappa correlation above is from Peng & Robinson (1976).

    Parameters
    ----------
    T : float
        Temperature [K]
    k : np.ndarray
        Soave kappa parameter for each component (shape: (nc,))
        Computed externally as: kappa = 0.37464 + 1.54226*w - 0.26992*w**2
    Tc : np.ndarray
        Critical temperatures [K] (shape: (nc,))

    Returns
    -------
    alpha : np.ndarray
        Alpha values for each component (shape: (nc,))

    Notes
    -----
    - For H2 (omega = -0.219): kappa ~ 0.024, giving alpha ~ 0.90 at Tr = 10.
      This near-constant alpha at extreme Tr is a known limitation for H2.
    - This is the DEFAULT alpha function in most reservoir simulators
      (Eclipse, CMG-GEM, tNavigator).
    """
    Tr = T / Tc
    return (1.0 + k * (1.0 - np.sqrt(Tr)))**2


# =============================================================================
# 2. Graboski-Daubert (1978) — H2-specific modification [Ref. 2]
# =============================================================================
def alpha_graboski_daubert(T, k, Tc):
    """
    Graboski-Daubert alpha function with H2-specific exponential form.

    For non-H2 components (standard Soave form):
        alpha(T) = [1 + kappa * (1 - sqrt(Tr))]^2

    For H2 specifically (exponential form from Graboski & Daubert, 1978):
        alpha(T) = 1.202 * exp(-0.30228 * Tr)

    Reference: Graboski & Daubert (1978) [Ref. 2], Eq. (5) for hydrogen.
    Originally developed for SRK EOS. The same functional form is used here
    for PR-EOS following common practice in process simulation (e.g., Aspen
    HYSYS documentation, ProMax).

    IMPORTANT: The original paper [Ref. 2] was for SRK, not PR. The
    adaptation to PR-EOS uses the same exponential form but may require
    re-validation. This is an approximation.

    Parameters
    ----------
    T : float
        Temperature [K]
    k : np.ndarray
        Parameters for each component, shape (nc, 2):
        - k[:,0] = Soave kappa (used for non-H2 components)
        - k[:,1] = flag: 1.0 for H2 (use GD exponential), 0.0 for others
    Tc : np.ndarray
        Critical temperatures [K] (shape: (nc,))

    Returns
    -------
    alpha : np.ndarray
        Alpha values for each component (shape: (nc,))

    Notes
    -----
    - For H2 at Tr = 10: alpha ~ 0.058 (much lower than Soave's ~0.90)
    - For H2 at Tr = 1: alpha ~ 0.888 (does NOT equal 1.0 at critical point;
      this is a known limitation of the GD form)
    - The constants 1.202 and 0.30228 are from [Ref. 2], Table II.
    """
    k = np.atleast_2d(k)
    kappa = k[:, 0]     # Soave kappa for non-H2 components
    is_h2 = k[:, 1]     # flag: 1.0 for H2, 0.0 for others

    Tr = T / Tc

    # Standard Soave branch (non-H2)
    alpha_std = (1.0 + kappa * (1.0 - np.sqrt(Tr)))**2

    # Graboski-Daubert exponential branch (H2 only)
    alpha_gd = 1.202 * np.exp(-0.30228 * Tr)

    return np.where(is_h2 > 0.5, alpha_gd, alpha_std)


# =============================================================================
# 3. BOSTON-MATHIAS (1980) — Supercritical extrapolation [Ref. 3]
# =============================================================================
def alpha_boston_mathias(T, k, Tc):
    """
    Boston-Mathias alpha function with exponential supercritical extrapolation.

    For Tr <= 1 (subcritical): standard Soave form
        alpha(T) = [1 + kappa * (1 - sqrt(Tr))]^2

    For Tr > 1 (supercritical): exponential decay
        alpha(T) = exp[c * (1 - Tr^d)]

    where:
        d = 1 + kappa/2
        c = kappa / d

    These expressions for c and d ensure C1 continuity (matching value and
    first derivative) with the subcritical Soave branch at Tr = 1.

    Reference: Boston & Mathias (1980) [Ref. 3]. Widely implemented in
    Aspen Plus, some CMG versions, and PROSIM. The continuity conditions
    are derived in the original conference paper.

    Parameters
    ----------
    T : float
        Temperature [K]
    k : np.ndarray
        Soave kappa parameter for each component (shape: (nc,))
        Same kappa as standard Soave: kappa = 0.37464 + 1.54226*w - 0.26992*w^2
    Tc : np.ndarray
        Critical temperatures [K] (shape: (nc,))

    Returns
    -------
    alpha : np.ndarray
        Alpha values for each component (shape: (nc,))

    Notes
    -----
    - For H2 at UHS conditions: Tr >> 1 ALWAYS, so only the supercritical
      branch is used. alpha ~ 0.80 at Tr = 10.
    - Ensures alpha -> 0 as T -> infinity (physically correct behavior).
    - alpha(Tr=1) = 1.0 exactly (matches critical point constraint).
    - For CH4 at UHS (Tr ~ 1.6-2.0): also uses the supercritical branch.
    """
    Tr = T / Tc

    # Subcritical branch (standard Soave)
    alpha_sub = (1.0 + k * (1.0 - np.sqrt(Tr)))**2

    # Supercritical branch (exponential extrapolation)
    d = 1.0 + k / 2.0
    c = k / d
    alpha_sup = np.exp(c * (1.0 - Tr**d))

    return np.where(Tr <= 1.0, alpha_sub, alpha_sup)


# =============================================================================
# 4. TWU (1995) — Three-parameter alpha function [Ref. 4, 5]
# =============================================================================
def alpha_twu(T, k, Tc):
    """
    Twu-Coon-Cunningham three-parameter alpha function (1995).

    Equation:
        alpha(T) = Tr^(N*(M-1)) * exp(L * (1 - Tr^(N*M)))

    where L, M, N are component-specific parameters.

    Reference: Twu, Coon & Cunningham (1995) [Ref. 4], Eq. (1).
    Consistency criteria (positive, monotonically decreasing, convex, class C2)
    verified in Le Guennec, Privat & Jaubert (2016) [Ref. 5].

    Parameters
    ----------
    T : float
        Temperature [K]
    k : np.ndarray
        Twu parameters for each component, shape (nc, 3):
        - k[:,0] = L
        - k[:,1] = M
        - k[:,2] = N
    Tc : np.ndarray
        Critical temperatures [K] (shape: (nc,))

    Returns
    -------
    alpha : np.ndarray
        Alpha values for each component (shape: (nc,))

    Notes
    -----
    - alpha(Tr=1) = 1^(N*(M-1)) * exp(L*(1-1)) = 1.0 (always exact).
    - The Le Guennec et al. (2016) [Ref. 5] consistency conditions require:
        L > 0, 0 < M < 1, N > 0
      These ensure alpha is positive, decreasing, and convex for all Tr.
    - For H2, component-specific L, M, N must be fitted or taken from
      literature (NOT the generalized Twu correlation, which fails at Tr >> 1).

    The Twu alpha form and its parameters are retained from the vendored
    source. The article mixture path uses the Soave form instead
    (coupling.py, _ext_eos), so these Twu parameters are unused there.
    """
    k = np.atleast_2d(k)
    L = k[:, 0]
    M = k[:, 1]
    N = k[:, 2]

    Tr = T / Tc

    return Tr**(N * (M - 1.0)) * np.exp(L * (1.0 - Tr**(N * M)))


# =============================================================================
# HELPER: Compute Soave kappa from acentric factor [Ref. 6]
# =============================================================================
def soave_kappa(omega):
    """
    Compute the Soave kappa parameter from the acentric factor.

    Equation:
        kappa = 0.37464 + 1.54226*omega - 0.26992*omega^2

    Reference: Peng & Robinson (1976) [Ref. 6], Eq. (5).

    Parameters
    ----------
    omega : float or np.ndarray
        Acentric factor(s)

    Returns
    -------
    kappa : float or np.ndarray
        Soave kappa parameter(s)
    """
    return 0.37464 + 1.54226 * omega - 0.26992 * omega**2


# =============================================================================
# HELPER: Compute alpha values for a single component across a Tr range
# =============================================================================
def compute_alpha_curve(alpha_func, params, Tc, Tr_range):
    """
    Compute alpha values for a single component over a range of Tr values.

    Useful for generating Figure 1 of the paper (alpha vs Tr comparison).

    Parameters
    ----------
    alpha_func : callable
        One of the alpha functions above
    params : array_like
        Alpha parameters for one component (will be broadcast)
    Tc : float
        Critical temperature [K]
    Tr_range : np.ndarray
        Array of reduced temperatures

    Returns
    -------
    alpha_values : np.ndarray
        Alpha values at each Tr
    """
    alpha_values = np.zeros_like(Tr_range)
    params_arr = np.atleast_2d(np.array(params))
    Tc_arr = np.array([Tc])

    for i, Tr in enumerate(Tr_range):
        T = Tr * Tc
        alpha_values[i] = alpha_func(T, params_arr, Tc_arr)[0]

    return alpha_values