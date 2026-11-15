"""Cubic equation of state for N-component mixtures.

Any two-parameter cubic (c1, c2; Peng-Robinson by default), any alpha
function, and a full k_ij matrix. Binaries are the N = 2 case.

Conventions:

  - R = 83.14 bar cm3 mol-1 K-1, the value used for the paper's results
    (not the CODATA value).
  - Omega_b is the positive real root of the Omega_b cubic of (c1, c2);
    Omega_a follows from it (cubic_omegas).
  - a_i(T) = Omega_a (R Tc_i)^2 alpha_i(T) / Pc_i,  b_i = Omega_b R Tc_i / Pc_i.
  - Quadratic mixing on a with k_ij; linear mixing on b.
  - Z-cubic roots: a complex pair with |Im Z| < IMAG_TOL counts as a real
    double root; a root is admissible if Z > B*. The liquid root is the
    smallest admissible root and the vapour root the largest; with one
    admissible root, both states return it.
  - Units: T in K, P in bar, V in cm3/mol, density in mol/cm3.

The alpha function is any callable alpha(T, k, Tc) that returns one value
per component (see src/alpha_functions.py).
"""

from __future__ import annotations

import functools
import math

import numpy as np

R = 83.14  # bar cm3 / (mol K); rounded (CODATA: 83.1446), as used for the paper's results
C1 = 1.0 - np.sqrt(2.0)   # Peng-Robinson
C2 = 1.0 + np.sqrt(2.0)
IMAG_TOL = 1e-10
WILSON_A = 5.373          # Wilson K-value correlation constant
ROOT_RTOL = 1e-9          # two pressures closer than this (relative) are the same root


def is_new_root(P: float, roots) -> bool:
    """True if pressure P is not already in `roots` (sequences whose first
    element is a pressure), to relative ROOT_RTOL."""
    return not any(abs(P - q[0]) / q[0] < ROOT_RTOL for q in roots)


@functools.lru_cache(maxsize=None)
def _eye(n: int) -> np.ndarray:
    """Read-only N x N identity, built once per size."""
    e = np.eye(n)
    e.flags.writeable = False
    return e


def cubic_omegas(c1: float = C1, c2: float = C2) -> tuple[float, float]:
    """Omega_a, Omega_b of a generic two-parameter cubic (van der Waals criticality).

    Omega_b is the positive real root of
        (2+c1+c2)^3 W^3 - 3(-5 + c1^2 - 5 c2 + c2^2 - c1(5 + 7 c2)) W^2
        + 3(2+c1+c2) W - 1 = 0,
    and Omega_a = (1 + W(2 + c1 + c2 + (1 + c1 + c2 + c1^2 - c1 c2 + c2^2) W)) / 3.
    """
    poly = np.array([
        (2.0 + c1 + c2) ** 3,
        -3 * (-5 + c1 ** 2 - 5 * c2 + c2 ** 2 - c1 * (5 + 7 * c2)),
        3 * (2 + c1 + c2),
        -1,
    ])
    roots = np.roots(poly)
    real = np.real(roots[np.imag(roots) == 0.0])
    omb = float(np.min(real[real > 0.0]))
    oma = float((1 + omb * (2.0 + c1 + c2 + (1.0 + c1 + c2 + c1 ** 2.0 - c1 * c2 + c2 ** 2.0) * omb)) / 3)
    return oma, omb


OMEGA_A, OMEGA_B = cubic_omegas()


_SQRT3_2 = math.sqrt(3.0) / 2.0


def admissible_roots(A: float, Bs: float, c1: float = C1, c2: float = C2):
    """Real roots Z > B* of the cubic Z^3 + a1 Z^2 + a2 Z + a3 = 0 of a
    two-parameter cubic EOS (c1, c2).

    Analytic (Cardano / trigonometric) with a Newton polish. A complex pair
    whose imaginary part is below IMAG_TOL counts as a real double root, so
    a double root split by rounding is not lost.
    """
    a1 = (c1 + c2 - 1.0) * Bs - 1.0
    a2 = c1 * c2 * Bs * Bs - (c1 + c2) * (Bs * Bs + Bs) + A
    a3 = -Bs * (c1 * c2 * (Bs * Bs + Bs) + A)
    sh = a1 / 3.0
    p = a2 - a1 * a1 / 3.0
    q = 2.0 * a1 * a1 * a1 / 27.0 - a1 * a2 / 3.0 + a3
    disc = 0.25 * q * q + p * p * p / 27.0
    if disc > 0.0:
        sq = math.sqrt(disc)
        u = _cbrt(-0.5 * q + sq)
        v = _cbrt(-0.5 * q - sq)
        roots = [u + v - sh]
        if _SQRT3_2 * abs(u - v) < IMAG_TOL:      # near-double root counts as real
            roots.append(-0.5 * (u + v) - sh)
    else:
        r = 2.0 * math.sqrt(-p / 3.0)
        arg = 3.0 * q / (p * r) if p != 0.0 else 0.0
        arg = max(-1.0, min(1.0, arg))
        th = math.acos(arg) / 3.0
        roots = [r * math.cos(th - 2.0 * math.pi * k / 3.0) - sh for k in range(3)]
    out = []
    for z in roots:
        for _ in range(3):                           # Newton polish on the full cubic
            f = ((z + a1) * z + a2) * z + a3
            df = (3.0 * z + 2.0 * a1) * z + a2
            if df == 0.0:
                break
            dz = f / df
            z -= dz
            if abs(dz) <= 1e-16 * max(1.0, abs(z)):
                break
        if z > Bs:
            out.append(z)
    return out


def _cbrt(x: float) -> float:
    return math.copysign(abs(x) ** (1.0 / 3.0), x)


class CubicEOS:
    """Two-parameter cubic EOS for an N-component mixture.

    Parameters
    ----------
    names : component names (length N)
    Tc, Pc, w, Mw : critical temperature [K], critical pressure [bar],
        acentric factor [-], molar mass [g/mol]; sequences of length N
    alpha_func : callable alpha(T, k, Tc) -> array of length N
    alpha_params : parameters in the shape alpha_func expects
    kij : N x N symmetric matrix, or a scalar for a binary
    c1, c2 : cubic constants (Peng-Robinson by default)

    The object is treated as immutable: its temperature-dependent terms are
    cached, so parameters must not be changed after construction.
    """

    def __init__(self, names, Tc, Pc, w, Mw, alpha_func, alpha_params, kij,
                 c1: float = C1, c2: float = C2):
        self.names = tuple(names)
        self.Tc = np.asarray(Tc, dtype=float)
        self.Pc = np.asarray(Pc, dtype=float)
        self.w = np.asarray(w, dtype=float)
        self.Mw = np.asarray(Mw, dtype=float)
        self.nc = len(self.Tc)
        self.alpha_func = alpha_func
        self.k = np.array(alpha_params, ndmin=1)
        K = np.asarray(kij, dtype=float)
        if K.ndim == 0:
            if self.nc != 2:
                raise ValueError("a scalar k_ij is only meaningful for a binary")
            K = np.array([[0.0, float(K)], [float(K), 0.0]])
        if K.shape != (self.nc, self.nc) or not np.allclose(K, K.T):
            raise ValueError("kij must be a symmetric N x N matrix")
        self.Kij = K
        self.c1, self.c2 = float(c1), float(c2)
        self.oma, self.omb = (OMEGA_A, OMEGA_B) if (c1, c2) == (C1, C2) else cubic_omegas(c1, c2)
        self.b = self.omb * R * self.Tc / self.Pc
        self._tcache = None      # (T, RT, a_ij): the T-dependent terms, reused per temperature

    # ------------------------------------------------------------ pure + mixing

    def a_pure(self, T: float) -> np.ndarray:
        """Pure-component attraction parameters a_i(T) [bar cm6/mol2]."""
        alpha = self.alpha_func(T, self.k, self.Tc)
        return self.oma * (R * self.Tc) ** 2 * alpha / self.Pc

    def _terms(self, T: float):
        """(T, RT, a_ij) with a_ij = sqrt(a_i a_j)(1 - k_ij), cached for the last T."""
        c = self._tcache
        if c is not None and c[0] == T:
            return c
        ai = self.a_pure(T)
        aij = np.sqrt((ai[:, None] * ai[None, :])) * (1.0 - self.Kij)
        c = (T, R * T, aij)
        self._tcache = c
        return c

    def mix(self, X, T: float):
        """Mixture parameters of composition X: D = sum_ij x_i x_j a_ij
        [bar cm6/mol2], B = sum_i x_i b_i [cm3/mol], and the vector
        sum_j x_j a_ij."""
        _, _, aij = self._terms(T)
        X = np.asarray(X, dtype=float)
        sum_xa = aij @ X
        return float(X @ sum_xa), float(self.b @ X), sum_xa

    def _reduced(self, X, T: float, P: float):
        """Reduced parameters of composition X at (T, P): A = D P/(RT)^2,
        B* = B P/RT, b_i/B, the ln phi mixing term 2 sum_j x_j a_ij / D - b_i/B,
        and RT."""
        if not P > 0.0 or not math.isfinite(P):
            raise ValueError(f"cubic EOS: pressure must be positive and finite, got {P}")
        D, B, sum_xa = self.mix(X, T)
        RT = R * T
        bratio = self.b / B
        return D * P / (RT * RT), B * P / RT, bratio, 2.0 * sum_xa / D - bratio, RT

    def _ln_phi_at(self, Z: float, A: float, Bs: float, bratio, w):
        """ln phi of every component on the root Z (see ln_phi)."""
        c1, c2 = self.c1, self.c2
        common = A / (Bs * (c2 - c1)) * math.log((Z + c2 * Bs) / (Z + c1 * Bs))
        return bratio * (Z - 1.0) - math.log(Z - Bs) - common * w

    # ------------------------------------------------------------ cubic roots

    def z_roots(self, X, T: float, P: float) -> np.ndarray:
        """Admissible roots Z > B* of the Z-cubic for composition X at (T, P)."""
        D, B, _ = self.mix(X, T)
        RT = R * T
        return np.array(admissible_roots(D * P / (RT * RT), B * P / RT, self.c1, self.c2))

    @staticmethod
    def _pick(roots, state: str) -> float:
        """The liquid ('L', smallest) or vapour ('V', largest) root."""
        if len(roots) == 0:
            raise ValueError("cubic EOS: no admissible real root (all Z <= B*)")
        if state == "L":
            return float(min(roots))
        if state == "V":
            return float(max(roots))
        raise ValueError("state must be 'L' or 'V'")

    # ------------------------------------------------------------ properties

    def volume(self, X, T: float, P: float, state: str) -> float:
        """Molar volume [cm3/mol]."""
        D, B, _ = self.mix(X, T)
        RT = R * T
        Z = self._pick(admissible_roots(D * P / (RT * RT), B * P / RT, self.c1, self.c2), state)
        return RT * Z / P

    def density(self, X, T: float, P: float, state: str) -> float:
        """Molar density [mol/cm3]."""
        return 1.0 / self.volume(X, T, P, state)

    def ln_phi(self, X, T: float, P: float, state: str):
        """ln(fugacity coefficient) of each component, and the molar volume.

        ln phi_i = (b_i/B)(Z-1) - ln(Z-B*)
                   - A/(B*(c2-c1)) * (2 sum_j x_j a_ij / D - b_i/B)
                     * ln((Z + c2 B*)/(Z + c1 B*))
        """
        A, Bs, bratio, w, RT = self._reduced(X, T, P)
        Z = self._pick(admissible_roots(A, Bs, self.c1, self.c2), state)
        return self._ln_phi_at(Z, A, Bs, bratio, w), RT * Z / P

    def ln_phi_stable(self, X, T: float, P: float):
        """ln phi on the stable root of composition X: the root with the lower
        molar Gibbs energy g = sum x (ln x + ln phi). sum x ln x is the same for
        both roots, so sum x ln phi decides. With one admissible root, that root."""
        A, Bs, bratio, w, _ = self._reduced(X, T, P)
        roots = admissible_roots(A, Bs, self.c1, self.c2)
        if len(roots) == 0:
            raise ValueError("cubic EOS: no admissible real root (all Z <= B*)")
        Xa = np.asarray(X, dtype=float)
        best = None
        zl, zv = min(roots), max(roots)
        for Z in ((zl,) if zl == zv else (zl, zv)):      # liquid first: it wins a tie
            lnphi = self._ln_phi_at(Z, A, Bs, bratio, w)
            gX = float(Xa @ lnphi)
            if best is None or gX < best[0]:
                best = (gX, lnphi)
        return best[1]

    def ln_phi_derivs(self, n, T: float, P: float, state: str):
        """ln phi and its analytic derivatives at mole numbers n (any total).

        Returns (lnphi, v, dlnphi_dP, dlnphi_dn): v is the molar volume
        [cm3/mol], dlnphi_dP [1/bar] a vector, dlnphi_dn[i, j] =
        d ln phi_i / d n_j at constant T, P (a symmetric N x N matrix; ln phi
        is homogeneous of degree 0 in n, so dlnphi_dn @ n = 0).

        From the reduced residual Helmholtz energy of a two-parameter cubic
        (Michelsen & Mollerup 2007, ch. 3):
            F = -n g(V, B) - (D / T) f(V, B),  g = ln(1 - B/V),
            f = ln((V + c1 B)/(V + c2 B)) / (R B (c1 - c2)),
        with B = sum n_i b_i and D = sum n_i n_j a_ij (totals, not molar).
        """
        n = np.asarray(n, dtype=float)
        nt = float(n.sum())
        lnphi, v = self.ln_phi(n / nt, T, P, state)
        _, RT, aij = self._terms(T)
        c1, c2 = self.c1, self.c2
        V = nt * v
        Bi = self.b
        B = float(Bi @ n)
        Di = 2.0 * (aij @ n)
        D = 0.5 * float(n @ Di)
        VmB = V - B
        V1, V2 = V + c1 * B, V + c2 * B
        # g, f and their derivatives
        g_V = B / (V * VmB)
        g_B = -1.0 / VmB
        g_VV = 1.0 / V ** 2 - 1.0 / VmB ** 2
        g_BV = 1.0 / VmB ** 2
        g_BB = -1.0 / VmB ** 2
        f = math.log(V1 / V2) / (R * B * (c1 - c2))
        f_V = -1.0 / (R * V1 * V2)
        f_B = -(f + V * f_V) / B
        f_VV = (1.0 / V2 ** 2 - 1.0 / V1 ** 2) / (R * B * (c1 - c2))
        f_BV = -(2.0 * f_V + V * f_VV) / B
        f_BB = -(2.0 * f_B + V * f_BV) / B
        # F and its derivatives in (n, V, B, D)
        F_nV, F_nB = -g_V, -g_B
        F_VV = -nt * g_VV - D / T * f_VV
        F_BV = -nt * g_BV - D / T * f_BV
        F_BB = -nt * g_BB - D / T * f_BB
        F_B = -nt * g_B - D / T * f_B
        F_D = -f / T
        F_DV = -f_V / T
        F_BD = -f_B / T
        # second derivatives of F in mole numbers and volume
        F_ij = (F_nB * (Bi[:, None] + Bi[None, :]) + F_BD * ((Bi[:, None] * Di[None, :]) + (Di[:, None] * Bi[None, :]))
                + F_BB * (Bi[:, None] * Bi[None, :]) + F_D * 2.0 * aij)
        F_iV = F_nV + F_BV * Bi + F_DV * Di
        dPdV = -RT * F_VV - nt * RT / V ** 2
        dPdn = -RT * F_iV + RT / V
        dlnphi_dn = F_ij + 1.0 / nt + (dPdn[:, None] * dPdn[None, :]) / (RT * dPdV)
        vbar = -dPdn / dPdV
        dlnphi_dP = vbar / RT - 1.0 / P
        return lnphi, v, dlnphi_dP, dlnphi_dn


def make_cubic_mixture(names, alpha_name: str, kij=None, c1: float = C1, c2: float = C2) -> CubicEOS:
    """Build an N-component EOS from the property tables in src/components.py.

    `kij` is an N x N symmetric matrix (zeros if omitted); for a binary a
    scalar is also accepted.
    """
    from .components import PROPERTIES, ALPHA_FUNCTIONS
    names = tuple(names)
    props = [PROPERTIES[n] for n in names]
    entry = ALPHA_FUNCTIONS[alpha_name]
    params = [entry["params"][n] for n in names]
    if kij is None:
        kij = np.zeros((len(names), len(names)))
    return CubicEOS(
        names=names,
        Tc=[p["Tc"] for p in props],
        Pc=[p["Pc"] for p in props],
        w=[p["w"] for p in props],
        Mw=[p["Mw"] for p in props],
        alpha_func=entry["func"],
        alpha_params=params,
        kij=kij,
        c1=c1, c2=c2,
    )


def make_pr_binary(comp1: str, comp2: str, alpha_name: str, kij: float = 0.0) -> CubicEOS:
    """Peng-Robinson binary (the N = 2 case of make_cubic_mixture)."""
    return make_cubic_mixture((comp1, comp2), alpha_name, kij)
