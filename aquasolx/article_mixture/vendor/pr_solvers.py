"""Phase-equilibrium solvers for N-component cubic-EOS mixtures.

Methods follow Michelsen & Mollerup, "Thermodynamic Models: Fundamentals &
Computational Aspects" (2nd ed., 2007): Wilson K-values, tangent-plane-
distance (TPD) stability analysis, Rachford-Rice, successive substitution
with step-size acceleration (Jex et al., SPE J. 2024), and Newton on the
saturation equations with an analytic Jacobian.

Every routine works for any number of components. Tolerances and iteration
budgets are the module parameters below.

Robustness rules:
  - a saturation (bubble or dew) root is accepted only if it is exact (the
    full equation system is solved to SAT_ACCEPT) and the residual changes
    sign across it, so a tangency is never returned as a root;
  - of several saturation roots, the one nearest the pressure guess is
    returned (the "nearest-root rule");
  - a point fails only when no acceptable root exists in SCAN_P_RANGE;
  - a flash that ends single-phase or trivial restarts from a stability-test
    trial phase.

Entry points: flash, bubblePy, dewPx, tpd_stability. flash / bubblePy /
dewPx take (phase guess, pressure guess, fixed composition, T, eos), the
call order of phasepy.
Units: T in K, P in bar.
"""

from __future__ import annotations

import contextlib
from types import SimpleNamespace

import numpy as np
from scipy.optimize import brentq, root

from . import pr_tracer
from .pr_eos import WILSON_A, CubicEOS, _eye, is_new_root

# --------------------------------------------------------------------------- parameters
# Numerics-based defaults (not tuned on any data set).

TRIVIAL_K = 1e-4          # max |K_i - 1| below this: trivial (identical-phase) solution
DG_TOL = 1e-10            # a split must lower the Gibbs energy by more than this [RT per mole]
                          # (CGR.03d, ruling D46 Q1); smaller changes are ties
TPD_TOL = DG_TOL          # tm* below -TPD_TOL: the feed is unstable (CGR.03d: was 1e-8)
JEX_M_MAX = 10.0          # Jex et al. (2024): largest step multiplier
JEX_STEP_MAX = 5.0        # largest single step in a log variable

FLASH_SSI_MAX = 1000      # substitution steps (stops at convergence)
FLASH_TOL = 1e-24         # on sum((d lnK)^2) between steps: converged to machine precision
FLASH_OK = 1e-12          # a split is accepted if its fugacity residual (squared) is below this
FLASH_CONV = 1e-20        # above this residual (squared, stable roots) the Gibbs Newton takes over:
                          # near a critical point substitution stalls and a residual of 1e-12
                          # can leave the phases 1e-3 off (CGR.03d A0)
GIBBS_NEWTON_MAX = 60     # second-order steps (flash and TPD); quadratic convergence needs few

SAT_TOL = 1e-8            # outer residual |sum(x K) - 1| (bubble) or |sum(y / K) - 1| (dew)
SAT_EXACT = 1e-12         # the final answer is refined to this residual
SAT_ACCEPT = 1e-10        # a saturation root is accepted only if exact: full system (or a
                          # sign-change bracket) solved to this. A small |f| alone is not a
                          # root: on a near-trivial branch f is second order in ln K and can
                          # be ~1e-9 at a tangency with no root.
NEWTON_MAX = 50           # Newton steps on (ln K, ln P)
NEWTON_KSTEP = 2.0        # largest Newton step in any ln K
CROSS_DLNP = 1e-6         # a root must change the sign of f between ln P -+ this (else: tangency)
SAT_OUTER_MAX = 10        # local outer steps on ln P from the pressure guess
SAT_OUTER_MAX_SAFE = 40   # total outer steps once a sign-change bracket exists
SAT_STEP_MAX = 0.5        # largest outer step in ln P (a factor e^0.5)
INNER_MAX = 5000          # inner substitutions (stop at convergence)
INNER_TOL_SEARCH = 1e-10  # inner tolerance while the pressure search runs
INNER_TOL_EXACT = 1e-12   # inner tolerance for judging / refining the final answer
POLISH_BELOW = 1e-3       # Newton polish once the outer residual is this small
POLISH_MAX_JUMP = 0.2     # the polish may move ln P by at most this much
FLAT_SLOPE = 1e-2         # |df/dlnP| below this at a root: a twin root may be close
NEAR_GUESS = 0.05         # roots further than this (in ln P) from the guess are checked
                          # for a nearer root; two genuine saturation roots can exist
NEARER_SCAN = 8           # scan steps per side in the nearest-root search
STAB_BISECT = 60          # bisections on the stability verdict (to ~1e-12 in ln P)
BOUNDARY_MATCH = 1e-2     # the exact root must lie this close (ln P) to its stability boundary
SCAN_RATIO = 1.3          # global fallback: uniform step outward from the pressure guess (ratio).
                          # The step stays uniform: widening steps skip genuine roots.
SCAN_P_RANGE = (1e-3, 1e5)  # bar: the physical range the global fallback may search


# --------------------------------------------------------------------------- basics

def _wilson_exp(eos: CubicEOS, T: float) -> np.ndarray:
    """exp(WILSON_A (1 + w_i)(1 - Tc_i/T)), the temperature part of Wilson's K."""
    return np.exp(WILSON_A * (1.0 + eos.w) * (1.0 - eos.Tc / T))


def wilson_k(eos: CubicEOS, T: float, P: float) -> np.ndarray:
    """Wilson K-value estimate: K_i = (Pc_i/P) exp(WILSON_A (1 + w_i)(1 - Tc_i/T))."""
    return eos.Pc / P * _wilson_exp(eos, T)


def rachford_rice(K: np.ndarray, Z: np.ndarray):
    """Vapour fraction beta solving sum z_i (K_i - 1)/(1 + beta (K_i - 1)) = 0.

    Returns (beta, singlephase). beta is clipped to [0, 1]: beta = 0 means the
    feed is a single liquid, beta = 1 a single vapour.
    """
    Km1 = K - 1.0
    if float(np.sum(Z * Km1)) <= 0.0:
        return 0.0, True
    if float(np.sum(Z * Km1 / K)) >= 0.0:
        return 1.0, True
    # With every K_i > 0 the asymptotes 1/(1 - K_i) lie outside [0, 1]: the
    # root is bracketed by [0, 1] (the two tests above exclude the ends).
    lo, hi = 0.0, 1.0
    beta = 0.5
    for _ in range(100):                      # safeguarded Newton inside the bracket
        d = 1.0 + beta * Km1
        g = float(np.sum(Z * Km1 / d))
        dg = -float(np.sum(Z * Km1 * Km1 / (d * d)))
        if g > 0:
            lo = beta
        else:
            hi = beta
        new = beta - g / dg if dg != 0.0 else 0.5 * (lo + hi)
        if not (lo < new < hi):
            new = 0.5 * (lo + hi)
        if abs(new - beta) < 1e-15:
            beta = new
            break
        beta = new
    return beta, False


def phase_split(beta: float, K: np.ndarray, Z: np.ndarray):
    """Liquid X and vapour Y of feed Z at vapour fraction beta (normalized)."""
    X = Z / (1.0 + beta * (K - 1.0))
    Y = K * X
    return X / X.sum(), Y / Y.sum()


def _norm(v) -> np.ndarray:
    v = np.asarray(v, dtype=float)
    return v / v.sum()


def _trivial(lnK) -> bool:
    return float(np.abs(np.exp(lnK) - 1.0).max()) < TRIVIAL_K


def _trivial_split(X, Y) -> bool:
    """Identical phases by composition, over the components present in either phase
    (an absent component has no K-value)."""
    a = (X > 0.0) | (Y > 0.0)
    return _trivial(np.log(Y[a] / np.maximum(X[a], 1e-300)))


def _lnk(eos: CubicEOS, X, Y, T, P):
    """ln K = ln phi_L(X) - ln phi_V(Y), and the two molar volumes."""
    lpl, vl = eos.ln_phi(X, T, P, "L")
    lpv, vv = eos.ln_phi(Y, T, P, "V")
    return lpl - lpv, vl, vv


# --------------------------------------------------------------------------- Gibbs energy
# Every Gibbs quantity below puts each phase on its STABLE root (the lower Gibbs
# energy), the root a Gibbs minimum uses.

def _stable_state(eos: CubicEOS, w, T, P) -> str:
    """"L" or "V": the root of composition w with the lower Gibbs energy (the
    liquid root wins a tie, as in CubicEOS.ln_phi_stable)."""
    roots = eos.z_roots(w, T, P)
    if len(roots) < 2:
        return "L"
    gl = float(w @ eos.ln_phi(w, T, P, "L")[0])
    gv = float(w @ eos.ln_phi(w, T, P, "V")[0])
    return "L" if gl <= gv else "V"


def _mu(eos: CubicEOS, w, T, P) -> np.ndarray:
    """ln f_i / P = ln w_i + ln phi_i(w) on the stable root (chemical potential / RT + const).
    An absent component (w_i = 0) gets -inf; callers mask it."""
    with np.errstate(divide="ignore"):
        return np.log(w) + eos.ln_phi_stable(w, T, P)


def _split_dg(eos: CubicEOS, Z, X, Y, beta, T, P) -> float:
    """Gibbs change of the split (X, Y, vapour fraction beta) of feed Z, in RT per
    mole of feed: beta Y.(mu(Y) - mu(Z)) + (1 - beta) X.(mu(X) - mu(Z)). Written as
    differences, so round-off stays far below DG_TOL. Components absent from the
    feed are left out (they are absent from both phases); Z is normalised."""
    Z = np.asarray(Z, dtype=float)
    a = Z > 0.0
    Z = Z / Z.sum()
    mz = _mu(eos, Z, T, P)[a]
    my, mx = _mu(eos, Y, T, P)[a], _mu(eos, X, T, P)[a]
    return float(beta * (Y[a] @ (my - mz)) + (1.0 - beta) * (X[a] @ (mx - mz)))


def _stable_residual(eos: CubicEOS, X, Y, T, P) -> float:
    """Squared fugacity residual of the split on stable roots (components absent
    from both phases left out)."""
    a = (X > 0.0) | (Y > 0.0)
    with np.errstate(invalid="ignore"):
        g = (_mu(eos, Y, T, P) - _mu(eos, X, T, P))[a]
    return float(g @ g)


def _feed_stability(eos: CubicEOS, Z, T, P):
    """TPD stability test of feed Z on its STABLE root (the lower Gibbs energy):
    (unstable, tm*, trial W). A test from the other root compares against a
    higher-Gibbs reference and reports spurious instability (CGR.03d review F4)."""
    Z = np.asarray(Z, dtype=float)
    gl = float(Z @ eos.ln_phi(Z, T, P, "L")[0])
    gv = float(Z @ eos.ln_phi(Z, T, P, "V")[0])
    return tpd_stability(eos, Z, T, P, "L" if gl <= gv else "V")


def _dlnf_dn(eos: CubicEOS, n, T, P) -> np.ndarray:
    """d ln f_i / d n_j at mole numbers n, on the stable root of n / sum(n). Rows
    and columns of absent components (n_i = 0) are not meaningful; callers drop them."""
    nt = float(n.sum())
    _, _, _, dphi = eos.ln_phi_derivs(n, T, P, _stable_state(eos, n / nt, T, P))
    with np.errstate(divide="ignore"):
        return np.diag(1.0 / n) - 1.0 / nt + dphi


def _newton_dir(H, g) -> np.ndarray:
    """-H^-1 g, with eigenvalues of H floored to keep a descent direction."""
    w, Q = np.linalg.eigh(0.5 * (H + H.T))
    floor = max(1e-12 * float(np.abs(w).max()), 1e-300)
    w = np.where(w > floor, w, np.maximum(np.abs(w), floor))
    return -(Q @ ((Q.T @ g) / w))


def _gibbs_newton(eos: CubicEOS, Z, v, T, P):
    """Second-order minimisation of the Gibbs energy of a two-phase split, in the
    vapour mole numbers v (liquid l = Z - v), after Michelsen & Mollerup (2007,
    ch. 10). Gradient mu(y) - mu(x); Hessian d ln f/dn of both phases (analytic,
    `ln_phi_derivs`); a line search on the Gibbs change keeps every step downhill,
    and near convergence (changes below round-off) on the gradient norm. Returns a
    flash namespace, or None if the phases merge or the EOS fails."""
    Z = np.asarray(Z, dtype=float)
    scale = Z.sum()
    Z = Z / scale                                         # per mole of feed (review F5)
    a = Z > 0.0                                           # absent components stay absent (F2)
    v = np.where(a, np.asarray(v, dtype=float) / scale, 0.0)

    def state(v):
        l = Z - v
        if not (np.all(v[a] > 0.0) and np.all(l[a] > 0.0)):
            raise ValueError("Gibbs Newton: a phase amount left (0, z)")
        x, y = l / l.sum(), v / v.sum()
        g = np.where(a, _mu(eos, y, T, P) - _mu(eos, x, T, P), 0.0)
        return x, y, g, _split_dg(eos, Z, x, y, float(v.sum()), T, P)

    try:
        x, y, g, dg = state(v)
        for it in range(1, GIBBS_NEWTON_MAX + 1):
            err = float(g @ g)
            if err < FLASH_TOL:
                break
            if float(np.abs(np.log(y[a] / x[a])).max()) < 1e-10:
                return None                                   # the phases merged
            H = (_dlnf_dn(eos, v, T, P) + _dlnf_dn(eos, Z - v, T, P))[np.ix_(a, a)]
            s = np.zeros_like(v)
            s[a] = _newton_dir(H, g[a])
            t = 1.0                                           # stay inside 0 < v < Z
            for i in np.flatnonzero(a):
                if s[i] < 0.0:
                    t = min(t, 0.9 * v[i] / -s[i])
                elif s[i] > 0.0:
                    t = min(t, 0.9 * (Z[i] - v[i]) / s[i])
            slope = float(g @ s)
            for _ in range(60):
                vn = v + t * s
                xn, yn, gn, dgn = state(vn)
                if dgn <= dg + 1e-4 * t * slope:
                    break
                if abs(dgn - dg) <= 1e-14 and float(gn @ gn) < err:
                    break                                     # below round-off in G: judge by the gradient
                t *= 0.5
            else:
                break
            v, x, y, g, dg = vn, xn, yn, gn, dgn
    except (ValueError, np.linalg.LinAlgError, FloatingPointError):
        return None
    beta = float(v.sum())
    if not (0.0 < beta < 1.0):
        return None
    return SimpleNamespace(T=T, P=P, beta=beta, error=float(g @ g), iter=it, X=x, Y=y, dg=dg)


def _flash_from_trial(eos: CubicEOS, Z, W, T, P):
    """Gibbs Newton started from a stability trial phase W (tm* < 0): a small
    amount of W is taken out of the feed. To first order that lowers G by
    beta tm*, so the downhill Newton cannot return to the trivial solution."""
    Z = np.asarray(Z, dtype=float)
    a = Z > 0.0
    W = _norm(np.where(a, W, 0.0))
    if not np.all(W[a] > 0.0):
        return None
    cap = float(np.min(Z[a] / W[a]))
    for frac in (0.5, 0.1, 1e-2, 1e-3):
        b = frac * min(1.0, cap)
        l = Z - b * W
        try:
            if _split_dg(eos, Z, l / l.sum(), W, b, T, P) < 0.0:
                return _gibbs_newton(eos, Z, b * W, T, P)
        except ValueError:
            return None
    return None


class _Jex:
    """Step-size acceleration of successive substitution (Jex et al., SPE J.
    2024, Eq. 12-13), generic for any number of unknowns.

    For a substitution x_{k+1} = x_k - g_k (g = residual in a log variable),
    the accelerated step is x_{k+1} = x_k - m_k g_k with
    m_k = |g_{k-1}.g_{k-1} / g_{k-1}.(g_{k-1} - g_k)| m_{k-1}, clipped to
    [1, JEX_M_MAX]. m = 1 is plain substitution.
    """

    __slots__ = ("m", "g_prev")

    def __init__(self):
        self.m = 1.0
        self.g_prev = None

    def step(self, g):
        if self.g_prev is not None:
            den = float(self.g_prev @ (self.g_prev - g))
            if den != 0.0 and np.isfinite(den):
                self.m = min(max(abs(float(self.g_prev @ self.g_prev) / den * self.m), 1.0), JEX_M_MAX)
            else:
                self.m = 1.0
        self.g_prev = g.copy()
        return -(self.m * g).clip(-JEX_STEP_MAX, JEX_STEP_MAX)


# --------------------------------------------------------------------------- stability

NEAR_PURE = 1e-3          # total amount of the other components in a near-pure seed


def _seeds_composition(nc: int):
    """Near-pure compositions of every component, and the equimolar one."""
    out = []
    for i in range(nc):
        w = np.full(nc, NEAR_PURE / max(nc - 1, 1))
        w[i] = 1.0 - NEAR_PURE
        out.append(w / w.sum())
    out.append(np.full(nc, 1.0 / nc))
    return out


def tpd_stability(eos: CubicEOS, Z, T: float, P: float, state: str = "L",
                  max_iter: int = 500, tol: float = 1e-12):
    """Michelsen TPD stability test of feed Z (any number of components).

    Trial phases start from Wilson (vapour-like Z*K, liquid-like Z/K) and from
    near-pure compositions of every component; each trial phase is evaluated
    on its stable root. Returns (unstable, best_tm, trial_W): the feed is
    unstable (two phases exist) if a non-trivial stationary point has
    tm < -TPD_TOL. `state` picks the feed root for d_i = ln z_i + ln phi_i(z).

    tm is the tangent-plane distance of the normalised trial w itself,
    tm* = sum w (ln w + ln phi(w) - d) (at a stationary point, -ln sum W), never
    1 - sum W of an unconverged iterate: near a critical point substitution
    stalls, and that number can be -1e-4 at a stable feed (CGR.03d A0). A trial
    left unconverged at max_iter is finished by `_tpd_newton`.
    """
    Z = np.asarray(Z, dtype=float)
    lnphi_z, _ = eos.ln_phi(Z, T, P, state)
    d = np.log(Z) + lnphi_z
    K = wilson_k(eos, T, P)
    starts = [Z * K, Z / K] + _seeds_composition(len(Z))
    best_tm, best_W = np.inf, None
    for W0 in starts:
        lnW = np.log(_norm(W0))
        jex = _Jex()
        done = False
        for it in range(max_iter):
            w = np.exp(lnW)
            wn = w / w.sum()
            if it > 0 and float(np.abs(wn - Z).max()) < 1e-7:
                done = True
                break                             # collapsing onto the feed: trivial (judged below)
            try:
                g = lnW - (d - eos.ln_phi_stable(wn, T, P))
            except ValueError:
                done = True
                break
            if float(np.abs(g).max()) < tol:
                lnW = lnW - g
                done = True
                break
            lnW = lnW + jex.step(g)
        if not done:
            lnW = _tpd_newton(eos, lnW, d, Z, T, P, tol)
        Wn = _norm(np.exp(lnW))
        if np.abs(Wn - Z).max() < 1e-6:
            continue                              # converged back to the feed: trivial
        try:
            tm = float(Wn @ (np.log(Wn) + eos.ln_phi_stable(Wn, T, P) - d))
        except ValueError:
            continue
        if tm < best_tm:
            best_tm, best_W = tm, Wn
    return (best_tm < -TPD_TOL), best_tm, best_W


def _tpd_newton(eos: CubicEOS, lnW, d, Z, T, P, tol):
    """Second-order minimisation of the tangent-plane distance
    tm(W) = 1 + sum W (ln W + ln phi(w) - d - 1) in Michelsen's variables
    alpha = 2 sqrt(W): gradient sqrt(W) r with r = ln W + ln phi(w) - d, Hessian
    I (1 + r/2) + sqrt(W W^T) d ln phi/dn (analytic, stable root), a line search
    on tm. Starts from a trial substitution left unconverged; returns ln W (the
    start if the EOS fails)."""
    W = np.exp(lnW)

    def parts(W):
        w = W / W.sum()
        r = np.log(W) + eos.ln_phi_stable(w, T, P) - d
        return r, 1.0 + float(W @ (r - 1.0))

    try:
        r, tm = parts(W)
        for _ in range(GIBBS_NEWTON_MAX):
            if float(np.abs(r).max()) < tol:
                break
            if float(np.abs(_norm(W) - Z).max()) < 1e-7:
                break                                         # collapsing onto the feed
            s = np.sqrt(W)
            g = s * r
            _, _, _, dphi = eos.ln_phi_derivs(W, T, P, _stable_state(eos, _norm(W), T, P))
            H = np.diag(1.0 + 0.5 * r) + np.outer(s, s) * dphi
            da = _newton_dir(H, g)
            a = 2.0 * s
            t = 1.0
            neg = da < 0.0
            if np.any(neg):                                   # keep alpha > 0
                t = min(t, 0.9 * float(np.min(a[neg] / -da[neg])))
            slope = float(g @ da)
            for _ in range(60):
                Wn = 0.25 * (a + t * da) ** 2
                rn, tmn = parts(Wn)
                if tmn <= tm + 1e-4 * t * slope:
                    break
                if abs(tmn - tm) <= 1e-14 and float(np.abs(rn).max()) < float(np.abs(r).max()):
                    break
                t *= 0.5
            else:
                break
            W, r, tm = Wn, rn, tmn
    except (ValueError, np.linalg.LinAlgError, FloatingPointError):
        return lnW
    return np.log(W)


# --------------------------------------------------------------------------- PT flash

def flash(x_guess, y_guess, equilibrium, Z, T, P, eos: CubicEOS, full_output=True, **_):
    """Two-phase PT flash (L-V) of feed Z, any number of components.

    First from the given phase guesses; if that ends single-phase or
    trivial, a TPD stability test decides: when the feed is unstable, the
    flash restarts from the stability trial phase. X is the liquid (the phase
    with the higher mass density). Returns a namespace with X, Y, beta
    (vapour fraction), error (squared fugacity residual) and iter. When no
    split passes the acceptance test (error <= FLASH_OK), error is inf and
    X, Y, beta are those of the first attempt.
    """
    if equilibrium != "LV":
        raise ValueError("only LV flash is implemented")
    Zf = np.asarray(Z, dtype=float)
    r = _flash_from(x_guess, y_guess, Z, T, P, eos)
    ok = _flash_split_ok(r, eos, Zf)
    if ok and r.dg < -DG_TOL:
        return _order_by_density(r, eos, T, P)         # a clear split: as before CGR.03d
    # Otherwise the stability test of the feed (on its stable root) decides. A split
    # whose Gibbs change is within the tie band (|dg| <= DG_TOL) is accepted only when
    # the test proves the feed unstable: near any phase boundary the phase amount,
    # and with it dg, is tiny while the instability is certain (CGR.03d review F1).
    # Restarts from the trial phase also catch a converged split that is not the
    # Gibbs minimum (A0, A-M2); one replaces the answer only if it lowers G by more
    # than DG_TOL.
    try:
        unstable, _, W = _feed_stability(eos, Zf, T, P)
    except ValueError:
        unstable, W = False, None
    best = r if ok and unstable else None
    if unstable:
        for make in (lambda: _flash_from(Zf, W, Z, T, P, eos),
                     lambda: _flash_from(W, Zf, Z, T, P, eos),
                     lambda: _flash_from_trial(eos, Zf, W, T, P)):
            r2 = make()
            if r2 is not None and _flash_split_ok(r2, eos, Zf) and (best is None or r2.dg < best.dg - DG_TOL):
                best = r2
    if best is not None:
        return _order_by_density(best, eos, T, P)
    r.error = np.inf                      # no accepted split: report failure
    return r


def _flash_split_ok(r, eos: CubicEOS | None = None, Z=None) -> bool:
    """A genuine split: 0 < beta < 1, non-trivial K, converged (FLASH_OK). With
    the EOS and the feed also: converged on the phases' stable roots, and the
    Gibbs energy lowered (dg < 0; r.dg is set here). `flash` then requires
    dg < -DG_TOL, or a feed the stability test proves unstable."""
    if not (0.0 < r.beta < 1.0) or not np.isfinite(r.error) or r.error > FLASH_OK:
        return False
    if _trivial_split(r.X, r.Y):
        return False
    if eos is None:
        return True
    try:
        if _stable_residual(eos, r.X, r.Y, r.T, r.P) > FLASH_OK:
            return False                  # equal fugacities only on a non-stable root
        r.dg = _split_dg(eos, np.asarray(Z, dtype=float), r.X, r.Y, r.beta, r.T, r.P)
    except ValueError:
        return False
    return r.dg < 0.0


def _order_by_density(r, eos: CubicEOS, T, P):
    """Make X the liquid and Y the vapour, by MASS density. Molar density is
    not a phase label: at cold, high-pressure states an H2-rich phase can
    have the higher molar density but has the lower mass density."""
    try:
        rho_x = eos.density(r.X, T, P, "L") * float(r.X @ eos.Mw)
        rho_y = eos.density(r.Y, T, P, "V") * float(r.Y @ eos.Mw)
    except ValueError:
        return r
    if rho_x < rho_y:
        r.X, r.Y = r.Y, r.X
        r.beta = 1.0 - r.beta
    return r


def _flash_from(x_guess, y_guess, Z, T, P, eos: CubicEOS):
    """Successive substitution on ln K with Jex acceleration and Rachford-Rice,
    then a Newton polish (scipy `root`, hybr) on ln K. `error` is the squared
    fugacity residual at the returned state; beta is 0 or 1 when the feed
    does not split (the caller rejects it)."""
    Z = np.asarray(Z, dtype=float)
    X, Y = _norm(x_guess), _norm(y_guess)
    lnK, _, _ = _lnk(eos, X, Y, T, P)
    single = False
    err = np.inf
    jex = _Jex()
    for it in range(1, FLASH_SSI_MAX + 1):
        beta, single = rachford_rice(np.exp(lnK), Z)
        if single:
            break
        X, Y = phase_split(beta, np.exp(lnK), Z)
        try:
            new, _, _ = _lnk(eos, X, Y, T, P)
        except ValueError:
            break
        g = lnK - new
        err = float(g @ g)
        if err < FLASH_TOL:
            lnK = new
            break
        lnK = lnK + jex.step(g)

    def residual(lk):
        K = np.exp(lk)
        b, _ = rachford_rice(K, Z)
        x, y = phase_split(b, K, Z)
        return lk - _lnk(eos, x, y, T, P)[0]

    if not single and err > FLASH_TOL:
        try:
            sol = root(residual, lnK, method="hybr", options={"xtol": 1e-14})
            if np.all(np.isfinite(sol.x)) and float(np.sum(residual(sol.x) ** 2)) < err:
                lnK = sol.x
        except ValueError:
            pass
    K = np.exp(lnK)
    beta, single = rachford_rice(K, Z)
    X, Y = phase_split(beta, K, Z)
    try:
        err = float(np.sum(residual(lnK) ** 2))
    except ValueError:
        err = np.inf
    if beta == 1.0:
        X = Y.copy()
    elif beta == 0.0:
        Y = X.copy()
    out = SimpleNamespace(T=T, P=P, beta=beta, error=err, iter=it, X=X, Y=Y)
    if 0.0 < beta < 1.0 and not _trivial_split(X, Y):
        # Substitution converges at a rate near 1 close to a critical point: when it
        # (and the polish) leave the split short of FLASH_CONV on stable roots, a
        # second-order Gibbs minimisation finishes it (CGR.03d A0, A-M1).
        try:
            es = _stable_residual(eos, X, Y, T, P)
        except ValueError:
            es = np.inf
        if es > FLASH_CONV:
            n = _gibbs_newton(eos, Z, beta * Y, T, P)
            if n is not None and n.error < es:
                return n
    return out


# --------------------------------------------------------------------------- bubble / dew
#
# Local scheme: Newton/secant on ln P from the pressure guess, over an inner
# loop that converges the incipient phase by substitution (Jex-accelerated)
# at fixed P. The fixed phase's ln phi depends only on P, so it is computed
# once per pressure. A sign-change bracket safeguards the outer steps; the
# final answer is judged on a fully converged inner loop, refined by Brent,
# and moved to the non-trivial root nearest the pressure guess.

def _sat_checks(name, P, K, error, T):
    """Acceptance rules for a saturation root (raise ValueError = failure).
    Two phases are identical only if their compositions are (all |K - 1| <
    TRIVIAL_K). Close molar volumes are not a criterion: at cold,
    high-pressure states an H2-rich phase can be as dense per mole as the
    liquid while its composition differs strongly."""
    if not np.isfinite(P) or P <= 0:
        raise ValueError(f"{name}: non-positive or non-finite pressure at T={T}")
    if float(np.abs(K - 1.0).max()) < TRIVIAL_K:
        raise ValueError(f"{name}: trivial solution (K ~ 1) at T={T}")
    if error > 1e-4:
        raise ValueError(f"{name}: failed to converge (error={error:.4g}) at T={T}")


def _inner(eos, T, P, fixed, trial, kind, max_iter=None, tol=None):
    """Converge the incipient phase at fixed T, P by substitution with Jex
    acceleration.

    kind 'bubble': fixed = liquid x, trial = vapour y;  f = sum(x K) - 1.
    kind 'dew':    fixed = vapour y, trial = liquid x;  f = sum(y / K) - 1.
    Tolerance: tol if given and max_iter is not; INNER_TOL_EXACT otherwise
    (an explicit iteration budget always judges at the exact tolerance).
    Returns f, trial, lnK, vl, vv.
    """
    n = INNER_MAX if max_iter is None else max_iter
    tol = INNER_TOL_EXACT if (tol is None or max_iter is not None) else tol
    fixed = np.asarray(fixed, dtype=float)
    t = _norm(trial)
    bubble = kind == "bubble"
    lp_fixed, v_fixed = eos.ln_phi(fixed, T, P, "L" if bubble else "V")
    ts = "V" if bubble else "L"

    def G(t_):
        # bubble: y_i = x_i K_i; dew: x_i = y_i / K_i. With lnK taken as
        # (fixed-phase ln phi) - (trial-phase ln phi) both read t_i ~ f_i exp(lnK).
        lp_t, _ = eos.ln_phi(t_, T, P, ts)
        u = fixed * np.exp(lp_fixed - lp_t)
        return u / u.sum()

    jex = _Jex()
    for it in range(1, n + 1):
        new = G(t)
        if float(np.abs(new - t).max()) < tol:
            t = new
            break
        g = np.log(t) - np.log(new)            # residual in ln(composition)
        t = _norm(np.exp(np.log(t) + jex.step(g)))
    lp_t, v_t = eos.ln_phi(t, T, P, ts)
    if bubble:
        lnK = lp_fixed - lp_t                    # ln phi_L(x) - ln phi_V(y)
        f = float(fixed @ np.exp(lnK)) - 1.0
        vl, vv = v_fixed, v_t
    else:
        lnK = lp_t - lp_fixed                    # ln phi_L(x) - ln phi_V(y)
        f = float(fixed @ np.exp(-lnK)) - 1.0
        vl, vv = v_t, v_fixed
    return f, t, lnK, vl, vv


def _seeds(eos, T, P, fixed, trial0, kind):
    """Starting compositions for the incipient phase, in order: the caller's
    guess, the Wilson estimate, near-pure compositions of every component,
    equimolar. A seed close to the fixed phase can collapse onto the trivial
    x = y branch; the others avoid that."""
    K = wilson_k(eos, T, P)
    wil = fixed * K if kind == "bubble" else fixed / K
    return [_norm(trial0), _norm(wil)] + _seeds_composition(len(fixed))


def _inner_nontrivial(eos, T, P, fixed, trial, kind, max_iter=None, tol=None):
    """_inner from `trial`; if it lands on the trivial branch, retry from the
    other seeds and return the first non-trivial result (else the trivial one)."""
    first = None
    for seed in [trial] + _seeds(eos, T, P, fixed, trial, kind)[1:]:
        try:
            res = _inner(eos, T, P, fixed, seed, kind, max_iter, tol)
        except ValueError:
            continue
        if first is None:
            first = res
        if not _trivial(res[2]):
            return res
    if first is None:
        raise ValueError("no admissible root for any seed")
    return first


# ----------------------------------------------------------- trial search
# An optimizer that evaluates many trial parameter values may skip the
# nearest-root check for them (it dominates the cost of such an evaluation)
# and keep it for its final answer. By default the check always runs.
_trial_search = False


@contextlib.contextmanager
def trial_search():
    """Skip the nearest-root check inside this block."""
    global _trial_search
    prev = _trial_search
    _trial_search = True
    try:
        yield
    finally:
        _trial_search = prev


def trial_search_active() -> bool:
    """True inside a trial_search() block."""
    return _trial_search


def _saturation(eos, T, fixed, trial0, P_guess, kind, nearest=True):
    """Saturation pressure: local Newton/secant on ln P, bracket safeguard,
    polish, exact refinement, nearest-root rule."""
    nearest = nearest and not _trial_search
    fixed = _norm(fixed)
    trial = _norm(trial0)
    P = float(P_guess)
    # Newton first, from the caller's phase guess. Its reach is that of the
    # local search below (SAT_OUTER_MAX steps of SAT_STEP_MAX in ln P). Only
    # an exact root with a sign change is taken; the nearest-root rule still
    # applies. Otherwise the substitution search below runs.
    if np.all(trial > 0) and np.all(fixed > 0):
        lnK0 = np.log(trial / fixed) if kind == "bubble" else np.log(fixed / trial)
        if not _trivial(lnK0):
            nw = _newton_sat(eos, T, fixed, kind, lnK0, P, max_jump=SAT_OUTER_MAX * SAT_STEP_MAX)
            if nw is not None:
                P, trial, lnK, vl, vv, error = nw
                if nearest:
                    nearer = _nearer_root(eos, T, fixed, trial, P, float(P_guess), kind)
                    if nearer is not None:
                        P, trial, lnK, vl, vv, error = nearer
                return P, trial, lnK, vl, vv, error, 0
    f, trial, lnK, vl, vv = _inner_nontrivial(eos, T, P, fixed, trial, kind, tol=INNER_TOL_SEARCH)
    h = 1e-4                                   # finite-difference step in ln P
    last_slope = None
    lo = hi = None
    history = [(np.log(P), f)]
    prev_pt = None
    for it in range(1, SAT_OUTER_MAX_SAFE + 1):
        if abs(f) < SAT_TOL:
            break
        if it > SAT_OUTER_MAX and lo is None:
            break
        lnp = np.log(P)
        if prev_pt is not None and prev_pt[0] != lnp and prev_pt[1] != f:
            dfdlnp = (f - prev_pt[1]) / (lnp - prev_pt[0])                    # secant
        else:
            f2 = _inner_nontrivial(eos, T, P * np.exp(h), fixed, trial, kind, tol=INNER_TOL_SEARCH)[0]
            dfdlnp = (f2 - f) / h
        last_slope = dfdlnp
        new = (lnp + float(np.clip(-f / dfdlnp, -SAT_STEP_MAX, SAT_STEP_MAX))
               if np.isfinite(dfdlnp) and dfdlnp != 0.0 else None)
        if lo is not None and (new is None or not (min(lo[0], hi[0]) < new < max(lo[0], hi[0]))):
            new = 0.5 * (lo[0] + hi[0])                                         # bisect the bracket
        if new is None:
            break
        prev_pt = (lnp, f)
        P = float(np.exp(new))
        f, trial, lnK, vl, vv = _inner_nontrivial(eos, T, P, fixed, trial, kind, tol=INNER_TOL_SEARCH)
        history.append((new, f))
        pts = sorted(history)
        for (a, fa), (b, fb) in zip(pts, pts[1:]):
            if fa * fb < 0 and (lo is None or abs(b - a) < abs(hi[0] - lo[0])):
                lo, hi = (a, fa), (b, fb)
    error = abs(f)

    exact = False
    if np.isfinite(P) and P > 0 and error < POLISH_BELOW and not _trivial(lnK):
        nw = _newton_sat(eos, T, fixed, kind, lnK, P, max_jump=POLISH_MAX_JUMP)
        if nw is not None:
            P, trial, lnK, vl, vv, error = nw
            exact = True
    if not exact and np.isfinite(P) and P > 0 and error < POLISH_BELOW:
        try:
            f, trial, lnK, vl, vv = _inner_nontrivial(eos, T, P, fixed, trial, kind, INNER_MAX)
            error = abs(f)
        except ValueError:
            pass
    if not exact and np.isfinite(P) and P > 0 and SAT_EXACT < error < POLISH_BELOW:
        refined = _refine_root(eos, T, fixed, trial, P, kind)
        if refined is not None:                        # Newton-confirmed, with a sign change
            P, trial, lnK, vl, vv, error = refined
            exact = True
    if not exact:
        error = max(error, SAT_TOL)                    # not a proven root: no caller accepts it
    if nearest and np.isfinite(P) and P > 0 and error < SAT_TOL:
        nearer = _nearer_root(eos, T, fixed, trial, P, float(P_guess), kind, last_slope)
        if nearer is not None:
            P, trial, lnK, vl, vv, error = nearer
    return P, trial, lnK, vl, vv, error, it


def _sat_system(eos, T, fixed, kind, u):
    """Saturation equations in u = (ln K_1..ln K_N, ln P) and their analytic
    Jacobian. ln K_i = ln phi_i^L(x) - ln phi_i^V(y).

    bubble (x fixed, y = x K):  g_i = ln K_i + ln phi_i^V(y) - ln phi_i^L(x),  g_N+1 = sum y - 1
    dew    (y fixed, x = y / K): same g_i,                                   g_N+1 = sum x - 1

    y (or x) is not normalized: ln phi is homogeneous of degree 0 in the
    mole numbers, and dlnphi_dn from CubicEOS.ln_phi_derivs is taken at the
    unnormalized numbers, so the Jacobian is exact.
    Returns (g, J, t_normalized, vl, vv); raises ValueError if a phase has no root.
    """
    nc = len(fixed)
    lnK, P = u[:nc], float(np.exp(u[nc]))
    J = np.zeros((nc + 1, nc + 1))
    if kind == "bubble":
        x, y = fixed, fixed * np.exp(lnK)
        lpl, vl, dpl, _ = eos.ln_phi_derivs(x, T, P, "L")
        lpv, vv, dpv, dnv = eos.ln_phi_derivs(y, T, P, "V")
        J[:nc, :nc] = _eye(nc) + dnv * y[None, :]
        J[nc, :nc] = y
        t, s = y, float(y.sum())
    else:
        y, x = fixed, fixed * np.exp(-lnK)
        lpl, vl, dpl, dnl = eos.ln_phi_derivs(x, T, P, "L")
        lpv, vv, dpv, _ = eos.ln_phi_derivs(y, T, P, "V")
        J[:nc, :nc] = _eye(nc) + dnl * x[None, :]
        J[nc, :nc] = -x
        t, s = x, float(x.sum())
    J[:nc, nc] = P * (dpv - dpl)
    g = np.empty(nc + 1)
    g[:nc] = lnK + lpv - lpl
    g[nc] = s - 1.0
    return g, J, t / s, vl, vv


def _newton_sat(eos, T, fixed, kind, lnK0, P0, max_jump=None):
    """Newton on (ln K, ln P) with the analytic Jacobian and a backtracking
    line search on |g|^2. Step limits: SAT_STEP_MAX in ln P, NEWTON_KSTEP in
    ln K (the step is scaled, not clipped per component). Aborts on collapse
    to the trivial solution or, if max_jump is given, when ln P leaves
    ln P0 +- max_jump. Returns (P, trial, lnK, vl, vv, error) with error =
    max|g| <= SAT_EXACT (or <= SAT_ACCEPT where rounding stops the line
    search), else None."""
    fixed = np.asarray(fixed, dtype=float)
    nc = len(fixed)
    u = np.hstack([np.asarray(lnK0, dtype=float), np.log(P0)])
    lnp0 = u[nc]
    try:
        g, J, t, vl, vv = _sat_system(eos, T, fixed, kind, u)
    except (ValueError, ArithmeticError):
        return None
    for _ in range(NEWTON_MAX):
        err = float(np.abs(g).max())
        if not np.isfinite(err):
            return None
        if err <= SAT_EXACT:
            break
        try:
            du = np.linalg.solve(J, -g)
        except np.linalg.LinAlgError:
            return None
        if not np.all(np.isfinite(du)):
            return None
        scale = 1.0
        if abs(du[nc]) > SAT_STEP_MAX:
            scale = SAT_STEP_MAX / abs(du[nc])
        km = float(np.abs(du[:nc]).max())
        if km * scale > NEWTON_KSTEP:
            scale = NEWTON_KSTEP / km
        du *= scale
        n0 = float(g @ g)
        lam, moved = 1.0, False
        for _ in range(12):                        # backtracking halvings
            un = u + lam * du
            try:
                gn, Jn, tn, vln, vvn = _sat_system(eos, T, fixed, kind, un)
            except (ValueError, ArithmeticError):
                lam *= 0.5
                continue
            if np.all(np.isfinite(gn)) and float(gn @ gn) < n0 * (1.0 - 1e-4 * lam):
                moved = True
                break
            lam *= 0.5
        if not moved:
            if err <= SAT_ACCEPT:
                break                                 # rounding floor reached
            return None
        u, g, J, t, vl, vv = un, gn, Jn, tn, vln, vvn
        if _trivial(u[:nc]):
            return None
        if max_jump is not None and abs(u[nc] - lnp0) > max_jump:
            return None
    err = float(np.abs(g).max())
    if err > SAT_ACCEPT or not _crosses(eos, T, fixed, kind, u):
        return None
    return float(np.exp(u[nc])), t, u[:nc].copy(), vl, vv, err


def _f_fixed_p(eos, T, fixed, kind, lnK0, lnp):
    """Saturation residual f at fixed ln P on the branch through lnK0: Newton
    on the N fugacity equations (ln P held), then f = g_N+1. None if lost."""
    nc = len(fixed)
    u = np.hstack([lnK0, lnp])
    for _ in range(30):
        try:
            g, J, _, _, _ = _sat_system(eos, T, fixed, kind, u)
        except (ValueError, ArithmeticError):
            return None
        if float(np.abs(g[:nc]).max()) <= 1e-14:
            break
        try:
            d = np.linalg.solve(J[:nc, :nc], -g[:nc])
        except np.linalg.LinAlgError:
            return None
        u[:nc] += d
        if not np.all(np.isfinite(u)) or float(np.abs(d).max()) <= 1e-15:
            break
    if float(np.abs(g[:nc]).max()) > 1e-12 or _trivial(u[:nc]):
        return None
    return float(g[nc])


def _crosses(eos, T, fixed, kind, u):
    """True if the saturation residual changes sign across the candidate
    root u (a genuine root, not a tangency where f only touches zero)."""
    nc = len(fixed)
    fm = _f_fixed_p(eos, T, fixed, kind, u[:nc].copy(), u[nc] - CROSS_DLNP)
    fp = _f_fixed_p(eos, T, fixed, kind, u[:nc].copy(), u[nc] + CROSS_DLNP)
    return fm is not None and fp is not None and fm * fp < 0.0


def _refine_root(eos, T, fixed, trial, P, kind):
    """Brent on ln P inside the nearest sign-change bracket around P. The
    residual at each pressure comes from Newton on the fugacity equations at
    fixed P (_f_fixed_p), started from the same ln K each time: one branch
    throughout, and quadratic convergence where substitution is slow (near
    critical points). Returns the 6-tuple of _saturation, or None."""
    fixed = _norm(fixed)
    try:
        lnK0 = _inner(eos, T, P, fixed, trial, kind, max_iter=200)[2]
    except ValueError:
        return None
    lnp0 = np.log(P)

    def f_at(lnp):
        return _f_fixed_p(eos, T, fixed, kind, lnK0.copy(), lnp)

    base = f_at(lnp0)
    if base is None:
        return None
    for d in (1e-4, 3e-4, 1e-3, 2e-3, 3e-3, 5e-3, 1e-2, 2e-2, 5e-2, 0.1, 0.2):
        for side in (+1, -1):
            b_ = lnp0 + side * d
            fb = f_at(b_)
            if fb is None or base * fb >= 0:
                continue

            def fz(lnp):
                v = f_at(lnp)
                if v is None:
                    raise ValueError("branch lost")
                return v
            try:
                r = brentq(fz, min(lnp0, b_), max(lnp0, b_), xtol=1e-15, rtol=1e-15, maxiter=200)
            except ValueError:
                return None
            Pn = float(np.exp(r))
            nw = _newton_sat(eos, T, fixed, kind, lnK0, Pn, max_jump=1e-3)
            return nw
    return None


def _nearer_root(eos, T, fixed, trial, P, P_guess, kind, slope=None):
    """Nearest-root rule. If root P lies far from P_guess (> NEAR_GUESS in
    ln P), or the residual is flat at P (a twin root may be close), look for a
    genuine root nearer to P_guess: first among the saturation-curve tracer's
    roots, then with the stability scan of the global fallback, limited to
    the distance of the nearest root known so far. Returns the nearer root
    (as the 6-tuple used by _saturation) or None."""
    lnp, lng = np.log(P), np.log(P_guess)
    dist = abs(lnp - lng)
    if dist < 1e-6:
        return None
    if dist <= NEAR_GUESS:
        if slope is None:
            h = 1e-5
            try:
                f_p = _inner_nontrivial(eos, T, float(np.exp(lnp + h)), fixed, trial, kind, INNER_MAX)[0]
                f_m = _inner_nontrivial(eos, T, float(np.exp(lnp - h)), fixed, trial, kind, INNER_MAX)[0]
                slope = (f_p - f_m) / (2 * h)
            except ValueError:
                return None
        if abs(slope) >= FLAT_SLOPE:
            return None
    # Candidates the stability scan cannot see: roots behind a critical point
    # or on a metastable stretch of the saturation curve (the tracer).
    best = None
    for c in _tracer_roots(eos, T, fixed, kind):
        dc = abs(np.log(c[0]) - lng)
        if dc < dist * (1.0 - 1e-9) and (best is None or dc < abs(np.log(best[0]) - lng)):
            best = c
    if best is not None:
        dist = abs(np.log(best[0]) - lng)
    found = None
    if dist >= 1e-9:                         # a candidate at the guess cannot be beaten
        found = _scan_nearest(eos, T, fixed, P_guess, kind, max_dist=dist * (1.0 - 1e-9))
    if found is None or abs(np.log(found[0]) - lng) >= dist:
        found = best
    if found is None:
        return None
    Pn, t_, lnK, err = found
    x, y = (fixed, t_) if kind == "bubble" else (t_, fixed)
    _, vl, vv = _lnk(eos, x, y, T, Pn)
    return Pn, t_, lnK, vl, vv, err


def bubblePy(y_guess, P_guess, X, T, eos: CubicEOS, full_output=True, global_fallback=True, **_):
    """Bubble pressure and incipient vapour at fixed T and liquid X.

    Local search first; if its answer fails the acceptance rules, the global
    fallback searches outward from P_guess for the nearest acceptable root.
    Raises ValueError only if no acceptable root exists in SCAN_P_RANGE.
    global_fallback=False skips the global search (fail fast). Returns a
    namespace with P, Y, X, error, iter and the phase volumes v1, v2."""
    X = _norm(X)
    P, Y, lnK, vl, vv, error, it = _saturation(eos, T, X, y_guess, P_guess, "bubble")
    try:
        if not error <= SAT_ACCEPT:
            raise ValueError(f"bubblePy: no exact root near the guess at T={T}")
        _sat_checks("bubblePy", P, np.exp(lnK), error, T)
    except ValueError:
        if not global_fallback:
            raise                       # fail fast
        found = _bracketed(eos, T, X, float(P_guess), "bubble")
        if found is None:
            raise
        P, Y, lnK, error = found
        _, vl, vv = _lnk(eos, X, Y, T, P)
        _sat_checks("bubblePy", P, np.exp(lnK), error, T)
    return SimpleNamespace(T=T, P=P, error=error, iter=it, X=X, Y=Y, v1=vl, v2=vv)


def dewPx(x_guess, P_guess, Y, T, eos: CubicEOS, full_output=True, **_):
    """Dew pressure and incipient liquid at fixed T and vapour Y.

    If the local search does not reach an acceptable root, the global
    fallback returns the acceptable root nearest to P_guess. Raises
    ValueError when no exact, non-trivial root with a positive pressure is
    found. Returns a namespace with P, X, Y, error and iter.
    """
    Y = _norm(Y)
    P, X, lnK, vl, vv, error, it = _saturation(eos, T, Y, x_guess, P_guess, "dew")
    if not (np.isfinite(P) and P > 0 and error <= SAT_ACCEPT and not _trivial(lnK)):
        found = _bracketed(eos, T, Y, float(P_guess), "dew")
        if found is not None:
            P, X, lnK, error = found
    if not error <= SAT_ACCEPT:
        raise ValueError(f"dewPx: no exact root at T={T}")
    if not np.isfinite(P) or P <= 0:
        raise ValueError(f"dewPx: non-positive or non-finite pressure at T={T}")
    if _trivial(lnK):
        raise ValueError(f"dewPx: trivial solution (K ~ 1) at T={T}")
    return SimpleNamespace(T=T, P=P, error=error, iter=it, X=X, Y=Y)


def _scan_nearest(eos, T, fixed, P_guess, kind, max_dist=None):
    """Nearest acceptable saturation root to P_guess, found through stability.

    The fixed phase (liquid x for a bubble point, vapour y for a dew point) is
    treated as a feed. Its saturation pressures are the pressures where its
    TPD stability verdict changes: an incipient phase appears there. The
    search steps outward from P_guess on both sides in uniform steps of
    SCAN_RATIO (within SCAN_P_RANGE, and within max_dist in ln P if given);
    at verdict changes it bisects on the verdict, then solves the exact
    saturation point locally, seeded with the stability trial phase at the
    boundary. Both sides of the first interval with an acceptable root are
    checked; the smaller abs(log(P/P_guess)) wins, with lower pressure chosen
    on an exact tie. Roots on the same side within one scan step can remain
    unresolved. It does not follow an incipient-phase branch, so a branch
    that ends next to the root does not hide it. A root is accepted only if
    it is converged, non-trivial, has distinct phases, and lies at its
    boundary (BOUNDARY_MATCH). Returns (P, trial, lnK, error) or None.
    """
    fixed = _norm(fixed)
    state = "L" if kind == "bubble" else "V"

    def verdict(z):
        try:
            unstable, _, W = tpd_stability(eos, fixed, T, float(np.exp(z)), state)
        except ValueError:
            return None, None
        return bool(unstable), W

    def at_boundary(z_st, z_un, W_un):
        for _ in range(STAB_BISECT):
            if abs(z_un - z_st) < 1e-12:
                break
            zm = 0.5 * (z_st + z_un)
            u, W = verdict(zm)
            if u is None:
                break
            if u:
                z_un, W_un = zm, W
            else:
                z_st = zm
        if W_un is None:
            return None
        P, t, lnK, vl, vv, err, _ = _saturation(eos, T, fixed, W_un, float(np.exp(z_un)), kind,
                                                nearest=False)
        if not (np.isfinite(P) and P > 0 and err <= SAT_ACCEPT) or _trivial(lnK):
            return None
        if abs(np.log(P) - z_un) > BOUNDARY_MATCH:
            return None                          # the local solve left this boundary
        return float(P), t, lnK, err

    lng = np.log(P_guess)
    lo_lim, hi_lim = np.log(SCAN_P_RANGE[0]), np.log(SCAN_P_RANGE[1])
    if max_dist is not None:
        lo_lim, hi_lim = max(lo_lim, lng - max_dist), min(hi_lim, lng + max_dist)
    u0, W0 = verdict(lng)
    last = {+1: (lng, u0, W0), -1: (lng, u0, W0)}
    off, step = 0.0, np.log(SCAN_RATIO)
    if max_dist is not None:
        step = min(step, max_dist / NEARER_SCAN)  # at least NEARER_SCAN steps inside max_dist
    while True:
        off += step
        moved = False
        roots = []
        for side in (-1, +1):
            z = lng + side * off
            if not (lo_lim <= z <= hi_lim):
                continue
            moved = True
            u, W = verdict(z)
            zp, up, Wp = last[side]
            last[side] = (z, u, W)
            if u is None or up is None or u == up:
                continue
            found = at_boundary(zp, z, W) if u else at_boundary(z, zp, Wp)
            if found is not None:
                roots.append(found)
        if roots:
            return min(roots, key=lambda r: (abs(np.log(r[0] / P_guess)), r[0]))
        if not moved:
            return None


def wilson_pressure(eos: CubicEOS, T: float, fixed, kind: str) -> float:
    """Saturation pressure of the Wilson K-value model, in closed form.
    With K_i = (Pc_i/P) e_i: bubble sum x K = 1 gives P = sum x_i Pc_i e_i;
    dew sum y / K = 1 gives P = 1 / sum y_i / (Pc_i e_i)."""
    e = eos.Pc * _wilson_exp(eos, T)
    fixed = _norm(fixed)
    return float(fixed @ e) if kind == "bubble" else float(1.0 / (fixed @ (1.0 / e)))


def _wilson_root(eos, T, fixed, kind):
    """An exact saturation root reached by Newton from the Wilson pressure
    estimate, or None."""
    Pw = wilson_pressure(eos, T, fixed, kind)
    if not (np.isfinite(Pw) and SCAN_P_RANGE[0] < Pw < SCAN_P_RANGE[1]):
        return None
    lnK = np.log(wilson_k(eos, T, Pw))
    r = _newton_sat(eos, T, fixed, kind, lnK, Pw)
    if r is None:
        return None
    P, t, lnK, vl, vv, err = r
    if not (SCAN_P_RANGE[0] < P < SCAN_P_RANGE[1]):
        return None
    return P, t, lnK, err


def _tracer_roots(eos, T, fixed, kind):
    """Exact saturation roots of `fixed` found by tracing the saturation curve
    through a pure-component start (src/pr_tracer.py). The trace
    follows the ray from the start through `fixed` to the edge of the
    composition simplex and is cached on the EOS: for a binary, one trace per
    temperature serves every composition. Each
    candidate is re-solved by _newton_sat with this solver's phase flags and
    sign-change test; only those that pass are returned, as (P, trial, lnK,
    error)."""
    out = []
    fixed = _norm(fixed)
    r_ = pr_tracer.ray(eos, T, fixed)
    if r_ is None:
        return out
    k, t_ext, s_star = r_
    try:
        traces = pr_tracer.cached_loop(eos, T, k, t_ext)
        cands = pr_tracer.roots_on_loop(eos, T, traces, s_star)
    except (ValueError, ArithmeticError, np.linalg.LinAlgError):
        return out
    for P, lnK_t, _ in cands:
        lnK = lnK_t if kind == "bubble" else -lnK_t     # tracer: ln(incipient / fixed)
        if not (SCAN_P_RANGE[0] < P < SCAN_P_RANGE[1]):
            continue
        r = _newton_sat(eos, T, fixed, kind, lnK, P, max_jump=1e-3)
        if r is None:
            continue
        Pr, t, lnKr, vl, vv, err = r
        if is_new_root(Pr, out):
            out.append((Pr, t, lnKr, err))
    return out


def _bracketed(eos, T, fixed, P_guess, kind):
    """Global fallback: the nearest acceptable root over the full pressure range.

    Candidates come first from cheap, guess-free sources: the Wilson pressure
    estimate, then the saturation-curve tracer (it passes critical points,
    which local Newton cannot). The candidate nearest to P_guess is taken,
    and only the window nearer than it is scanned by stability for a root
    the tracer cannot see (a branch not connected to the pure-component
    start). With no candidate, the full range is scanned."""
    fixed = _norm(fixed)
    cands = []
    w = _wilson_root(eos, T, fixed, kind)
    if w is not None:
        cands.append(w)
    for c in _tracer_roots(eos, T, fixed, kind):
        if is_new_root(c[0], cands):
            cands.append(c)
    if not cands:
        return _scan_nearest(eos, T, fixed, P_guess, kind)
    lng = np.log(P_guess)
    best = min(cands, key=lambda c: abs(np.log(c[0]) - lng))
    dist = abs(np.log(best[0]) - lng)
    if dist < 1e-9:
        return best
    nearer = _scan_nearest(eos, T, fixed, P_guess, kind, max_dist=dist * (1.0 - 1e-9))
    # The scan accepts a root up to BOUNDARY_MATCH past its window: keep it
    # only if it is truly nearer than the candidate (as in _nearer_root).
    if nearer is None or abs(np.log(nearer[0]) - lng) >= dist:
        return best
    return nearer
