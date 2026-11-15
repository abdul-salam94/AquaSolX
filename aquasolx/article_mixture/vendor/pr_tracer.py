"""Fixed-temperature saturation-curve tracer for N-component cubic-EOS mixtures.

Continuation along a composition path at fixed T, for any number of
components (the approach of phase-diagram tracers such as thermopack's
binaryXYarray; written independently).

The fixed phase has composition w(s) = w0 + s dw with w0 = e_k, the pure
component k (the heaviest component that is subcritical at T), and
w(1) = target. The incipient phase is w(s) K. Unknowns
X = (ln K_1..ln K_N, ln P, s); equations (N + 1):

    g_i = ln K_i + ln phi_i^I(w K) - ln phi_i^F(w) = 0,   g_N+1 = sum w K - 1 = 0

where F / I are the fixed / incipient phase with cubic-root flags
(L, V) on the bubble side of the curve. The flags swap where the curve
passes a critical point (the dominant ln K changes sign): beyond it the
fixed phase is the vapour-like one. For a binary with target = pure
component 1, s is the mole fraction of component 1 and one trace is the
whole P-x-y loop of the isotherm.

Stepping: the tangent is the null vector of the (N+1) x (N+2) Jacobian
(analytic, from CubicEOS.ln_phi_derivs); the specified variable is the
largest tangent component (a ln K, ln P or s); a predictor step along the
tangent, then Newton with that variable held. The step grows after easy
corrections and halves after hard or failed ones.

Every crossing of a requested s* is corrected exactly (s held at s*). The
point solvers use these only as candidates: each is re-verified by
pr_solvers._newton_sat with the solver's own phase flags and sign-change
test.

Units: T K, P bar.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .pr_eos import R, WILSON_A, CubicEOS, _eye, is_new_root

H0 = 0.02            # first step (in the specified variable)
H_MAX = 0.25         # largest step in the specified variable
DW_MAX = 0.02        # largest change of any fixed-phase mole fraction per step
H_MIN = 1e-9         # the trace stops when the step falls below this
NEWTON_MAX = 12
TOL = 1e-11
MAX_STEPS = 4000
CRIT_NEAR = 0.05     # jump over a critical point once the dominant |ln K| is below this
JUMP_DW = 0.1        # a critical jump may change the fixed-phase composition by at most this
TRIVIAL_LNK = 1e-8   # a corrected point with max |ln K| below this is the trivial solution: rejected
STALL = 50           # steps below H_STALL in a row: the trace has stalled
H_STALL = 1e-6
P_RANGE = (1e-12, 1e5)  # bar; the lower end must admit cold pure-component starts (C2H6 at 92.5 K: 2.5e-5 bar)
TRIVIAL_ROOT = 1e-4  # a root with max |ln K| below this has collapsed onto the trivial solution

END_RETURNED = "returned to the pure component"   # a closed loop (see trace_loop)


@dataclass
class Trace:
    """A traced curve: points X_j = (ln K, ln P, s) with their phase flags."""
    X: list = field(default_factory=list)
    flags: list = field(default_factory=list)
    critical: list = field(default_factory=list)     # (s, P) estimates
    end: str = ""
    k: int = -1
    steps: int = 0
    w0: np.ndarray | None = None                      # start composition (pure component k)
    dw: np.ndarray | None = None                      # target - w0


def _unit(nc: int, k: int) -> np.ndarray:
    """Composition of pure component k."""
    e = np.zeros(nc)
    e[k] = 1.0
    return e


def _critical_estimate(X, Xn, d: int, nc: int):
    """(s, P) where the dominant ln K_d crosses zero between X and Xn (linear)."""
    a = X[d] / (X[d] - Xn[d])
    return (float(X[nc + 1] + a * (Xn[nc + 1] - X[nc + 1])),
            float(np.exp(X[nc] + a * (Xn[nc] - X[nc]))))


def _system(eos: CubicEOS, T, w0, dw, X, flags):
    """g (N+1) and the Jacobian (N+1) x (N+2) in X = (ln K, ln P, s)."""
    nc = len(w0)
    if not (np.log(P_RANGE[0]) - 5.0 < X[nc] < np.log(P_RANGE[1]) + 5.0) or np.abs(X[:nc]).max() > 700:
        raise ValueError("outside the numerical range")
    lnK, P, s = X[:nc], float(np.exp(X[nc])), X[nc + 1]
    w = w0 + s * dw
    K = np.exp(lnK)
    inc = w * K
    fF, fI = flags
    lpF, _, dpF, dnF = eos.ln_phi_derivs(w, T, P, fF)
    lpI, _, dpI, dnI = eos.ln_phi_derivs(inc, T, P, fI)
    g = np.empty(nc + 1)
    g[:nc] = lnK + lpI - lpF
    g[nc] = inc.sum() - 1.0
    J = np.zeros((nc + 1, nc + 2))
    J[:nc, :nc] = _eye(nc) + dnI * inc[None, :]
    J[:nc, nc] = P * (dpI - dpF)
    J[:nc, nc + 1] = dnI @ (K * dw) - dnF @ dw
    J[nc, :nc] = inc
    J[nc, nc + 1] = float(K @ dw)
    return g, J


def _tangent(J, prev=None):
    """Unit null vector of J (N+1 x N+2), oriented along `prev`."""
    _, _, vt = np.linalg.svd(J)
    t = vt[-1]
    if prev is not None and float(t @ prev) < 0:
        t = -t
    return t / np.linalg.norm(t)


def _extrapolate(history, d, u_star):
    """Quadratic Lagrange extrapolation of every variable as a function of
    ln K_d through the last three accepted points, to ln K_d = u_star. Near
    a critical point the tangent can be almost orthogonal to ln K_d, which
    makes a linear tangent predictor overshoot; ln K_d itself is the natural
    parameter there."""
    X0, X1, X2 = history[-3], history[-2], history[-1]
    u0, u1, u2 = X0[d], X1[d], X2[d]
    if len({u0, u1, u2}) < 3:
        return X2 + (X2 - X1) * ((u_star - u2) / (u2 - u1) if u2 != u1 else 0.0)
    l0 = (u_star - u1) * (u_star - u2) / ((u0 - u1) * (u0 - u2))
    l1 = (u_star - u0) * (u_star - u2) / ((u1 - u0) * (u1 - u2))
    l2 = (u_star - u0) * (u_star - u1) / ((u2 - u0) * (u2 - u1))
    return l0 * X0 + l1 * X1 + l2 * X2


def _correct(eos, T, w0, dw, X, flags, spec, value):
    """Newton on g = 0 with X[spec] = value. Returns (X, iterations) or None."""
    X = X.copy()
    X[spec] = value
    n = len(X)
    for it in range(1, NEWTON_MAX + 1):
        try:
            g, J = _system(eos, T, w0, dw, X, flags)
        except (ValueError, ArithmeticError):
            return None
        if not np.all(np.isfinite(g)):
            return None
        A = np.vstack([J, _eye(n)[spec]])
        rhs = -np.hstack([g, 0.0])
        try:
            d = np.linalg.solve(A, rhs)
        except np.linalg.LinAlgError:
            return None
        X += d
        if not np.all(np.isfinite(X)):
            return None
        if float(np.abs(d).max()) < TOL and float(np.abs(g).max()) < 1e-9:
            return (X, it) if float(np.abs(X[:n - 2]).max()) > TRIVIAL_LNK else None
    try:
        g, _ = _system(eos, T, w0, dw, X, flags)
    except (ValueError, ArithmeticError):
        return None
    if float(np.abs(X[:n - 2]).max()) <= TRIVIAL_LNK:
        return None                       # the trivial solution (identical phases) holds at any P, s
    return (X, NEWTON_MAX) if float(np.abs(g).max()) < 1e-10 else None


def pure_saturation(eos: CubicEOS, T: float, k: int):
    """Saturation pressure of pure component k at T (T < Tc_k), by Newton on
    ln phi_L - ln phi_V = 0 in ln P from the Wilson estimate. Returns P or None."""
    e = _unit(eos.nc, k)
    P = float(eos.Pc[k] * np.exp(WILSON_A * (1.0 + eos.w[k]) * (1.0 - eos.Tc[k] / T)))
    lnp = np.log(P)
    for _ in range(100):
        P = float(np.exp(lnp))
        try:
            lpl, vl, dpl, _ = eos.ln_phi_derivs(e, T, P, "L")
            lpv, vv, dpv, _ = eos.ln_phi_derivs(e, T, P, "V")
        except (ValueError, ArithmeticError):
            return None
        if vl == vv:                      # one root only: step towards the two-root region
            Z = P * vl / (R * T)
            lnp += -0.1 if Z < 0.3 else 0.1   # liquid-like root: P too high; vapour-like: too low
            continue
        f = lpl[k] - lpv[k]
        df = P * (dpl[k] - dpv[k])
        if abs(f) < 1e-13:
            return P
        step = -f / df if df != 0 else 0.1
        lnp += float(np.clip(step, -0.5, 0.5))
    return None


def trace(eos: CubicEOS, T: float, target, k: int | None = None, start_flags=("L", "V"),
          max_steps: int = MAX_STEPS) -> Trace:
    """Trace the saturation curve at T from pure component k towards `target`.

    k defaults to start_component(eos, T). start_flags are the cubic-root
    flags (fixed phase, incipient phase) at the start: ("L", "V") traces the
    bubble side, ("V", "L") the dew side. The trace runs until the curve
    returns to s <= 0, leaves the admissible compositions (a negative mole
    fraction), leaves P_RANGE, the step collapses, or max_steps is reached.
    Returns a Trace; tr.end names the reason."""
    target = np.asarray(target, dtype=float)
    target = target / target.sum()
    nc = len(target)
    tr = Trace()
    if k is None:
        k = start_component(eos, T)
        if k is None:
            tr.end = "no subcritical component"
            return tr
    tr.k = k
    P0 = pure_saturation(eos, T, k)
    if P0 is None:
        tr.end = "pure saturation failed"
        return tr
    w0 = _unit(nc, k)
    dw = target - w0
    tr.w0, tr.dw = w0, dw
    # infinite-dilution K of the others from the pure-k saturated phases
    fF, fI = start_flags
    lpF, _ = eos.ln_phi(w0, T, P0, fF)
    lpI, _ = eos.ln_phi(w0, T, P0, fI)
    X = np.hstack([lpF - lpI, np.log(P0), 0.0])
    X[k] = 0.0
    flags = (fF, fI)
    try:
        _, J = _system(eos, T, w0, dw, X, flags)
    except (ValueError, ArithmeticError):
        tr.end = "start failed"
        return tr
    t = _tangent(J)
    if t[nc + 1] < 0:
        t = -t                            # start into the mixture (s increasing)
    tr.X.append(X.copy())
    tr.flags.append(flags)
    h = H0
    neg = dw < 0
    s_max = float(np.min(-w0[neg] / dw[neg])) if np.any(neg) else np.inf
    small = 0
    armed = True                          # a critical jump is allowed (re-armed once clear of the critical zone)
    dw_max = float(np.abs(dw).max())
    while tr.steps < max_steps:
        tr.steps += 1
        d = int(np.argmax(np.abs(X[:nc])))
        if not armed and abs(X[d]) >= CRIT_NEAR:
            armed = True
        if armed and abs(X[d]) < CRIT_NEAR and t[d] * X[d] < 0:
            # Jump over the critical point: predict to the mirror value of the
            # dominant ln K and correct with the phase flags swapped. A jump
            # is accepted only if it is no longer than a normal step (in the
            # fixed-phase composition and in ln P); a longer one means the
            # tangent barely points along ln K_d and the prediction overshot.
            Xp = _extrapolate(tr.X, d, -X[d]) if len(tr.X) >= 3 else X + t * ((-2.0 * X[d]) / t[d])
            fl2 = (flags[1], flags[0])
            res = _correct(eos, T, w0, dw, Xp, fl2, d, -X[d])
            if res is not None and (abs(res[0][nc + 1] - X[nc + 1]) * dw_max > JUMP_DW
                                    or abs(res[0][nc] - X[nc]) > H_MAX):
                res = None
            if res is not None:
                armed = False
                Xn = res[0]
                tr.critical.append(_critical_estimate(X, Xn, d, nc))
                flags = fl2
                try:
                    _, J = _system(eos, T, w0, dw, Xn, flags)
                    t = _tangent(J, t)
                except (ValueError, ArithmeticError, np.linalg.LinAlgError):
                    tr.end = "tangent failed"
                    break
                X = Xn
                tr.X.append(X.copy())
                tr.flags.append(flags)
                continue
        spec = int(np.argmax(np.abs(t)))
        # cap the composition change per step
        dws = dw_max * abs(t[nc + 1] / t[spec])
        hh = min(h, DW_MAX / dws) if dws > 0 else h
        Xp = X + t * (hh / abs(t[spec]))
        res = _correct(eos, T, w0, dw, Xp, flags, spec, Xp[spec])
        if res is None:
            h = hh * 0.5
            if h < H_MIN:
                tr.end = "step collapse"
                break
            continue
        Xn, its = res
        if X[d] * Xn[d] < 0 and armed:    # passed a critical point inside a normal step
            armed = False
            tr.critical.append(_critical_estimate(X, Xn, d, nc))
            fl2 = (flags[1], flags[0])
            res2 = _correct(eos, T, w0, dw, Xp, fl2, spec, Xp[spec])
            if res2 is not None:
                Xn, its = res2
                flags = fl2
        try:
            _, J = _system(eos, T, w0, dw, Xn, flags)
            t = _tangent(J, t)
        except (ValueError, ArithmeticError, np.linalg.LinAlgError):
            tr.end = "tangent failed"
            break
        X = Xn
        tr.X.append(X.copy())
        tr.flags.append(flags)
        h = min(H_MAX, hh * (1.5 if its <= 3 else (0.5 if its >= 6 else 1.0)))
        small = small + 1 if hh < H_STALL else 0
        if small >= STALL:
            tr.end = "stalled"
            break
        s_ = X[nc + 1]
        if s_ <= 0.0 and tr.steps > 2:
            tr.end = END_RETURNED
            break
        if s_ > s_max:
            tr.end = "left the composition range"
            break
        if not (P_RANGE[0] < np.exp(X[nc]) < P_RANGE[1]):
            tr.end = "left the pressure range"
            break
    else:
        tr.end = "step budget"
    return tr


def roots_at(eos: CubicEOS, T: float, tr: Trace, s_star: float = 1.0):
    """Every crossing of s = s_star on the trace, corrected exactly with s
    held. Returns a list of (P, lnK, flags)."""
    if not tr.X:
        return []
    nc = len(tr.X[0]) - 2
    out = []

    def add(Xg, fl):
        r = _correct(eos, T, tr.w0, tr.dw, Xg, fl, nc + 1, s_star)
        if r is None:
            return
        Xr = r[0]
        P = float(np.exp(Xr[nc]))
        if float(np.abs(Xr[:nc]).max()) < TRIVIAL_ROOT:
            return                            # collapsed onto the trivial solution
        if is_new_root(P, out):
            out.append((P, Xr[:nc].copy(), fl))

    for (Xa, fa), (Xb, fb) in zip(zip(tr.X, tr.flags), zip(tr.X[1:], tr.flags[1:])):
        sa, sb = Xa[nc + 1] - s_star, Xb[nc + 1] - s_star
        if sa == 0.0:
            cand = [(Xa, fa)]
        elif sa * sb < 0:
            a = sa / (sa - sb)
            Xg = Xa + a * (Xb - Xa)
            if fa == fb:
                cand = [(Xg, fa), (Xg, (fa[1], fa[0]))]
            else:
                # the step jumped over a critical point: the interpolated point
                # is near-trivial, so start from each end with its own flags
                cand = [(Xa, fa), (Xb, fb)]
        else:
            continue
        for Xg, fl in cand:
            add(Xg, fl)
    # Turning points of s (an extreme fixed-phase composition, e.g. the
    # H2-richest dew point of an isotherm): when s_star lies between the
    # sampled extremum and the true one, the curve crosses s_star twice
    # inside one step and the linear test above sees neither crossing.
    # Fit s(ln P) through the three points around each sampled extremum;
    # if its vertex lies beyond s_star, correct at both predicted crossings.
    for j in range(1, len(tr.X) - 1):
        Xa, Xb, Xc = tr.X[j - 1], tr.X[j], tr.X[j + 1]
        if tr.flags[j - 1] != tr.flags[j] or tr.flags[j] != tr.flags[j + 1]:
            continue
        sa, sb, sc = Xa[nc + 1], Xb[nc + 1], Xc[nc + 1]
        if (sb - sa) * (sc - sb) >= 0:
            continue
        lp = np.array([Xa[nc], Xb[nc], Xc[nc]])
        if len(set(lp)) < 3:
            continue
        c2, c1, c0 = np.polyfit(lp, [sa, sb, sc], 2)
        if c2 == 0.0:
            continue
        lv = -c1 / (2 * c2)
        sv = c0 + c1 * lv + c2 * lv * lv
        if (sv - s_star) * (sb - s_star) >= 0:
            continue                          # the vertex does not reach s_star
        disc = c1 * c1 - 4 * c2 * (c0 - s_star)
        if disc < 0:
            continue
        for lroot in ((-c1 + np.sqrt(disc)) / (2 * c2), (-c1 - np.sqrt(disc)) / (2 * c2)):
            Xg = Xb.copy()
            Xg[nc] = lroot
            add(Xg, tr.flags[j])
    out.sort(key=lambda q: q[0])
    return out


def trace_loop(eos: CubicEOS, T: float, target, k: int | None = None, **kw):
    """The saturation curve through the pure-component start, both sides.

    The bubble side (fixed phase liquid) is traced first. If it does not
    close back on the pure component (a loop through a critical point), the
    dew side (fixed phase vapour) is traced as well. Returns the traces."""
    first = trace(eos, T, target, k=k, start_flags=("L", "V"), **kw)
    out = [first]
    if first.X and first.end != END_RETURNED:
        out.append(trace(eos, T, target, k=first.k, start_flags=("V", "L"), **kw))
    return out


def start_component(eos: CubicEOS, T: float):
    """The pure-component start: the heaviest component subcritical at T (None if none)."""
    sub = [i for i in range(eos.nc) if eos.Tc[i] > T]
    return max(sub, key=lambda i: eos.Tc[i]) if sub else None


def ray(eos: CubicEOS, T: float, target):
    """The composition ray from the pure start through `target`, extended to
    the edge of the composition simplex. Returns (k, t_ext, s_star) with
    target = e_k + s_star (t_ext - e_k), or None. For a binary every target
    lies on the same ray (t_ext = the other pure component), so one trace
    serves a whole isotherm."""
    k = start_component(eos, T)
    if k is None:
        return None
    target = np.asarray(target, dtype=float)
    target = target / target.sum()
    if target[k] >= 1.0 - 1e-12:
        return None                                   # the pure start itself
    s_max = 1.0 / (1.0 - target[k])
    w0 = _unit(eos.nc, k)
    t_ext = np.clip(w0 + s_max * (target - w0), 0.0, None)
    t_ext /= t_ext.sum()
    return k, t_ext, 1.0 / s_max


def cached_loop(eos: CubicEOS, T: float, k: int, t_ext):
    """trace_loop along a ray, cached on the EOS object (its parameters are
    fixed at construction) by (T, k, ray end)."""
    cache = eos.__dict__.setdefault("_trace_cache", {})
    key = (float(T), int(k), tuple(np.round(t_ext, 12)))
    if key not in cache:
        cache[key] = trace_loop(eos, T, t_ext, k=k)
    return cache[key]


def roots_on_loop(eos: CubicEOS, T: float, traces, s_star: float = 1.0):
    """Roots at s_star from every trace, without duplicates (ROOT_RTOL)."""
    out = []
    for tr in traces:
        for r in roots_at(eos, T, tr, s_star):
            if is_new_root(r[0], out):
                out.append(r)
    out.sort(key=lambda q: q[0])
    return out
