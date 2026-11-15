"""A-9 local linearised salt intervals and fail-closed every-term admission."""
from __future__ import annotations
import math
import hashlib
from types import SimpleNamespace
import numpy as np
from . import fitting, freshwater_model as fw
fwr_model = SimpleNamespace(Params=fw.FreshwaterConstants)
starts = fitting
Z_95 = 1.96
FD_REL_STEP = 1e-6
METHOD = "standard linearised 95 % interval: central-difference Jacobian, SVD covariance, s2=r.r/(n-p), theta +/- 1.96 se"

def coefficient_names(lam_active, zeta_active):
    return [f"lambda c{i + 1}" for i in lam_active] + [f"zeta c{i + 1}" for i in zeta_active]


def fd_steps(lam_active, zeta_active, theta):
    """R2.12 `salt_steps`: h_j = 1e-6 max(|theta_j|, 0.2 / |basis_j(298.15 K, 10 MPa)|)."""
    index = list(lam_active) + list(zeta_active)
    return [FD_REL_STEP * max(abs(t), starts.RANDOM_START_HALF_WIDTH / abs(starts._basis_at_reference(i)))
            for t, i in zip(theta, index, strict=True)]


def _failure(record, code, message=None):
    record.update(status=code, reason=code if message is None else f"{code}: {message}", intervals=None,
                  zero_crossing=None, admitted=False)
    return record


def linearised_intervals(J, r, theta, names):
    """The R2.12 arithmetic on a given Jacobian ``J`` (n x p), residual vector ``r`` and coefficients ``theta``."""
    J = np.asarray(J, dtype=float)
    r = np.asarray(r, dtype=float)
    record = {"method": METHOD, "names": list(names), "theta": [float(t) for t in theta],
              "n": int(J.shape[0]) if J.ndim == 2 else None, "p": int(J.shape[1]) if J.ndim == 2 else None,
              "rank": None, "s2": None, "se": None, "status": None, "reason": None}
    if J.ndim != 2 or r.shape != (J.shape[0],) or len(record["theta"]) != J.shape[1] or len(names) != J.shape[1]:
        return _failure(record, "LENGTH_MISMATCH",
                        f"J {J.shape}, r {r.shape}, theta {len(record['theta'])}, names {len(names)}")
    n, p = J.shape
    if n - p < 1:
        return _failure(record, "DOF", f"n - p = {n - p}")
    if not np.all(np.isfinite(J)):
        return _failure(record, "NONFINITE_JACOBIAN")
    try:
        _u, s, vt = np.linalg.svd(J, full_matrices=False)
    except np.linalg.LinAlgError as exc:
        return _failure(record, "SVD_FAILED", str(exc))
    rank = int(np.sum(s > max(n, p) * np.finfo(float).eps * s[0]))
    record["rank"] = rank
    if rank < p:
        return _failure(record, "RANK", f"rank {rank} < p {p}")
    s2 = float(r @ r) / (n - p)
    cov = (vt.T / s ** 2) @ vt * s2
    se = np.sqrt(np.diag(cov))
    bounds = [[float(t - Z_95 * e), float(t + Z_95 * e)] for t, e in zip(theta, se, strict=True)]
    if not (math.isfinite(s2) and all(math.isfinite(v) for pair in bounds for v in pair)):
        # stored records hold finite numbers only (strict JSON); the non-finite case is a failure with its reason
        return _failure(record, "NONFINITE_INTERVAL", f"s2 {s2!r}, se {[float(e) for e in se]!r}")
    record.update(s2=s2, se=[float(e) for e in se], status="ok", reason=None, intervals=bounds)
    admitted, reason = _record_admission(record)
    if admitted:
        admitted, reason = _zero_inside(record)
    record["zero_crossing"] = [name for name, (lo, hi) in zip(names, bounds, strict=True) if not (lo > 0.0 or hi < 0.0)]
    record.update(admitted=admitted, reason=reason)
    return record


def salt_jacobian(residual, theta, steps):
    """Central differences of ``residual`` at ``theta`` (R2.11 `task_jacobian`): returns (J, r0)."""
    theta = np.asarray(theta, dtype=float)
    r0 = np.asarray(residual(theta), dtype=float)
    columns = []
    for j, h in enumerate(steps):
        e = np.zeros_like(theta)
        e[j] = h
        columns.append((np.asarray(residual(theta + e)) - np.asarray(residual(theta - e))) / (2 * h))
    return np.column_stack(columns), r0


def _finite(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


def _record_admission(record):
    """The record-only structural part of `admission`: (ok, reason) from the stored numbers alone (fail closed)."""
    if not isinstance(record, dict):
        return False, "MISSING: no interval record"
    if record.get("status") != "ok":
        return False, record.get("reason") or f"STATUS: {record.get('status')!r}"
    names, theta, bounds = record.get("names"), record.get("theta"), record.get("intervals")
    n, p, rank = record.get("n"), record.get("p"), record.get("rank")
    if not (isinstance(names, list) and isinstance(theta, list) and isinstance(bounds, list)
            and isinstance(p, int) and len(names) == len(theta) == len(bounds) == p and p > 0):
        return False, "LENGTH_MISMATCH: names, theta, intervals and p differ"
    if not (isinstance(n, int) and n - p > 0):
        return False, f"DOF: n - p = {None if not isinstance(n, int) else n - p}"
    if rank != p:
        return False, f"RANK: rank {rank} != p {p}"
    for name, value in zip(names, theta, strict=True):
        if not _finite(value):
            return False, f"NONFINITE_THETA: {name} {value!r}"
    for name, interval in zip(names, bounds, strict=True):
        if not (isinstance(interval, (list, tuple)) and len(interval) == 2
                and all(_finite(v) for v in interval) and interval[0] <= interval[1]):
            return False, f"NONFINITE_INTERVAL: {name} {interval!r}"
    return True, None


def _zero_inside(record):
    """(admitted, reason) of the every-term-needed condition on a structurally valid record."""
    inside = [name for name, (lo, hi) in zip(record["names"], record["intervals"], strict=True)
              if not (lo > 0.0 or hi < 0.0)]
    return (False, f"ZERO_INSIDE: {', '.join(inside)}") if inside else (True, None)


_TERMS = tuple(f"c{i}" for i in range(1, 11))


def _entry_terms(entry):
    """(active names, theta) of a tournament entry after checking its complete c1..c10 vectors, or raise ValueError
    with the refusal reason."""
    try:
        fit = entry["fit"]
        params = fit["best_params"]
        active = {"lambda": list(fit["active_lambda"]), "zeta": list(fit["active_zeta"])}
        families = {family: params[family] for family in ("lambda", "zeta")}
    except (KeyError, TypeError) as exc:
        raise ValueError(f"MALFORMED_ENTRY: {type(exc).__name__}: {exc}") from None
    for family, terms in active.items():
        if (not all(isinstance(c, str) and c in _TERMS for c in terms) or len(set(terms)) != len(terms)
                or not isinstance(families[family], dict)):
            raise ValueError(f"MALFORMED_ENTRY: active {family} terms {terms!r}")
    for family, values in families.items():
        if set(values) != set(_TERMS) or not all(_finite(v) for v in values.values()):
            raise ValueError(f"INCOMPLETE_VECTOR: {family} is not a complete finite c1..c10 vector")
    outside = [f"{family} {c}" for family, values in families.items() for c in _TERMS
               if values[c] != 0.0 and c not in active[family]]
    if outside:
        raise ValueError(f"INACTIVE_COEFFICIENT: {', '.join(outside)}")
    names = [f"{family} {c}" for family in ("lambda", "zeta") for c in active[family]]
    return names, [float(families[name.split()[0]][name.split()[1]]) for name in names]


def _pair_dict(pair):
    """A freshwater pair (`fwr_model.Params` or a mapping of its fields) as {field: float}."""
    if hasattr(pair, "_fields"):
        return dict(zip(pair._fields, (float(v) for v in pair)))
    if isinstance(pair, dict) and set(pair) >= set(fwr_model.Params._fields):
        return {name: float(pair[name]) for name in fwr_model.Params._fields}
    raise ValueError(f"freshwater_pair must be fwr_model.Params or a mapping of {fwr_model.Params._fields}")


def admission(record, entry, *, freshwater_pair, gamma_mode, rowset_sha256):
    """(admitted, reason) for a stored interval record and the tournament ``entry`` it is for, at the candidate run's
    installed ``freshwater_pair`` and ``gamma_mode`` and on the calibration rows whose `manifest_build.rowset_sha256`
    is ``rowset_sha256`` (the caller's: the tournament's verified calibration digest; a record from another pair, mode
    or row set, or without a digest, is not admitted).  Fail closed: anything missing or malformed is not admitted,
    with the reason; no exception escapes for a bad record or entry."""
    ok, reason = _record_admission(record)
    if not ok:
        return ok, reason
    try:
        names, theta = _entry_terms(entry)
    except ValueError as exc:
        return False, str(exc)
    if record["names"] != names or [float(t) for t in record["theta"]] != theta:
        return False, "NOT_THIS_SHAPE: the record's terms or coefficients are not the entry's"
    expected = _pair_dict(freshwater_pair)
    stored = record.get("freshwater_pair")
    if not (isinstance(stored, dict) and set(stored) == set(expected)
            and all(_finite(stored[k]) and float(stored[k]) == v for k, v in expected.items())):
        return False, f"NOT_THIS_PAIR: the record's freshwater pair {stored!r} is not the installed {expected!r}"
    if not isinstance(gamma_mode, str) or record.get("gamma_mode") != gamma_mode:
        return False, f"NOT_THIS_MODE: the record's Gamma mode {record.get('gamma_mode')!r} is not {gamma_mode!r}"
    stored_rowset = record.get("rowset_sha256")
    if not (isinstance(rowset_sha256, str) and rowset_sha256 and isinstance(stored_rowset, str)
            and stored_rowset == rowset_sha256):
        return False, (f"NOT_THIS_ROWSET: the record's calibration rowset_sha256 {stored_rowset!r} is not "
                       f"{rowset_sha256!r}")
    return _zero_inside(record)


def rowset_key(points):
    """Identity of the measured calibration multiset, not its computed caches.

    ``salt_points`` supplies (T_K, P_Pa, m_NaCl, measured molality, B, a_w).
    B and a_w depend on platform/library arithmetic; the freshwater pair is
    bound separately by ``admission``. Hash only the four parsed input values,
    in sorted, round-trip float form with explicit UTF-8 and LF separators.
    Sorting ignores row order while retaining duplicate measurements.
    """
    rows = sorted("\t".join(repr(float(x)) for x in p[:4]) for p in points)
    canonical = "salt-calibration-v1\n" + "".join(row + "\n" for row in rows)
    return hashlib.sha256(canonical.encode("utf-8")).hexdigest()


def entry_for(shape, values):
    lam, zet = fitting.salt_shapes("H2")[int(shape)]
    return {"fit": {"active_lambda": [f"c{i+1}" for i in lam],
                    "active_zeta": [f"c{i+1}" for i in zet],
                    "best_params": {family: {f"c{i+1}": float(v) for i, v in enumerate(values[key])}
                                    for family, key in (("lambda", "lambda_c"), ("zeta", "zeta_c"))}}}


def for_shape(shape, values, points, constants, gas_c, water_c):
    lam, zet = fitting.salt_shapes("H2")[int(shape)]
    theta = [values["lambda_c"][i] for i in lam] + [values["zeta_c"][i] for i in zet]
    mode = "zero" if constants.Gamma == 0 else "fitted"
    try:
        residual = lambda v: fitting.salt_residuals(v, (lam, zet), gas_c, water_c, constants, points)
        J, r = salt_jacobian(residual, theta, fd_steps(lam, zet, theta))
        result = linearised_intervals(J, r, theta, coefficient_names(lam, zet))
    except Exception as exc:
        result = {"status": "FD_FAILURE", "reason": str(exc), "admitted": False}
    result.update(freshwater_pair=dict(constants._asdict()), gamma_mode=mode, rowset_sha256=rowset_key(points))
    return result
