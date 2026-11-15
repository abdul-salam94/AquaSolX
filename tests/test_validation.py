"""Light unit tests of the validation steps (aquasolx.validation); no fit is run.

The fold building and the choosing rules are checked against the shipped
validation results (published/validation/): the five-fold split and the
leave-one-series-out folds rebuilt from data/ give the shipped folds, and
the rules applied to the shipped scores give the shipped Gamma modes and
salt shapes. The extrapolation guards are checked on the published salt
coefficients.
"""

import math
from collections import defaultdict

import pytest

from aquasolx import parameters, scoring, validation
from pipeline import shared

VALIDATION_DIR = shared.PUBLISHED_DIR / "validation"
#: The Gamma-fitted five-step fit of H2S does not settle (its settling check
#: fails), so mode "fitted" cannot be chosen for it; every other fit settles.
UNSETTLED_FITTED = set()  # A-9's H2S fitted mode settles in round 3.
REL_TOL = 1e-12


def _table(name: str) -> list[dict]:
    return shared.read_table(VALIDATION_DIR / name)


def _fresh_series(gas: str) -> list[str]:
    return [r["series"] for r in scoring.calibration_rows(gas, scoring.FRESH_WATER)]


# =============================================================================
# Five-fold test
# =============================================================================

@pytest.mark.parametrize("gas", parameters.GASES)
def test_five_fold_split_gives_the_shipped_folds(gas):
    """Shuffling the data's series with seed 20260901 gives the shipped folds and fold sizes (both modes)."""
    series = _fresh_series(gas)
    split = validation.five_fold_split(series, gas=gas)
    sizes = [sum(series.count(s) for s in fold) for fold in split["folds"]]
    rows = [r for r in _table("five_fold_folds.csv") if r["gas"] == gas]
    assert len(rows) == 2 * validation.N_FOLDS
    for r in rows:
        i = int(r["fold"]) - 1
        assert r["series_held_out"].split(";") == split["folds"][i]
        assert int(r["held_out_points"]) == sizes[i]
        assert int(r["measurement_series"]) == len(split["folds"][i])


def test_fold_points_keep_the_series_order():
    """Held-out points follow the fold's series order; training points the shuffled order."""
    points = [(1,), (2,), (3,), (4,), (5,)]
    series = ["a", "b", "a", "c", "b"]
    held, train = validation.fold_points(points, series, ["c", "b", "a"], ["b"])
    assert held == [(2,), (5,)]
    assert train == [(4,), (1,), (3,)]


def _measurements(gas: str) -> dict:
    folds = defaultdict(list)
    for r in _table("five_fold_folds.csv"):
        if r["gas"] == gas:
            folds[r["Gamma_mode"]].append(float(r["held_out_AAD_pct"]))
    out = {}
    for r in _table("five_fold_summary.csv"):
        if r["gas"] == gas:
            mode = r["Gamma_mode"]
            out[mode] = {"settled": not (mode == "fitted" and gas in UNSETTLED_FITTED), "fit_success": True,
                         "median_held_out_aad_pct": float(r["median_held_out_AAD_pct"]),
                         "fold_held_out_aad_pct": folds[mode]}
    return out


@pytest.mark.parametrize("gas", parameters.GASES)
def test_gamma_rule_gives_the_shipped_mode(gas):
    """The median of the shipped folds is the shipped median, and the rule gives the adopted and published mode."""
    m = _measurements(gas)
    for mode, v in m.items():
        assert math.isclose(sorted(v["fold_held_out_aad_pct"])[2], v["median_held_out_aad_pct"], rel_tol=REL_TOL)
    chosen, reason = validation.select_gamma_mode(m["zero"], m["fitted"])
    final = validation.apply_brine_override(gas, chosen, reason, m)
    adopted = next(r["Gamma_mode"] for r in _table("five_fold_summary.csv") if r["gas"] == gas and r["adopted"] == "yes")
    assert final["Gamma_mode"] == adopted == parameters.load_coefficients().Gamma_mode[gas]
    assert (final["brine_override"] is not None) == (gas == "n-C4H10")


def _m(median, folds, settled=True, ok=True):
    return {"settled": settled, "fit_success": ok, "median_held_out_aad_pct": median, "fold_held_out_aad_pct": folds}


@pytest.mark.parametrize("zero,fitted,expected", [
    (_m(5.0, [5.0] * 5), _m(4.0, [4.0] * 5), "fitted"),
    (_m(5.0, [5.0] * 5), _m(4.0, [4.0] * 5, settled=False), "zero"),
    (_m(5.0, [5.0] * 5), _m(5.0, [4.0] * 5), "zero"),                       # tie of the medians
    (_m(5.0, [5.0] * 5), _m(4.0, [4.0, 4.0, 4.0, 5.0, 6.0]), "zero"),       # 3 wins, a tied fold is not won
    (_m(5.0, [5.0] * 5), _m(4.0, [4.0, 4.0, 4.0, 4.0, 6.0]), "fitted"),     # 4 wins
    (_m(5.0, [5.0] * 5), _m(4.0, [4.0] * 4), "zero"),                       # a fold missing
    (_m(5.0, [5.0] * 5, ok=False), _m(4.0, [4.0] * 5), "zero"),             # a fold fit failed
    (_m(None, [5.0] * 5), _m(4.0, [4.0] * 5), "zero"),
    (None, _m(4.0, [4.0] * 5), "zero"),
])
def test_gamma_rule_cases(zero, fitted, expected):
    assert validation.select_gamma_mode(zero, fitted)[0] == expected


def test_brine_override_refuses_an_unsettled_fit():
    m = {"zero": _m(5.0, [5.0] * 5), "fitted": _m(6.0, [6.0] * 5, settled=False)}
    with pytest.raises(ValueError):
        validation.apply_brine_override("n-C4H10", "zero", "", m)
    assert validation.apply_brine_override("H2", "zero", "", m)["Gamma_mode"] == "zero"


def test_brine_check_gives_the_shipped_mode():
    """The shipped salt-water scores of n-C4H10 override the fresh-water choice "zero" with "fitted"."""
    rows = _table("gamma_mode_brine_check.csv")
    check = validation.brine_mode_check({r["Gamma_mode"]: float(r["brine_held_out_score_pct"]) for r in rows}, "zero")
    assert check["Gamma_mode"] == "fitted" and check["override"]
    assert check["Gamma_mode"] == next(r["Gamma_mode"] for r in rows if r["adopted"] == "yes")
    assert check["Gamma_mode"] == validation.BRINE_MODE_OVERRIDES["n-C4H10"]
    assert not validation.brine_mode_check({"zero": 5.0, "fitted": 5.0}, "zero")["override"]


# =============================================================================
# Salt shapes
# =============================================================================

@pytest.mark.parametrize("gas", parameters.GASES)
def test_leave_one_series_out_folds_and_scope(gas):
    """The folds rebuilt from data/ give the shipped series, sizes and same-lab flags; the scope is the shipped one."""
    series, overlap = validation.brine_series(gas)
    folds = validation.leave_one_series_out(series)
    flag = dict(zip(series, overlap))
    shipped = {r["series_held_out"]: r for r in _table("salt_leave_one_series_out.csv")
               if r["gas"] == gas and r["shape"] == "1"}
    assert sorted(shipped) == [name for name, _, _ in folds]
    for name, held, train in folds:
        assert int(shipped[name]["held_out_points"]) == len(held)
        assert len(held) + len(train) == len(series)
        assert shipped[name]["same_lab_overlap"] == ("yes" if flag[name] else "no")
    scope = next(r["series_scored"] for r in _table("salt_shape_selection.csv") if r["gas"] == gas)
    assert validation.score_scope(gas, series, overlap) == scope


@pytest.mark.parametrize("gas", parameters.GASES)
def test_pooled_score_and_contest_rule_give_the_shipped_shape(gas):
    """Each shape's shipped held-out score is the pooled AAD of its scored folds; the rule over the shapes the
    guard keeps gives the shipped and published shape, cutoff and band."""
    scope = next(r["series_scored"] for r in _table("salt_shape_selection.csv") if r["gas"] == gas)
    folds = [r for r in _table("salt_leave_one_series_out.csv") if r["gas"] == gas]
    contest = [r for r in _table("salt_shape_contest.csv") if r["gas"] == gas]
    for c in contest:
        scored = [f for f in folds if f["shape"] == c["shape"]
                  and (scope == validation.SCOPE_ALL or f["same_lab_overlap"] == "no")]
        n = sum(int(f["held_out_points"]) for f in scored)
        pooled = sum(float(f["held_out_AAD_pct"]) * int(f["held_out_points"]) for f in scored) / n
        assert n == int(c["points_scored"])
        assert math.isclose(pooled, float(c["held_out_score_pct"]), rel_tol=1e-12)
    kept = [{"shape": int(c["shape"]), "held_out_score_pct": float(c["held_out_score_pct"]),
             "calibration_aad_pct": float(c["calibration_AAD_pct"])} for c in contest
            if c["excluded_by_guard"] == "no" and c["excluded_by_interval"] == "no"]
    sel = validation.select_shape(kept)
    shipped = next(r for r in _table("salt_shape_selection.csv") if r["gas"] == gas)
    assert sel["shape"] == int(shipped["adopted_shape"]) == parameters.load_coefficients().salt[gas].shape
    assert sel["shape"] == next(int(c["shape"]) for c in contest if c["adopted"] == "yes")
    assert sel["cutoff_pct"] == float(shipped["cutoff_pct"])
    assert sel["shapes_inside_band"] == [int(s) for s in shipped["shapes_inside_band"].split()]


def test_contest_rule_ties():
    e = lambda s, h, c: {"shape": s, "held_out_score_pct": h, "calibration_aad_pct": c}
    assert validation.select_shape([e(1, 10.0, 8.0), e(2, 10.4, 7.0), e(3, 10.6, 1.0)])["shape"] == 2
    assert validation.select_shape([e(2, 10.0, 7.0), e(1, 10.1, 7.0)])["shape"] == 1      # tie to the smaller shape
    assert validation.select_shape([e(1, 9.0, 8.0), e(2, 10.0, 7.0)])["shape"] == 1       # outside the band


def _guard(gas: str) -> dict:
    cs = parameters.load_coefficients()
    s = cs.salt[gas]
    return validation.guard_shape(gas, s.shape, {"lambda_c": s.lambda_c, "zeta_c": s.zeta_c},
                                  validation.guard_spans(gas))


def test_c2h6_guard_breach_is_the_shipped_one_and_kept_by_the_exception():
    g = _guard("C2H6")
    breach = _table("salt_guard_breach.csv")
    assert len(breach) == 1 and breach[0]["gas"] == "C2H6" and int(breach[0]["shape"]) == g["shape"] == 3
    node = g["monotonicity"]["node"]
    assert g["sign"]["passed"] and not g["monotonicity"]["passed"] and not g["passed"] and g["admitted"]
    assert (node["T_K"], node["T_next_K"], node["P_Pa"] / 1e6, node["m_NaCl"]) == tuple(
        float(breach[0][k]) for k in ("T_K", "T_next_K", "P_MPa", "m_NaCl_mol_per_kg"))
    assert math.isclose(g["monotonicity"]["largest_rise"], float(breach[0]["ln_gamma_rise"]), rel_tol=1e-10)


@pytest.mark.parametrize("gas", ["C3H8", "n-C4H10"])
def test_published_low_pressure_shapes_pass_the_guards(gas):
    g = _guard(gas)
    assert g["guarded"] and g["passed"] and g["admitted"]


def test_guards_do_not_apply_to_other_gases():
    g = _guard("CO2")
    assert not g["guarded"] and g["admitted"]


def test_exception_is_bound_to_gas_shape_node_and_rise():
    sign = {"passed": True}
    node = {"T_K": 371.9, "T_next_K": 373.15, "P_Pa": 139922.0, "m_NaCl": 6.0}
    mono = {"passed": False, "largest_rise": 0.002, "node": node}
    assert validation.exception_admits("C2H6", 3, sign, mono)
    assert not validation.exception_admits("C3H8", 3, sign, mono)
    assert not validation.exception_admits("C2H6", 2, sign, mono)
    assert not validation.exception_admits("C2H6", 3, {"passed": False}, mono)
    assert not validation.exception_admits("C2H6", 3, sign, {**mono, "largest_rise": 0.003})
    assert not validation.exception_admits("C2H6", 3, sign, {**mono, "node": {**node, "m_NaCl": 4.0}})


def test_rescore_refuses_a_score_that_does_not_match():
    contest = {"scope": validation.SCOPE_ALL, "shapes": {1: {"held_out_score_pct": 2.0, "folds": [
        {"same_lab_overlap": True, "abs_dev_pct": [1.0, 3.0]}, {"same_lab_overlap": False, "abs_dev_pct": [2.0]}]}}}
    assert validation.rescore(contest, 1)["held_out_score_pct"] == 2.0
    contest["shapes"][1]["held_out_score_pct"] = 2.1
    with pytest.raises(RuntimeError):
        validation.rescore(contest, 1)


def test_table_gaps():
    ref = [{"gas": "H2", "shape": "1", "x": "2.0", "w": "yes"}]
    new = [{"gas": "H2", "shape": "1", "x": "2.2", "w": "no"}, {"gas": "N2", "shape": "1", "x": "1", "w": "no"}]
    g = validation.table_gaps(new, ref, ["gas", "shape"])
    assert math.isclose(g["largest_relative_gap"], 0.1)
    assert g["text_differences"] == [(("H2", "1"), "w", "no", "yes")] and g["extra"] == [("N2", "1")]
