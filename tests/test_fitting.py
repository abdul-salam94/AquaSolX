"""Light unit tests of the fits (aquasolx.fitting); no fit is run.

Each test checks one piece the refit relies on: the objective at the
published coefficients (against stored values), the fixed starting points,
the salt shapes, the agreement rule, the settling check and the coefficient
folder writer.
"""

import numpy as np
import pytest

from aquasolx import fitting, parameters

#: Relative tolerance of the stored objective values (the engine's pass line).
REL_TOL = 1e-10
#: Half the sum of squared log residuals of the calibration data at the
#: published coefficients: (gas, leg, data points, value). Three gases cover
#: both Gamma modes and salt shapes 1, 2 and 3 and keep the test short.
STORED = [
    ("H2", "solubility", 328, 1.881611669277773),
    ("H2", "water_content", 24, 0.05500544845383448),
    ("H2", "salt", 122, 0.5940445869566934),
    ("N2", "solubility", 465, 0.916547510884329),
    ("N2", "water_content", 118, 0.4034965666335618),
    ("N2", "salt", 169, 0.09715632754197887),
    ("n-C4H10", "solubility", 229, 2.029685211503909),
    ("n-C4H10", "water_content", 16, 0.17256454835175727),
    ("n-C4H10", "salt", 34, 0.11744975579818238),
]


def _objective(gas: str, leg: str):
    cs = parameters.load_coefficients()
    g, w, c, salt = cs.components[gas], cs.components["H2O"], cs.freshwater[gas], cs.salt[gas]
    if leg == "salt":
        points = fitting.salt_points(gas, g, w, c)
        terms = fitting.salt_shapes(gas)[salt.shape]
        v = [salt.lambda_c[i] for i in terms[0]] + [salt.zeta_c[i] for i in terms[1]]
        return len(points), fitting.salt_residuals(v, terms, g, w, c, points)
    sol, wat = fitting.freshwater_points(gas)
    if leg == "solubility":
        return len(sol), fitting.solubility_residuals(g, w, c, sol)
    if leg == "water_content":
        return len(wat), fitting.water_content_residuals(g, w, c, wat)
    raise ValueError(leg)


@pytest.mark.parametrize("gas,leg,n_points,expected", STORED)
def test_objective_at_published_coefficients(gas, leg, n_points, expected):
    """Half the sum of squared log residuals at the published coefficients equals the stored value."""
    n, r = _objective(gas, leg)
    assert n == n_points
    assert not np.any(r == fitting.FAILED_POINT_RESIDUAL)
    assert 0.5 * float(r @ r) == pytest.approx(expected, rel=REL_TOL, abs=0.0)


@pytest.mark.parametrize("n_params", [1, 3, 4])
def test_freshwater_starts_are_52_fixed_points(n_params):
    """52 starts: four anchors, then Sobol points, all inside the scaled box, the same on every call."""
    s = fitting.freshwater_starts(n_params)
    assert s.shape == (52, n_params)
    assert np.all(s[0] == 0.0) and np.all(s[1] == 0.5) and np.all(s[2] == -0.5) and s[3, -1] == 0.5
    assert np.all(np.abs(s) <= 0.5)
    assert not np.array_equal(s[4], s[2])  # the Sobol point equal to the third anchor is dropped
    assert np.array_equal(s, fitting.freshwater_starts(n_params))


def test_freshwater_starts_one_parameter_values():
    """With one parameter the Sobol part starts 0, 0.25, -0.25, -0.125 (unscrambled, shifted by -0.5)."""
    assert list(fitting.freshwater_starts(1)[4:8, 0]) == [0.0, 0.25, -0.25, -0.125]


def test_scaled_coordinates_round_trip():
    lo, hi = fitting.HENRY_LOWER, fitting.HENRY_UPPER
    theta = (0.3, -5.0, 6.0, 1e-4)
    assert np.allclose(fitting.to_physical(fitting.to_scaled(theta, lo, hi), lo, hi), theta, rtol=1e-14)
    assert np.allclose(fitting.to_physical([-1, -1, -1, -1], lo, hi), lo)


def test_salt_shapes_per_gas():
    """Shapes 1-4 for H2, 1-5 for CO2, CH4, N2, H2S, 1-3 for the three low-pressure gases; published shape included."""
    counts = {gas: len(fitting.salt_shapes(gas)) for gas in parameters.GASES}
    assert counts == {"H2": 4, "CH4": 5, "CO2": 5, "N2": 5, "H2S": 5, "C2H6": 3, "C3H8": 3, "n-C4H10": 3}
    cs = parameters.load_coefficients()
    for gas in parameters.GASES:
        assert cs.salt[gas].shape in fitting.salt_shapes(gas)
    assert fitting.salt_shapes("CO2")[5] == ((0, 1, 2, 5, 7, 8), (0, 1, 5, 7))


def test_salt_starts_begin_at_the_folder_coefficients():
    """N starts; the first is the published coefficients on the shape's terms; the rest are seeded."""
    salt = parameters.load_coefficients().salt["CO2"]
    starts = fitting.salt_starts("CO2", 5, salt, 10)
    assert len(starts) == 10
    terms = fitting.salt_shapes("CO2")[5]
    assert list(starts[0]) == [salt.lambda_c[i] for i in terms[0]] + [salt.zeta_c[i] for i in terms[1]]
    assert all(np.array_equal(a, b) for a, b in zip(starts, fitting.salt_starts("CO2", 5, salt, 10)))
    assert list(fitting.salt_starts("CO2", 1, salt, 1)[0]) == [salt.lambda_c[0]]
    with pytest.raises(ValueError):
        fitting.salt_starts("CO2", 5, salt, 0)


def test_salt_starts_refuse_coefficients_outside_their_shape():
    bad = parameters.SaltCoefficients(shape=1, lambda_c=(0.1, 1e-4) + (0.0,) * 8, zeta_c=(0.0,) * 10)
    with pytest.raises(ValueError):
        fitting.salt_starts("H2", 1, bad, 3)


def _rec(i, cost, z, converged=True):
    return {"start_index": i, "cost": cost, "landing_z": z, "converged": converged}


def test_agreement_rule():
    """A second converged start within the cost and landing limits is needed."""
    best, a = fitting.agreement([_rec(1, 2.0, [0.1]), _rec(2, 2.0 + 1e-9, [0.1 + 5e-5]), _rec(3, 1.0, [0.9], False)])
    assert best["start_index"] == 1 and a["agreement"] and a["agreeing_start_indices"] == [2]
    _, a = fitting.agreement([_rec(1, 2.0, [0.1]), _rec(2, 2.0, [0.1 + 2e-4])])
    assert not a["agreement"]
    best, a = fitting.agreement([_rec(1, 2.0, [0.1], False)])
    assert best is None and not a["agreement"]


#: From the fresh-water fit records of the paper (every gas, both Gamma modes,
#: steps 1-5, 52 starts each). The most evaluations a start that finished can
#: have made in each step: its optimizer count times one plus its number of
#: parameters, the most the two-point derivatives can add (steps 2 and 4: CO2,
#: Gamma fitted, start 37). And the evaluations after which the paper's 900 s
#: clock stopped a start that had still not converged (CO2, Gamma zero,
#: start 14), in steps 2 and 4 only.
MOST_EVALUATIONS_OF_A_FINISHED_START = {1: 40, 2: 305, 3: 44, 4: 335, 5: 42}
EVALUATIONS_WHEN_THE_CLOCK_STOPPED_A_START = {2: 725, 4: 724}
EVALUATION_LIMIT = 400


def _small_start(limit=1000):
    """Run one start on a cheap two-parameter objective; count every call made to it."""
    calls = {"n": 0}

    def objective(z):
        calls["n"] += 1
        return np.array([z[0] - 0.3, 2.0 * (z[1] + 0.1), z[0] * z[1]])

    return fitting.run_freshwater_start(objective, [0.5, 0.5], 2, limit), calls


def test_start_limits_follow_the_paper_fits():
    """Every step has the same limit, and the start the paper's clock stopped (unconverged) is still stopped."""
    limits = fitting.START_EVALUATION_LIMITS
    assert limits == {step: EVALUATION_LIMIT for step in (1, 2, 3, 4, 5)}
    assert all(limits[step] < n for step, n in EVALUATIONS_WHEN_THE_CLOCK_STOPPED_A_START.items())


def test_start_limit_is_above_every_finished_start():
    """No start the paper's fits finished is stopped: the limit is above the largest count any of them can have made."""
    limits = fitting.START_EVALUATION_LIMITS
    assert max(MOST_EVALUATIONS_OF_A_FINISHED_START.values()) < min(limits.values())
    assert all(MOST_EVALUATIONS_OF_A_FINISHED_START[step] < limits[step] for step in limits)


@pytest.mark.parametrize("step", [1, 2, 3, 4, 5])
def test_each_step_runs_its_starts_under_its_own_limit(step, monkeypatch):
    """A start of fit step N is given START_EVALUATION_LIMITS[N] (no fit runs: the start is replaced)."""
    given = []
    monkeypatch.setattr(fitting, "run_freshwater_start",
                        lambda objective, start, n, limit: given.append(limit) or {})
    fitting._init_freshwater_worker(None, None, [], [])
    try:
        fitting._freshwater_start_task(step, (), (-1.0,), (1.0,), 1, np.zeros(1))
    finally:
        fitting._WORKER_DATA.clear()
    assert given == [fitting.START_EVALUATION_LIMITS[step]]


def test_start_stops_after_the_evaluation_limit():
    """A start over the limit is recorded at its starting point, not converged, after exactly the limit."""
    record, calls = _small_start(limit=5)
    assert record["evaluation_limited"] and not record["converged"]
    assert record["landing_z"] == record["start_z"] == [0.5, 0.5]
    assert record["evaluations"] == record["nfev"] == 5
    assert calls["n"] == 6  # the 5 evaluations, then the cost at the starting point


def test_start_limit_does_not_depend_on_the_clock(monkeypatch):
    """A start under the limit finishes however slow the computer is (the clock jumps an hour per call)."""
    clock = {"t": 0.0}

    def slow_clock():
        clock["t"] += 3600.0
        return clock["t"]

    monkeypatch.setattr("time.monotonic", slow_clock)
    monkeypatch.setattr("time.perf_counter", slow_clock)
    record, calls = _small_start()
    assert record["converged"] and not record["evaluation_limited"]
    assert record["evaluations"] == calls["n"] - 1  # every call but the final cost at the landing
    assert record["nfev"] < record["evaluations"] <= 3 * record["nfev"]  # derivative calls counted, at most 2 per step
    exact, _ = _small_start(limit=record["evaluations"])  # a limit equal to the need does not stop the start
    assert exact["converged"] and exact["landing_z"] == record["landing_z"]


def test_settling_check_limits():
    s2 = {"aad_pct": 5.0, "ssr": 1.0, "predictions": {0: 1.0, 1: 2.0}}
    s4 = {"aad_pct": 5.05, "ssr": 1.004, "predictions": {0: 1.009, 1: 2.0}}
    w3 = {"predictions": {0: 0.01}}
    w5 = {"predictions": {0: 0.01004}}
    assert fitting.settling_check(0.5, 0.504, s2, s4, w3, w5)["passed"]
    assert not fitting.settling_check(0.5, 0.506, s2, s4, w3, w5)["checks"]["kij"]
    assert not fitting.settling_check(0.5, 0.5, s2, s4, w3, {"predictions": {0: 0.0101}})["passed"]
    assert not fitting.settling_check(0.5, 0.5, s2, s4, w3, w5, any_failed_point=True)["passed"]


@pytest.mark.parametrize("gas", ["H2", "N2"])
def test_water_terms_cache_leaves_every_residual_unchanged(gas):
    """Fit steps 1, 4, 5 and the salt leg give the same residuals, bit for bit, with and without the cache."""
    cs = parameters.load_coefficients()
    g, w, c, salt = cs.components[gas], cs.components["H2O"], cs.freshwater[gas], cs.salt[gas]
    sol, wat = fitting.freshwater_points(gas)
    cache = fitting.build_water_terms_cache(w, sol + wat)
    assert len(cache) == len({(p[0], p[1]) for p in sol + wat})
    n_h = 3 if cs.Gamma_mode[gas] == "zero" else 4
    for factor in (1.0, 1.0 + 1e-3, 1.0 - 2e-3):
        for step, theta, fixed in ((1, (c.kij,), ()), (4, tuple(c)[:n_h], (c.kij,)), (5, (c.kij,), tuple(c)[:4])):
            theta = tuple(np.asarray(theta) * factor)
            plain = fitting.step_residuals(step, theta, fixed, g, w, sol, wat)
            cached = fitting.step_residuals(step, theta, fixed, g, w, sol, wat, water_terms_cache=cache)
            assert np.array_equal(plain, cached), (step, factor)
    assert len(cache) == len({(p[0], p[1]) for p in sol + wat})  # keyed on the state only
    points = fitting.salt_points(gas, g, w, c)
    salt_cache = fitting.build_water_terms_cache(w, points)
    terms = fitting.salt_shapes(gas)[salt.shape]
    v = np.asarray([salt.lambda_c[i] for i in terms[0]] + [salt.zeta_c[i] for i in terms[1]]) * 1.01
    assert np.array_equal(fitting.salt_residuals(v, terms, g, w, c, points),
                          fitting.salt_residuals(v, terms, g, w, c, points, water_terms_cache=salt_cache))


def test_water_terms_cache_skips_a_failed_state():
    """A state without a liquid-water reference is not stored and fails again on every call."""
    from aquasolx import freshwater_model as fw
    w = parameters.load_coefficients().components["H2O"]
    good, bad = (323.15, 1.0e7), (453.15, 1.0e5)  # bad: below the vapour pressure of water
    cache = fitting.build_water_terms_cache(w, [good, bad])
    assert list(cache) == [good]
    assert cache[good] == fw.water_terms(*good, w)
    for _ in range(2):
        with pytest.raises(fw.SolutionFailure):
            fw.cached_water_terms(*bad, w, cache)
    assert list(cache) == [good]


def test_coefficient_folder_writer(tmp_path):
    """Only the fitted gas's row changes; the engine reads the folder; published/ is refused."""
    new = {"eta": 0.5, "tau": -2.5, "beta": 4.0, "Gamma": 0.0, "kij": 0.55}
    folder = fitting.write_coefficient_folder(parameters.DEFAULT_COEFFICIENTS_DIR, tmp_path / "fit",
                                              freshwater={"H2": (new, "zero")},
                                              salt={"N2": (3, (1.0,) + (0.0,) * 9, (0.0,) * 10)})
    fit, pub = parameters.load_coefficients(folder), parameters.load_coefficients()
    assert tuple(fit.freshwater["H2"]) == (0.5, -2.5, 4.0, 0.0, 0.55)
    assert fit.salt["N2"].lambda_c[0] == 1.0 and fit.salt["N2"].shape == 3
    assert all(fit.freshwater[g] == pub.freshwater[g] for g in parameters.GASES if g != "H2")
    assert all(fit.salt[g] == pub.salt[g] for g in parameters.GASES if g != "N2")
    with pytest.raises(ValueError):
        fitting.write_coefficient_folder(parameters.DEFAULT_COEFFICIENTS_DIR, parameters.DEFAULT_COEFFICIENTS_DIR)
