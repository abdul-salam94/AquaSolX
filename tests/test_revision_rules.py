"""R3A result checks of the A-9 shape set and fail-closed Gamma choice."""
import pytest
from aquasolx import fitting, validation


def test_shape5_is_zeta_free_for_every_gas():
    for gas in fitting.parameters.GASES:
        shapes = fitting.salt_shapes(gas)
        assert shapes[5] == ((0, 1, 2), ())
        assert list(shapes) == ([1, 2, 5, 3] if gas in fitting.LOW_PRESSURE_SALT_GASES
                                else [1, 2, 5, 3, 4])


def test_unsettled_zero_mode_cannot_be_adopted():
    m = dict(settled=False, fit_success=True, median_held_out_aad_pct=1.,
             fold_held_out_aad_pct=[1.] * 5)
    with pytest.raises(ValueError, match="settle"):
        validation.select_gamma_mode(m, dict(m, settled=True, median_held_out_aad_pct=2.))


def test_extra_round_step_objectives_are_supported():
    with pytest.raises(ValueError, match="step"):
        fitting.step_residuals(26, (), (), None, None, [], [])
    assert fitting.MAX_FRESHWATER_ROUNDS == 12


@pytest.mark.parametrize("gas,expected", [
    ("C3H8", (-0.84, 0.90, 1.68)),
    ("n-C4H10", (-7.06, 8.58, 17.59)),
])
def test_heavy_gas_henry_reference_results(gas, expected):
    """SI Table S5.1: half a printed 0.01 percentage point is the tolerance."""
    from aquasolx.scoring import henry_comparison
    result = henry_comparison(gas)
    for key, value in zip(("mean_signed_dev_pct", "mean_abs_dev_pct", "max_abs_dev_pct"), expected):
        assert result[key] == pytest.approx(value, rel=0, abs=0.005)
