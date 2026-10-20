"""
Light unit tests, one concept each.

Run from the repository folder:  python -m pytest -q tests

Reference values: IAPWS-IF97 verification values printed in the IAPWS release
R7-97(2012); the normal boiling point of water; and four model values stored in
tests/unit_values.csv (computed by the reference implementation of the paper's
model and checked equal to this engine).

Other chloride salts: the full-ion salt term against the NaCl salt term, the
water-activity rule, and the dissolved gas at measured brine compositions
stored in tests/other_salt_values.csv (computed by the reference
implementation and checked equal to this engine).

Comparison models: values printed in each model's own paper
(tests/comparison_paper_values.csv, with the precision they are printed to or
the paper's stated fit quality); the transcriptions of the same correlations in
the Burgoyne and Nielsen (2027) code shipped in aquasolx/third_party; identities
of the papers; and one stored value for each model whose paper prints no value
for a light check (tests/comparison_unit_values.csv, checked equal to the
reference implementation within 1e-10).
"""

import csv
import math
from pathlib import Path

import numpy as np
import pytest

import aquasolx
from aquasolx import equation_of_state as eos
from aquasolx import freshwater_model as fw
from aquasolx import parameters
from aquasolx import salt_model as sm
from aquasolx import scoring
from aquasolx import water_properties as wp
from aquasolx import comparison as cmp
from aquasolx.comparison import (akinfiev_2016, chabab_2024, duan_mao_2006, duan_sun_2003, duan_sun_liu_zhu_2007,
                                 li_2015, mao_duan_2006, torin_ollarves_trusler_2021, wang_2026)
from aquasolx.third_party import sw_refresh

HERE = Path(__file__).resolve().parent
MODEL_RTOL = 1e-10       # stored model values: same arithmetic, last-digit differences only
IF97_RTOL = 1e-8         # IF97 release verification values are printed to 9 significant digits


def _unit_values():
    with open(HERE / "unit_values.csv", newline="", encoding="utf-8") as fh:
        return {row["quantity"]: row for row in csv.DictReader(fh)}


# =============================================================================
# Water properties
# =============================================================================

@pytest.mark.parametrize("T_K, p_MPa", [(300.0, 0.353658941e-2), (500.0, 2.63889776), (600.0, 12.3443146)])
def test_if97_saturation_pressure(T_K, p_MPa):
    """IF97 saturation pressure equals the IAPWS release verification values."""
    assert wp.p_sat_if97_Pa(T_K) == pytest.approx(p_MPa * 1e6, rel=IF97_RTOL)


@pytest.mark.parametrize("T_K, P_MPa, v_m3_kg",
                         [(300.0, 3.0, 0.100215168e-2), (300.0, 80.0, 0.971180894e-3), (500.0, 3.0, 0.120241800e-2)])
def test_if97_liquid_density(T_K, P_MPa, v_m3_kg):
    """IF97 Region 1 liquid density equals 1/v of the IAPWS release verification values."""
    assert wp.rho_liquid_if97_kg_m3(T_K, P_MPa * 1e6) == pytest.approx(1.0 / v_m3_kg, rel=IF97_RTOL)


def test_brine_vapour_pressure_pure_water_limit():
    """At zero salt the Shibue (2003) vapour pressure gives 0.101325 MPa at the normal boiling point (373.124 K)."""
    assert wp.p_sat_brine_shibue_MPa(373.124, 0.0) == pytest.approx(0.101325, rel=1e-4)


def test_brine_lowers_vapour_pressure():
    """NaCl lowers the vapour pressure of water."""
    assert wp.p_sat_brine_shibue_MPa(323.15, 2.0) < wp.p_sat_brine_shibue_MPa(323.15, 0.0)


# =============================================================================
# Equation of state
# =============================================================================

def test_ideal_gas_limit():
    """At very low pressure a pure gas is ideal: ln(phi) tends to zero."""
    ch4 = parameters.load_coefficients().components["CH4"]
    assert abs(eos.ln_phi_mixture(300.0, 1.0, [1.0], [ch4], np.zeros((1, 1)))[0]) < 1e-6


def test_pure_gas_fugacity_coefficient():
    """ln(phi) of pure CH4 at 300 K and 10 MPa equals the stored model value."""
    ref = _unit_values()["ln_phi_pure_CH4_stable"]
    ch4 = parameters.load_coefficients().components["CH4"]
    value = eos.ln_phi_mixture(float(ref["T_K"]), float(ref["P_Pa"]), [1.0], [ch4], np.zeros((1, 1)))[0]
    assert value == pytest.approx(float(ref["value"]), rel=MODEL_RTOL)


# =============================================================================
# Henry constant and salt term
# =============================================================================

def test_henry_constant():
    """ln(k_H / bar) of H2 at 323.15 K and 10 MPa equals the stored model value."""
    ref = _unit_values()["ln_henry_constant_bar_H2"]
    coeffs = parameters.load_coefficients()
    terms = fw.water_terms(float(ref["T_K"]), float(ref["P_Pa"]), coeffs.components["H2O"])
    c = coeffs.freshwater["H2"]
    value = fw.ln_henry_constant_bar(c.eta, c.tau, c.beta, c.Gamma, terms["ln_f0"], terms["ln_rt_rho"],
                                     terms["rho_g_cm3"], terms["P_bar"], terms["sqrt_1000_over_T"])
    assert value == pytest.approx(float(ref["value"]), rel=MODEL_RTOL)


def test_salt_term():
    """ln(gamma) of CO2 in 2 mol/kg NaCl at 323.15 K and 10 MPa equals the stored model value."""
    ref = _unit_values()["ln_gamma_CO2"]
    salt = parameters.load_coefficients().salt["CO2"]
    value = sm.ln_gamma_nacl(float(ref["T_K"]), float(ref["P_Pa"]), float(ref["m_NaCl"]), salt)
    assert value == pytest.approx(float(ref["value"]), rel=MODEL_RTOL)


def test_brine_water_activity():
    """The water activity of 2 mol/kg NaCl brine at 323.15 K equals the stored model value."""
    ref = _unit_values()["brine_water_activity"]
    water = parameters.load_coefficients().components["H2O"]
    value, in_range = sm.brine_water_activity(float(ref["T_K"]), float(ref["m_NaCl"]), water)
    assert in_range
    assert value == pytest.approx(float(ref["value"]), rel=MODEL_RTOL)


def test_salt_term_zero_in_pure_water():
    """In pure water the salt term is exactly zero and the water activity exactly one."""
    coeffs = parameters.load_coefficients()
    assert sm.ln_gamma_nacl(323.15, 10e6, 0.0, coeffs.salt["CO2"]) == 0.0
    assert sm.brine_water_activity(323.15, 0.0, coeffs.components["H2O"])[0] == 1.0


# =============================================================================
# Input checks and limits
# =============================================================================

def test_unknown_gas_refused():
    """An unknown gas raises ValueError naming the supported gases."""
    with pytest.raises(ValueError, match="Supported"):
        aquasolx.solubility("Ar", 323.15, 10e6)


def test_negative_molality_refused():
    """A negative NaCl molality raises ValueError."""
    with pytest.raises(ValueError):
        aquasolx.solubility("H2", 323.15, 10e6, m_NaCl=-1.0)


def test_unknown_root_refused():
    """A root option other than vapour or stable raises ValueError."""
    with pytest.raises(ValueError, match="root"):
        aquasolx.water_content("H2", 323.15, 10e6, root="liquid")


@pytest.mark.parametrize("T_K, P_Pa, m_NaCl", [(480.0, 10e6, 0.0),    # above the fitted temperature
                                               (323.15, 90e6, 0.0),   # above the fitted pressure
                                               (323.15, 10e6, 6.0)])  # above the fitted molality
@pytest.mark.filterwarnings("ignore::UserWarning")  # 480 K is also in the reduced-accuracy tier
def test_outside_limits_refused(T_K, P_Pa, m_NaCl):
    """A state outside the H2 limits is refused with ValueError."""
    with pytest.raises(ValueError, match="outside the model's limits"):
        aquasolx.solubility("H2", T_K, P_Pa, m_NaCl)


def test_outside_limits_extrapolated_with_warning():
    """With allow_extrapolation=True a state outside the limits is solved with a RuntimeWarning."""
    with pytest.warns(RuntimeWarning):
        result = aquasolx.solve("H2", 323.15, 90e6, allow_extrapolation=True)
    assert result.extrapolated and 0.0 < result.x_gas < 1.0


def test_below_water_saturation_refused():
    """A pressure below the water saturation pressure has no liquid-water reference state and is refused."""
    with pytest.raises(aquasolx.SolutionFailure) as info:
        aquasolx.solubility("CO2", 473.15, 0.5e6)   # p_sat(473.15 K) is about 1.55 MPa
    assert info.value.failure_class == "water_reference_failure"


# =============================================================================
# Root option
# =============================================================================

def test_vapour_root_equals_stable_root_where_one_root():
    """For H2 the cubic has one root, so the vapour-root (default) and stable-root water contents are equal."""
    assert aquasolx.water_content("H2", 323.15, 10e6) == aquasolx.water_content("H2", 323.15, 10e6, root="stable")


def test_vapour_root_differs_near_three_phase():
    """Near the H2S condensation pressure (273.15 K, 1.735 MPa) the vapour and stable roots give different water contents."""
    vapour = aquasolx.water_content("H2S", 273.15, 1.735e6)
    stable = aquasolx.water_content("H2S", 273.15, 1.735e6, root="stable")
    assert stable > 10.0 * vapour


# =============================================================================
# Comparison models: one light check per model
# =============================================================================

def _rows(name):
    with open(HERE / name, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


PAPER_ROWS = _rows("comparison_paper_values.csv")
STORED_ROWS = _rows("comparison_unit_values.csv")

# Quantities of comparison_paper_values.csv:
#   m_gas            gas molality, mol/kg water (extras["m_gas"] of a full solubility model)
#   ln_kH_GPa        ln(k_H / 1 GPa) of a Henry's-constant model
#   m_gas_water_ref  a pure-water molality printed in the paper, used only as the reference of m_gas_brine rows
#   m_gas_brine      a brine molality printed in the paper, predicted by a k_s model from the printed pure-water
#                    molality at the same (T, P): m_brine = m_water exp(-k_s m_NaCl). Used only where the
#                    paper's own equation makes this exact (pure-water vapour pressure in the gas phase); the
#                    tolerance is the sum of the two rows' printed precisions.
PAPER_REFS = {(r["model"], r["gas"], r["T_K"], r["P_Pa"]): r for r in PAPER_ROWS if r["quantity"] == "m_gas_water_ref"}
PAPER_CHECKS = [r for r in PAPER_ROWS if r["quantity"] != "m_gas_water_ref"]


@pytest.mark.parametrize("row", PAPER_CHECKS,
                         ids=lambda r: f"{r['model']}-{r['gas']}-{r['T_K']}K-{float(r['P_Pa']) / 1e5:g}bar-m{r['m_NaCl']}")
def test_comparison_model_reproduces_its_paper(row):
    """The model reproduces a value printed in its own paper, to the printed precision or stated fit quality."""
    p = cmp.predict(row["model"], row["gas"], float(row["T_K"]), float(row["P_Pa"]), float(row["m_NaCl"]))
    assert p.status == "ok"
    printed, tol = float(row["printed"]), float(row["tolerance"])
    if row["quantity"] == "m_gas":
        got = p.extras["m_gas"]
    elif row["quantity"] == "ln_kH_GPa":
        assert p.quantity == "k_H"
        got = np.log(p.value / 1.0e9)
    elif row["quantity"] == "m_gas_brine":
        assert p.quantity == "k_s"
        ref = PAPER_REFS[(row["model"], row["gas"], row["T_K"], row["P_Pa"])]
        assert row["tolerance_kind"] == "rel" and ref["tolerance_kind"] == "rel"
        got = float(ref["printed"]) * np.exp(-p.value * float(row["m_NaCl"]))
        tol += float(ref["tolerance"])
    else:
        raise AssertionError(f"unknown quantity {row['quantity']!r}")
    dev = abs(got / printed - 1.0) if row["tolerance_kind"] == "rel" else abs(got - printed)
    assert dev <= tol


def test_every_paper_reference_value_is_used():
    """Every printed pure-water reference value serves at least one printed brine value."""
    used = {(r["model"], r["gas"], r["T_K"], r["P_Pa"]) for r in PAPER_CHECKS if r["quantity"] == "m_gas_brine"}
    assert set(PAPER_REFS) == used


def test_every_comparison_model_has_a_unit_check():
    """Every comparison model is covered by one of the light checks below."""
    covered = {r["model"] for r in PAPER_ROWS} | {r["model"] for r in STORED_ROWS}
    covered |= {"duan_sun_2003_ks", "duan_mao_2006_ch4_ks", "duan_sun_liu_zhu_2007_h2s_ks", "mao_duan_2006_ks",
                "torin_ollarves_trusler_2021_ks", "wang_2026", "wang_2026_ks", "chabab_2024", "dubessy_2005_ks",
                "akinfiev_2016_ks", "li_2015_ks"}
    assert covered == set(cmp.model_names())


@pytest.mark.parametrize("name, lam, xi", [
    ("duan_sun_2003_ks", lambda T, P: duan_sun_2003.par(duan_sun_2003.LAMBDA_COEFFS, T, P),
     lambda T, P: duan_sun_2003.par(duan_sun_2003.ZETA_COEFFS, T, P)),
    ("duan_mao_2006_ch4_ks", duan_mao_2006.lambda_ch4_na, duan_mao_2006.xi_ch4_na_cl),
    ("duan_sun_liu_zhu_2007_h2s_ks", duan_sun_liu_zhu_2007.lambda_h2s_na, duan_sun_liu_zhu_2007.zeta_h2s_nacl),
    ("mao_duan_2006_ks", mao_duan_2006.lambda_Na, mao_duan_2006.xi_Na_Cl),
])
def test_pitzer_sechenov_coefficient(name, lam, xi):
    """The k_s of a Pitzer salt term is 2 lambda + m xi (natural log, molality) of the same model's Par(T, P)."""
    model = cmp.get_model(name)
    gas = model.gases[0]
    for m in (0.0, 1.0, 3.0):
        p = model.predict(gas, 333.15, 50.0e5, m)
        assert p.status == "ok" and p.quantity == "k_s"
        assert p.value == pytest.approx(2.0 * lam(333.15, 50.0) + m * xi(333.15, 50.0), rel=1e-13)


@pytest.mark.parametrize("T_K", [298.15, 323.15, 373.15])
def test_torin_ollarves_sechenov_equals_third_party_transcription(T_K):
    """Torin-Ollarves and Trusler (2021) Eq. (22) equals its transcription in the Burgoyne and Nielsen code."""
    engine, _ = sw_refresh.load_engine()
    p = cmp.predict("torin_ollarves_trusler_2021_ks", "H2", T_K, 1.0e6, 1.0)
    assert p.value == pytest.approx(engine.sechenov_TO(T_K, log10_basis=False), abs=1e-12)


@pytest.mark.parametrize("gas, T_K, m", [("CO2", 298.15, 0.5), ("CO2", 473.15, 6.0), ("H2S", 373.15, 2.0)])
def test_dubessy_equals_third_party_transcription(gas, T_K, m):
    """Dubessy et al. (2005) Table 9 equals its transcription in the Burgoyne and Nielsen code (log10 basis)."""
    _, salting = sw_refresh.load_engine()
    ref = salting.ks_dubessy_co2(T_K, m) if gas == "CO2" else salting.ks_dubessy_h2s(T_K, m)
    p = cmp.predict("dubessy_2005_ks", gas, T_K, 50.0e5, m)
    assert p.extras["k_s_log10_basis"] == pytest.approx(ref, abs=1e-12)
    assert p.value == pytest.approx(ref * np.log(10.0), rel=1e-12)


def test_akinfiev_equals_third_party_transcription():
    """Akinfiev et al. (2016): B_se equals the Burgoyne and Nielsen code; k_s = 2 B_se + 6 m_s C_sse."""
    _, salting = sw_refresh.load_engine()
    for T_K in (283.15, 423.15, 573.15):
        assert akinfiev_2016.B_se(T_K) == pytest.approx(salting._akinfiev_B_se(T_K), abs=1e-12)
    dilute = cmp.predict("akinfiev_2016_ks", "H2S", 323.15, 10.0e6, 1.0)
    at_ms = cmp.predict("akinfiev_2016_ks", "H2S", 323.15, 10.0e6, 1.0, m_solute=0.35)
    assert dilute.value == pytest.approx(2.0 * akinfiev_2016.B_se(323.15), rel=1e-12)
    assert at_ms.value == pytest.approx(dilute.value + 6.0 * 0.35 * akinfiev_2016.C["C_sse"], rel=1e-12)


def test_chabab_kij_equals_third_party_transcription_in_fresh_water():
    """The Chabab et al. (2024) k_ij equals the Burgoyne and Nielsen function of it in fresh water, where the
    alpha constants do not enter; in brine the two differ, because that code rounds alpha0 and alpha1."""
    engine, _ = sw_refresh.load_engine()
    for T_K in (298.15, 373.15):
        assert chabab_2024.kij_chabab_2024(T_K, 0.0) == pytest.approx(engine.kij_aq_chabab_2023(T_K, 0.0), abs=1e-12)
        assert abs(chabab_2024.kij_chabab_2024(T_K, 3.0) - engine.kij_aq_chabab_2023(T_K, 3.0)) > 1e-5


def test_chabab_kij_follows_the_printed_equation_and_table_5():
    """Chabab et al. (2024) Eq. (12) with Table 5 as printed (D0-D3, alpha0, alpha1, T_c = 33.145 K)."""
    d0, d1, d2, d3 = -2.11917, 0.14888, -13.01835, -0.43946
    alpha0, alpha1 = -2.26322e-2, -4.4736e-3
    T_K, m = 323.15, 2.0
    Tr = T_K / 33.145
    expected = d0 * (1.0 + alpha0 * m) + d1 * Tr * (1.0 + alpha1 * m) + d2 * math.exp(d3 * Tr)
    assert math.isclose(chabab_2024.kij_chabab_2024(T_K, m), expected, rel_tol=1e-12, abs_tol=0.0)
    p = cmp.predict("chabab_2024", "H2", T_K, 10.0e6, m)
    assert p.status == "ok"
    assert math.isclose(p.extras["kij_aq"], expected, rel_tol=1e-12, abs_tol=0.0)


def test_li_sechenov_is_ln_gamma_over_m():
    """Li et al. (2015): k_s m equals ln gamma of Eq. (15)."""
    for gas in ("CH4", "C2H6", "C3H8", "n-C4H10"):
        p = cmp.predict("li_2015_ks", gas, 350.0, 50.0e5, 2.0)
        assert p.value * 2.0 == pytest.approx(li_2015.ln_gamma(gas, 350.0, 50.0e5, 2.0), rel=1e-12)


def test_wang_water_vapour_pressure_against_iapws95():
    """Wang et al. (2026) Eq. (8) is within 0.1 % (mean) of IAPWS-95 over 273-443 K (the paper states 0.076 %)."""
    errs = [abs(wang_2026.water_psat_MPa(T) / (wp.p_sat_iapws95_Pa(T) * 1.0e-6) - 1.0)
            for T in (273.15 + 10.0 * j for j in range(18))]
    assert sum(errs) / len(errs) <= 0.001


def test_wang_h2_salting_out_matches_torin_ollarves():
    """Wang et al. (2026) H2 k_s is within 1 % of Torin-Ollarves and Trusler (2021), as the paper's Table 6 states."""
    for T_K in (283.15, 298.15, 323.15):
        wang = cmp.predict("wang_2026_ks", "H2", T_K, 1.0e6, 1.0).value
        assert abs(wang / torin_ollarves_trusler_2021.ks_kg_per_mol(T_K) - 1.0) < 0.01


@pytest.mark.parametrize("row", STORED_ROWS, ids=lambda r: r["model"])
def test_comparison_model_stored_value(row):
    """A model whose paper prints no value for a light check gives the stored value."""
    p = cmp.predict(row["model"], row["gas"], float(row["T_K"]), float(row["P_Pa"]), float(row["m_NaCl"]))
    assert p.status == "ok" and p.quantity == row["quantity"]
    assert p.value == pytest.approx(float(row["value"]), rel=MODEL_RTOL)


def test_comparison_validity_behaviour():
    """Outside the stated box a model refuses; ignore_stated_range evaluates it; an uncovered gas is a status."""
    assert cmp.predict("zg_kooi_2012", "CO2", 400.0, 10e6).status == "outside_stated_range"
    forced = cmp.predict("zg_kooi_2012", "CO2", 400.0, 10e6, ignore_stated_range=True)
    assert forced.status == "ok" and forced.value > 0.0
    assert cmp.predict("zg_kooi_2012", "H2", 323.15, 10e6).status == "gas_not_covered"
    assert cmp.predict("fernandez_prini_2003", "H2", 323.15, 1e5, 1.0).status == "outside_stated_range"
    with pytest.raises(ValueError):
        cmp.predict("no_such_model", "CO2", 323.15, 10e6)
    with pytest.raises(ValueError):
        cmp.predict("zg_kooi_2012", "Ar", 323.15, 10e6)


# =============================================================================
# Other chloride salts (prediction with the NaCl-fitted model)
# =============================================================================
#
# tests/other_salt_values.csv holds the dissolved gas of the other-salt
# prediction at measured brine compositions, computed by the reference
# implementation of the paper's model and checked equal to this engine.

def _other_salt_values():
    with open(HERE / "other_salt_values.csv", newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


OTHER_SALT_ROWS = _other_salt_values()


def _ions(row):
    return {ion: float(row[f"m_{ion}"]) for ion in sm.CHLORIDE_IONS}


def test_mole_fraction_water_activity():
    """a_w = 55.508 / (55.508 + sum of ion molalities): a 1 mol/kg CaCl2 brine counts 3 mol/kg of ions."""
    assert sm.water_activity_mole_fraction({"Ca": 1.0, "Cl": 2.0}) == pytest.approx(55.508 / 58.508, rel=1e-15)
    assert sm.water_activity_mole_fraction({}) == 1.0


def test_chloride_salt_term_reduces_to_nacl():
    """The full-ion salt term equals the NaCl salt term for an NaCl brine and is 0 in pure water."""
    salt = aquasolx.load_coefficients().salt["CO2"]
    for m in (0.5, 2.0, 5.0):
        assert sm.ln_gamma_chloride(350.0, 20e6, {"Na": m, "Cl": m}, salt) == pytest.approx(
            sm.ln_gamma_nacl(350.0, 20e6, m, salt), rel=1e-14)
    assert sm.ln_gamma_chloride(350.0, 20e6, {}, salt) == 0.0


def test_given_water_activity_reproduces_nacl_path():
    """Passing the NaCl water activity to the brine solve reproduces the NaCl solubility."""
    coeffs = aquasolx.load_coefficients()
    water, gas = coeffs.components[parameters.WATER], coeffs.components["CH4"]
    T, P, m = 330.0, 15e6, 2.0
    a_w, _ = sm.brine_water_activity(T, m, water)
    ln_g = sm.ln_gamma_nacl(T, P, m, coeffs.salt["CH4"])
    m_given, _, _ = sm.solve_brine_state(gas, water, coeffs.freshwater["CH4"], T, P, ln_g, m, water_activity=a_w)
    assert m_given == pytest.approx(aquasolx.solubility("CH4", T, P, m)[1], rel=1e-14)


def test_other_salt_refuses_nacl_only_and_unknown_ions():
    """NaCl-only brine, a brine with no chloride and an ion outside the chloride set are refused."""
    with pytest.raises(ValueError):
        aquasolx.solubility_other_salt("CO2", 320.0, 10e6, {"Na": 1.0, "Cl": 1.0})
    with pytest.raises(ValueError):
        aquasolx.solubility_other_salt("CO2", 320.0, 10e6, {"K": 1.0})
    with pytest.raises(ValueError):
        aquasolx.solubility_other_salt("CO2", 320.0, 10e6, {"Ca": 1.0, "Cl": 2.0, "SO4": 0.1})


@pytest.mark.parametrize("row", OTHER_SALT_ROWS, ids=lambda r: f"{r['gas']}-{r['T_K']}K")
def test_other_salt_stored_values(row):
    """The other-salt prediction gives the stored molality and water activity, or refuses where stored."""
    T, P = float(row["T_K"]), float(row["P_Pa"])
    if row["refused"]:
        with pytest.raises(fw.SolutionFailure) as err:
            aquasolx.solubility_other_salt(row["gas"], T, P, _ions(row))
        assert scoring.refusal_reason(err.value) == row["refused"]
        return
    m_gas, a_w = aquasolx.solubility_other_salt(row["gas"], T, P, _ions(row))
    assert m_gas == pytest.approx(float(row["m_gas"]), rel=MODEL_RTOL)
    assert a_w == pytest.approx(float(row["a_w"]), rel=MODEL_RTOL)


# =============================================================================
# Scores on the shipped data: deviation arithmetic
# =============================================================================

def test_deviation_and_aad_bias():
    """dev = 100 (m_calc / m_measured - 1); AAD is the mean |dev| and bias the mean dev."""
    assert scoring.deviation_pct(1.1, 1.0) == pytest.approx(10.0, rel=1e-12)
    assert scoring.aad_bias_pct([10.0, -20.0]) == (15.0, -5.0)
    assert scoring.aad_bias_pct([]) == (None, None)


# =============================================================================
# Helpers of the reproduce route
# =============================================================================

def test_henry_constant_on_the_saturation_line():
    """The model's Henry constant at p_sat(T): this engine's value for H2 at 298.15 K (Table S2 of the paper
    reproduces at its printed precision), and it falls with temperature over 273-298 K for every gas, as k_H does."""
    assert math.isclose(sm.henry_constant_saturation_Pa("H2", 298.15), 7178064823.27107, rel_tol=1e-10)
    for gas in parameters.GASES:
        assert sm.henry_constant_saturation_Pa(gas, 298.15) > sm.henry_constant_saturation_Pa(gas, 273.15)


def test_phase_choice_follows_the_condensation_of_co2():
    """At 298.15 K the CO2-rich phase is vapour-like at 5 MPa and liquid-like at 7 MPa, on both sides."""
    assert sm.phase_choice("CO2", 298.15, 5.0e6) == ("vapour", 1, "vapour", 1)
    assert sm.phase_choice("CO2", 298.15, 7.0e6)[0::2] == ("liquid", "liquid")
    assert sm.phase_choice("CO2", 298.15, 100.0) == (None, None, None, None)   # below p_sat: no state


def test_phase_switch_is_bracketed_to_the_tolerance():
    """The CO2 switch at 298.15 K is found once per side, bracketed to 1e-6 relative near 6.4 MPa."""
    extra, found = sm.phase_switches("CO2", 298.15, [5.0, 6.0, 7.0])
    sides = {f["side"] for f in found}
    assert sides == {"pure gas", "wet gas"}
    for f in found:
        assert 6.0 < f["P_lo"] < f["P_hi"] < 7.0 and f["P_hi"] / f["P_lo"] - 1.0 <= 1e-6
        assert (f["from"], f["to"]) == ("vapour", "liquid")
    assert all(5.0 < P < 7.0 for P in extra)


def test_sechenov_pairs_and_screen():
    """Pairs: same source, |dT| <= 0.05 K, |dP|/P <= 0.002; k_s = mean ln(x_fresh / x_brine) / m; the screen."""
    def pt(source, T, P, m_nacl, m):
        return {"source": source, "T_K": T, "P_MPa": P, "m_NaCl": m_nacl, "m_measured": m, "m_this_work": m}
    fresh = [pt("A", 300.0, 10.0, 0.0, 0.10), pt("A", 300.04, 10.01, 0.0, 0.10), pt("B", 300.0, 10.0, 0.0, 0.2)]
    brine = [pt("A", 300.0, 10.0, 1.0, 0.08), pt("A", 300.0, 10.0, 0.05, 0.099), pt("A", 300.2, 10.0, 1.0, 0.08),
             pt("A", 300.0, 10.0, 0.5, 0.11)]
    kept, counts = scoring.sechenov_pairs(fresh, brine)
    assert counts == {"pairs": 3, "below_molality_floor": 1, "outside_band": 1, "kept": 1}
    x = lambda m: m / (m + 55.508)  # noqa: E731
    assert math.isclose(kept[0]["ks_measured"], math.log(x(0.10) / x(0.08)), rel_tol=1e-12)
    assert len(kept[0]["partners"]) == 2


def test_score_points_reasons():
    """A point with no measured value has no usable value; a point beyond the limits is outside the fitted range
    unless extrapolation is allowed."""
    row = {"T_K": 523.15, "P_MPa": 10.0, "m_gas_mol_per_kg": 0.05}
    assert scoring.score_points("H2", [dict(row, m_gas_mol_per_kg=None)])[0]["reason"] == scoring.NO_USABLE_VALUE
    assert scoring.score_points("H2", [row])[0]["reason"] == scoring.OUTSIDE_FITTED_RANGE
    scored = scoring.score_points("H2", [row], allow_extrapolation=True)[0]
    assert scored["reason"] == "" and scored["m_calc"] > 0.0


def test_root_difference_from_given_molalities():
    """The root table counts the points whose two roots differ by more than the threshold."""
    n = {m: len(scoring.calibration_rows("n-C4H10", m)) for m in scoring.MEDIA}
    mol = {"n-C4H10": {m: ([1.0] * n[m], [1.0] * n[m]) for m in scoring.MEDIA}}
    mol["n-C4H10"][scoring.FRESH_WATER] = ([1.0] * n[scoring.FRESH_WATER],
                                           [1.02, 1.005] + [1.0] * (n[scoring.FRESH_WATER] - 2))
    t = scoring.root_difference_table(gases=("n-C4H10",), molalities=mol)
    assert t["total"]["n_rows_over_threshold"] == 1
    assert math.isclose(t["gases"]["n-C4H10"][scoring.FRESH_WATER]["max_diff_pct"], 2.0, rel_tol=1e-9)


def test_figure_box_isotherms_and_grids():
    """Isotherms every 25 K from 273.15 K inside the range widened by 12.5 K; curve grids keep the box ends."""
    from pipeline import figures
    pts = [figures.Point(1, "A", "A/A-a", 280.0, 0.5, 0.0, 0.01), figures.Point(2, "A", "A/A-a", 330.0, 20.0, 0.0, 0.02)]
    box = figures.Box(pts, False)
    assert box.isotherms() == [273.15, 298.15, 323.15]
    grid = box.pressure_grid()
    assert len(grid) == figures.N_LOG + figures.N_LIN + 1 and grid[0] == 0.5 and grid[-1] == 20.0
    logs = box.log_pressures()
    assert len(logs) == figures.N_P and logs[0] == 0.5 and logs[-1] == 20.0
    assert figures.nearest_isotherm(285.65, box.isotherms()) == 273.15        # a tie goes to the colder one
    assert figures.nearest_isotherm(340.0, [298.15]) is None


def test_figure_source_cap_and_salinity_groups():
    """At most four series per panel (the H2 benchmark first); salinity groups at least 0.5 mol/kg apart."""
    from pipeline import figures
    def p(row, unit, m=0.0):
        return figures.Point(row, unit.split("/")[0], unit, 300.0, 1.0, m, 0.01)
    pts = [p(i, u) for i, u in enumerate(["X/X-a"] * 5 + ["Y/Y-a"] * 4 + ["Z/Z-a"] * 3 + ["W/W-a"] * 2
                                         + ["Wiebe1934/Wiebe1934-a"])]
    shown, kept = figures.panel_sources("H2", pts)
    assert kept == ["Wiebe1934/Wiebe1934-a", "X/X-a", "Y/Y-a", "Z/Z-a"] and len(shown) == 13
    groups, group_of = figures.merged_groups([p(i, "S/S-a", m) for i, m in enumerate([1.0, 1.02, 1.1, 2.0, 2.2])])
    assert [round(g[1], 6) for g in groups] == [round((1.0 + 1.02 + 1.1) / 3, 6), 2.1] and set(group_of.values()) == {0, 1}


def test_shared_cells_and_aligned_report():
    """Table cells keep full precision; the printed report aligns numbers to the right."""
    from pipeline import shared
    assert shared.cell(0.1 + 0.2) == repr(0.1 + 0.2) and shared.cell(None) == "" and shared.cell(True) == "yes"
    lines = shared.aligned(["gas", "AAD"], [["H2", 5.8], ["n-C4H10", 11.0]])
    assert lines[2].endswith(" 5.80") and lines[3].endswith("11.00")


def test_data_check_refuses_a_unit_error():
    """The load step stops on a temperature that is not in kelvin."""
    from pipeline import shared
    load = shared.load_step("01_load")
    row = {"gas": "H2", "use": "fit", "series": "S-a", "source": "S", "T_K": 25.0, "P_MPa": 1.0,
           "m_gas_mol_per_kg": 0.001, "sub_series": "", "drummond_derived": "", "source_name": ""}
    with pytest.raises(ValueError, match="T_K"):
        load.check_rows("freshwater_solubility.csv", load.DATA_FILES["freshwater"][1], [row])


# =============================================================================
# k_ij moved away from its fitted value
# =============================================================================

def test_kij_at_its_fitted_value_gives_the_model():
    """freshwater_deviations_at_kij with the stored k_ij gives the deviations of the model itself (score_points)."""
    rows = [r for r in scoring.load_rows("freshwater_solubility.csv") if r["gas"] == "CO2" and r["use"] == "fit"][:5]
    kij = aquasolx.load_coefficients().freshwater["CO2"].kij
    got = scoring.freshwater_deviations_at_kij("CO2", rows, kij)
    want = [p["dev_pct"] for p in scoring.score_points("CO2", rows)]
    assert all(math.isclose(a, b, rel_tol=1e-12, abs_tol=1e-12) for a, b in zip(got, want, strict=True))


def test_kij_moves_the_solubility():
    """k_ij is used: at the first CO2 calibration data point the deviation moves steadily with k_ij (the fitted
    value lies between 0.9 and 1.1 times itself)."""
    row = next(r for r in scoring.load_rows("freshwater_solubility.csv") if r["gas"] == "CO2" and r["use"] == "fit")
    kij = aquasolx.load_coefficients().freshwater["CO2"].kij
    low, mid, high = (scoring.freshwater_deviations_at_kij("CO2", [row], k)[0] for k in (0.9 * kij, kij, 1.1 * kij))
    assert low < mid < high
