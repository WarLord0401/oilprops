"""Published reference points and regression tests for liquid-state checks."""

import math

import pytest

import oilprops as op
from oilprops.presets import estimate_thermal_expansion_beta


@pytest.mark.parametrize("temp_c", [150, 180, 200])
def test_nist_dodecane_vapor_pressure(temp_c):
    # https://webbook.nist.gov/cgi/cbook.cgi?ID=C112403&Mask=4
    # NIST Antoine fit, 399.53 to 490.49 K, pressure in bar.
    reference = 10 ** (4.10549 - 1625.928 / (temp_c + 273.15 - 92.839))
    state = op.evaluate_hydrocarbon("dodecane", temp_c)
    assert state.vapor_pressure_bar == pytest.approx(reference, rel=0.005)


def test_nist_dodecane_heat_capacity():
    # Trejo et al. (1991) https://webbook.nist.gov/cgi/cbook.cgi?ID=C112403&Mask=2
    state = op.evaluate_hydrocarbon("dodecane", 25)
    assert state.specific_heat_kj_kgk * 170.3348 == pytest.approx(376.0, rel=0.01)


def test_shell_heat_transfer_oil_s2_holdout():
    # Shell SDS 72789921, section 9. Only the first two points enter the fit.
    fit = op.fit_astm_d341(40, 29, 100, 5.1)
    assert op.eval_astm_d341(fit, 200) == pytest.approx(1.4, rel=0.05)


def test_twu_reference_conversion():
    # ChEDL Twu_1985 worked example, DOI 10.1021/i200031a064.
    rho = 895.5189
    cut = op.characterize_pseudocomponent("Twu", 350, rho / 999.016, tb_k=672.3166)
    state = op.evaluate_pseudocomponent(cut, 338.7055 - 273.15)
    assert state.kinematic_viscosity_cst == pytest.approx(0.008235009644854494 * 1e6 / rho)


def test_cut_and_phase_checks():
    cut = op.characterize_pseudocomponent("HGO", 310, 0.88)
    for t, expected in [(40, 11.79809), (100, 2.824986)]:
        state = op.evaluate_pseudocomponent(cut, t)
        assert state.kinematic_viscosity_cst == pytest.approx(expected, rel=1e-5)
        with pytest.raises(ValueError, match="saturation"):
            op.evaluate_pseudocomponent(cut, t, state.vapor_pressure_bar / 2)
    with pytest.raises(ValueError):
        op.evaluate_pseudocomponent(cut, 900)
    with pytest.raises(ValueError):
        op.characterize_pseudocomponent("outside inversion", 10000, 0.88)


@pytest.mark.parametrize("t", [-100, 300])
def test_nonliquid_states(t):
    with pytest.raises(ValueError, match="liquid"):
        op.evaluate_hydrocarbon("dodecane", t, 1)
    with pytest.raises(ValueError, match="liquid"):
        op.evaluate_mixture(["decane", "hexadecane"], [0.5, 0.5], t, 1)


def test_compressed_liquid_above_normal_boiling_point():
    state = op.evaluate_hydrocarbon("dodecane", 300, 10)
    assert 1 < state.vapor_pressure_bar < 10


def test_pressure_corrected_log_mixing():
    names = ["decane", "hexadecane"]
    mix = op.evaluate_mixture(names, [0.5, 0.5], 60, 50)
    pure = [op.evaluate_hydrocarbon(name, 60, 50) for name in names]
    expected = math.sqrt(math.prod(c.dynamic_viscosity_pa_s for c in pure))
    assert mix.dynamic_viscosity_pa_s == pytest.approx(expected)
    assert mix.dynamic_viscosity_pa_s > mix.dynamic_viscosity_atm_pa_s


@pytest.mark.parametrize("fn", [
    op.get_density, op.get_bulk_modulus, op.get_kinematic_viscosity,
    op.get_dynamic_viscosity, op.get_oil_properties,
])
def test_oil_liquid_limits(fn):
    for t, p in [(-60, 1), (900, 1), (50, 0), (50, 201), (200, 0.001)]:
        with pytest.raises(ValueError):
            fn("hfo" if t != 200 else "diesel", t, p)


def test_preset_expansion_and_inverse_limits():
    for name in op.list_presets():
        spec = op.get_preset(name)
        assert spec.thermal_expansion_beta == estimate_thermal_expansion_beta(spec.rho_15_kg_m3)
    with pytest.raises(ValueError):
        op.get_temperature_from_enthalpy("hfo", 1e6)
    with pytest.raises(ValueError):
        op.solve_temp_for_viscosity("hfo", 0.5)
