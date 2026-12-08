'''
Tests for the tumor growth and drug effect model.

The two invariants here - no drug means untreated growth, no
sensitivity means no effect - are what keep the PD half honest. They
hold for any parameter values, so they catch sign errors and misplaced
terms that a single numeric comparison would miss.
'''

import numpy as np
import pytest

from oncosim import tumor


def test_drug_effect_is_zero_without_drug():
    '''E(0) = 0.'''
    assert tumor.drug_effect(0.0, emax=0.05, ec50=1.0) == pytest.approx(0.0)


def test_drug_effect_is_half_of_emax_at_ec50():
    '''E(EC50) = Emax / 2, by definition.'''
    effect = tumor.drug_effect(1.0, emax=0.05, ec50=1.0)
    assert effect == pytest.approx(0.025)


def test_drug_effect_saturates_at_emax():
    '''E(C) approaches Emax as C grows large.'''
    effect = tumor.drug_effect(1e6, emax=0.05, ec50=1.0)
    assert effect == pytest.approx(0.05, rel=1e-4)


def test_logistic_growth_approaches_carrying_capacity():
    '''Untreated growth plateaus at K.'''
    volume = tumor.logistic_analytic(
        t=1e5, t0_volume=10.0, growth_rate=0.01,
        carrying_capacity=1000.0)
    assert volume == pytest.approx(1000.0, rel=1e-6)


def test_logistic_starts_at_the_initial_volume():
    '''T(0) = T0.'''
    volume = tumor.logistic_analytic(
        t=0.0, t0_volume=10.0, growth_rate=0.01,
        carrying_capacity=1000.0)
    assert volume == pytest.approx(10.0)


def test_log_state_rhs_matches_logistic_without_drug():
    '''
    With no drug, d(ln T)/dt must equal r * (1 - T / K).
    '''
    log_t0 = np.log(10.0)
    derivative = tumor.rhs_log(
        t=0.0, state=np.array([log_t0]), conc_fn=lambda t: 0.0,
        growth_rate=0.01, carrying_capacity=1000.0, emax=0.05,
        ec50=1.0)
    expected = 0.01 * (1.0 - 10.0 / 1000.0)
    assert derivative[0] == pytest.approx(expected)


def test_negative_concentration_is_clamped_to_zero():
    '''A tiny solver undershoot cannot create a negative drug effect.'''
    effect = tumor.drug_effect(-1e-12, emax=0.05, ec50=1.0)
    assert effect == pytest.approx(0.0)


def test_drug_effect_supports_numpy_arrays():
    '''The Emax equation operates elementwise on a concentration curve.'''
    effect = tumor.drug_effect(
        np.array([0.0, 1.0, 1e6]), emax=0.05, ec50=1.0)
    assert np.allclose(effect, np.array([0.0, 0.025, 0.05]),
                       rtol=1e-4)


@pytest.mark.parametrize(
    'kwargs',
    [
        {'emax': -0.01, 'ec50': 1.0},
        {'emax': 0.05, 'ec50': 0.0},
    ],
)
def test_drug_effect_rejects_invalid_parameters(kwargs):
    '''Negative Emax and nonpositive EC50 are undefined in this model.'''
    with pytest.raises(ValueError):
        tumor.drug_effect(1.0, **kwargs)


@pytest.mark.parametrize(
    'kwargs',
    [
        {'t0_volume': 0.0, 'growth_rate': 0.01,
         'carrying_capacity': 1000.0},
        {'t0_volume': 10.0, 'growth_rate': -0.01,
         'carrying_capacity': 1000.0},
        {'t0_volume': 10.0, 'growth_rate': 0.01,
         'carrying_capacity': 0.0},
    ],
)
def test_logistic_solution_rejects_invalid_parameters(kwargs):
    '''The logistic model requires a positive state and capacity.'''
    with pytest.raises(ValueError):
        tumor.logistic_analytic(t=1.0, **kwargs)
