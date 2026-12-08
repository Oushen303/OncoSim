'''Tests for logistic tumor-growth parameter fitting.'''

from types import SimpleNamespace

import numpy as np
import pytest

from oncosim import fitting, tumor


def test_fit_growth_recovers_known_logistic_parameters():
    '''A noiseless curve recovers the r and K values that generated it.'''
    t_obs = np.linspace(0.0, 500.0, 30)
    volume_obs = tumor.logistic_analytic(
        t_obs, t0_volume=10.0, growth_rate=0.01,
        carrying_capacity=1000.0)
    result = fitting.fit_growth(
        t_obs, volume_obs, t0_volume=10.0, n_starts=8, seed=7)
    assert result['r'] == pytest.approx(0.01, rel=1e-3)
    assert result['K'] == pytest.approx(1000.0, rel=1e-3)
    assert result['r_squared'] == pytest.approx(1.0, abs=1e-8)
    assert result['converged'] is True


def test_fit_growth_is_reproducible_for_a_fixed_seed():
    '''The same data and seed produce the same reported fit.'''
    t_obs = np.linspace(0.0, 200.0, 12)
    volume_obs = tumor.logistic_analytic(
        t_obs, t0_volume=5.0, growth_rate=0.02,
        carrying_capacity=500.0)
    first = fitting.fit_growth(t_obs, volume_obs, 5.0, seed=11)
    second = fitting.fit_growth(t_obs, volume_obs, 5.0, seed=11)
    assert first == second


@pytest.mark.parametrize(
    't_obs, volume_obs, t0_volume',
    [
        (np.array([0.0, 1.0]), np.array([1.0, 2.0]), 1.0),
        (np.array([0.0, 1.0, 2.0]), np.array([1.0, 2.0]), 1.0),
        (np.array([0.0, 1.0, 2.0]), np.array([1.0, 0.0, 2.0]), 1.0),
        (np.array([0.0, 1.0, 2.0]), np.array([1.0, 2.0, 3.0]), 0.0),
    ],
)
def test_fit_growth_rejects_invalid_observations(
        t_obs, volume_obs, t0_volume):
    '''Unidentifiable or nonpositive growth data fail clearly.'''
    with pytest.raises(ValueError):
        fitting.fit_growth(t_obs, volume_obs, t0_volume)


def test_fit_growth_keeps_parameters_positive():
    '''Log-space optimization cannot return nonpositive r or K.'''
    result = fitting.fit_growth(
        np.array([0.0, 10.0, 20.0, 30.0]),
        np.array([10.0, 11.0, 12.0, 13.0]),
        t0_volume=10.0,
        seed=3,
    )
    assert result['r'] > 0.0
    assert result['K'] > 0.0


def test_fit_growth_recovers_rate_above_one_per_hour():
    '''The fitter does not impose an undocumented one-per-hour ceiling.'''
    t_obs = np.linspace(0.0, 4.0, 15)
    volume_obs = tumor.logistic_analytic(
        t_obs, t0_volume=10.0, growth_rate=2.0,
        carrying_capacity=1000.0)
    result = fitting.fit_growth(
        t_obs, volume_obs, t0_volume=10.0, n_starts=8, seed=5)
    assert result['r'] == pytest.approx(2.0, rel=1e-3)
    assert result['K'] == pytest.approx(1000.0, rel=1e-3)


def test_fit_growth_ignores_unsuccessful_lower_rss_candidate(monkeypatch):
    '''Only successful optimizer starts are eligible for selection.'''
    candidates = iter([
        SimpleNamespace(
            x=np.log([0.02, 500.0]), fun=np.zeros(3), success=False),
        SimpleNamespace(
            x=np.log([0.01, 1000.0]), fun=np.ones(3), success=True),
    ])
    monkeypatch.setattr(
        fitting, 'least_squares', lambda *args, **kwargs: next(candidates))
    result = fitting.fit_growth(
        np.array([0.0, 1.0, 2.0]),
        np.array([10.0, 11.0, 12.0]),
        t0_volume=10.0, n_starts=2)
    assert result['r'] == pytest.approx(0.01)
    assert result['converged'] is True
