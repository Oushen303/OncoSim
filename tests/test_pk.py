'''
Tests for the pharmacokinetic model.

Comparing the integrator against the closed-form solution is the
strongest correctness check in the project: if these disagree, either
the ODE or the integration is wrong, and no amount of plausible-looking
output can fix that.
'''

import numpy as np
import pytest

from oncosim import pk
from oncosim.dosing import DosingSchedule, InfusionEvent
from oncosim.simulate import simulate_pk


def test_concentration_is_amount_over_volume():
    '''C = A / Vd.'''
    assert pk.concentration(100.0, 50.0) == pytest.approx(2.0)


def test_steady_state_during_a_long_infusion():
    '''
    A long infusion approaches C_ss = R / CL. With R = 10 mg/h and
    CL = 10 L/h, the plateau is 1 mg/L.
    '''
    conc = pk.analytic_single_infusion(
        t=1000.0, dose_mg=10000.0, infusion_h=1000.0,
        clearance=10.0, volume_dist=100.0)
    assert conc == pytest.approx(1.0, rel=1e-6)


def test_numerical_matches_analytic_single_infusion():
    '''The integrator reproduces the closed-form solution.'''
    schedule = DosingSchedule(
        events=(InfusionEvent(start_h=0.0, duration_h=2.0,
                              dose_mg=100.0),))
    t_h, conc = simulate_pk(schedule, clearance=10.0, volume_dist=100.0,
                            t_end_h=48.0)
    expected = pk.analytic_single_infusion(
        t_h, dose_mg=100.0, infusion_h=2.0, clearance=10.0,
        volume_dist=100.0)
    assert np.allclose(conc, expected, rtol=1e-5, atol=1e-9)


def test_short_infusion_is_not_stepped_over():
    '''
    A six-minute infusion inside a 500-hour simulation must still
    deliver its dose. This is the regression test for the solver
    skipping a narrow input window: without segmented integration the
    peak concentration comes out near zero.
    '''
    schedule = DosingSchedule(
        events=(InfusionEvent(start_h=100.0, duration_h=0.1,
                              dose_mg=100.0),))
    _, conc = simulate_pk(schedule, clearance=10.0, volume_dist=100.0,
                          t_end_h=500.0)
    # Essentially all of a 100 mg dose is still in a 100 L volume
    # immediately after such a short infusion, so the peak is near
    # 1 mg/L and certainly not near zero.
    assert conc.max() > 0.5


def test_total_delivered_dose_is_conserved():
    '''
    Integrating the infusion rate over time must return the analytic
    total dose, to within integration tolerance.
    '''
    schedule = DosingSchedule.repeated(
        dose_mg=100.0, infusion_h=1.0, interval_h=24.0, n_cycles=4)
    grid = np.linspace(0.0, 120.0, 200001)
    rates = np.array([schedule.rate_at(t) for t in grid])
    delivered = np.trapezoid(rates, grid)
    assert delivered == pytest.approx(schedule.total_dose_mg(), rel=1e-3)


# TODO: repeated dosing accumulates toward the expected steady state
# TODO: concentration never goes negative
# TODO: doubling the dose doubles the concentration (linearity)
