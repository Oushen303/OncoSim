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


def test_off_grid_short_infusion_does_not_crash():
    '''A segment with no output sample still advances the PK state.'''
    schedule = DosingSchedule.repeated(
        dose_mg=100.0, infusion_h=0.1, interval_h=24.0,
        n_cycles=1, start_h=100.12)
    _, conc = simulate_pk(
        schedule, clearance=10.0, volume_dist=100.0,
        t_end_h=500.0, n_points=2000)
    assert conc.max() > 0.5


def test_infusion_starting_at_simulation_end_delivers_no_drug():
    '''An event at the closed simulation boundary cannot affect the run.'''
    schedule = DosingSchedule.repeated(
        dose_mg=100.0, infusion_h=0.1, interval_h=24.0,
        n_cycles=1, start_h=10000.0)
    _, conc = simulate_pk(
        schedule, clearance=10.0, volume_dist=100.0,
        t_end_h=10000.0)
    assert np.array_equal(conc, np.zeros_like(conc))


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


def test_analytic_solution_starts_at_zero_and_is_continuous():
    '''The closed form has the correct initial value and no stop-time jump.'''
    values = pk.analytic_single_infusion(
        np.array([0.0, 2.0, 2.0 + 1e-10]), dose_mg=100.0,
        infusion_h=2.0, clearance=10.0, volume_dist=100.0)
    assert values[0] == pytest.approx(0.0)
    assert values[1] == pytest.approx(values[2], rel=1e-9)


def test_concentration_supports_numpy_arrays():
    '''Vector amount input produces the matching concentration vector.'''
    conc = pk.concentration(np.array([0.0, 50.0, 100.0]), 50.0)
    assert np.array_equal(conc, np.array([0.0, 1.0, 2.0]))


@pytest.mark.parametrize(
    'kwargs',
    [
        {'dose_mg': 100.0, 'infusion_h': 0.0, 'clearance': 10.0,
         'volume_dist': 100.0},
        {'dose_mg': 100.0, 'infusion_h': 1.0, 'clearance': 0.0,
         'volume_dist': 100.0},
        {'dose_mg': 100.0, 'infusion_h': 1.0, 'clearance': 10.0,
         'volume_dist': 0.0},
    ],
)
def test_analytic_solution_rejects_nonpositive_parameters(kwargs):
    '''The analytic PK equation rejects undefined parameter values.'''
    with pytest.raises(ValueError):
        pk.analytic_single_infusion(t=1.0, **kwargs)


def test_repeated_dosing_accumulates():
    '''A second dose produces a higher peak while the first dose remains.'''
    one = DosingSchedule.repeated(
        dose_mg=100.0, infusion_h=1.0, interval_h=4.0, n_cycles=1)
    two = DosingSchedule.repeated(
        dose_mg=100.0, infusion_h=1.0, interval_h=4.0, n_cycles=2)
    _, conc_one = simulate_pk(
        one, clearance=10.0, volume_dist=100.0, t_end_h=8.0)
    _, conc_two = simulate_pk(
        two, clearance=10.0, volume_dist=100.0, t_end_h=8.0)
    assert conc_two.max() > conc_one.max()


def test_simulated_concentration_is_never_negative():
    '''Numerical tolerances cannot expose a negative concentration.'''
    schedule = DosingSchedule.repeated(
        dose_mg=100.0, infusion_h=0.1, interval_h=24.0, n_cycles=3)
    _, conc = simulate_pk(
        schedule, clearance=10.0, volume_dist=100.0, t_end_h=100.0)
    assert np.all(conc >= 0.0)


def test_doubling_dose_doubles_concentration():
    '''The one-compartment PK model is linear in dose.'''
    low = DosingSchedule.repeated(
        dose_mg=50.0, infusion_h=1.0, interval_h=24.0, n_cycles=2)
    high = DosingSchedule.repeated(
        dose_mg=100.0, infusion_h=1.0, interval_h=24.0, n_cycles=2)
    _, low_conc = simulate_pk(
        low, clearance=10.0, volume_dist=100.0, t_end_h=60.0)
    _, high_conc = simulate_pk(
        high, clearance=10.0, volume_dist=100.0, t_end_h=60.0)
    assert np.allclose(high_conc, 2.0 * low_conc, rtol=1e-7, atol=1e-10)


def test_empty_schedule_returns_zero_concentration():
    '''No infusion produces a zero concentration time course.'''
    t_h, conc = simulate_pk(
        DosingSchedule(events=()), clearance=10.0, volume_dist=100.0,
        t_end_h=24.0, n_points=25)
    assert len(t_h) == 25
    assert np.array_equal(conc, np.zeros(25))
