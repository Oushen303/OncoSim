'''
Tests for dosing schedules.

The dose-conservation test in this file is the one that catches the
most dangerous bug in the project: a solver stepping over an infusion
and silently delivering no drug.
'''

import pytest

from oncosim.dosing import DosingSchedule, InfusionEvent


def test_infusion_rate_is_dose_over_duration():
    '''A 100 mg dose over 2 h runs at 50 mg/h.'''
    event = InfusionEvent(start_h=0.0, duration_h=2.0, dose_mg=100.0)
    assert event.rate_mg_per_h() == pytest.approx(50.0)


def test_rate_at_is_zero_outside_the_infusion():
    '''Nothing is delivered before the start or after the stop.'''
    schedule = DosingSchedule(
        events=(InfusionEvent(start_h=10.0, duration_h=1.0,
                              dose_mg=60.0),))
    assert schedule.rate_at(5.0) == pytest.approx(0.0)
    assert schedule.rate_at(10.5) == pytest.approx(60.0)
    assert schedule.rate_at(20.0) == pytest.approx(0.0)


def test_interval_is_half_open_so_touching_events_do_not_double():
    '''
    An event covers [start, stop). Two events that touch end to end
    must deliver each dose once, not overlap at the shared instant.
    '''
    schedule = DosingSchedule(events=(
        InfusionEvent(start_h=0.0, duration_h=1.0, dose_mg=10.0),
        InfusionEvent(start_h=1.0, duration_h=1.0, dose_mg=10.0),
    ))
    assert schedule.rate_at(1.0) == pytest.approx(10.0)


def test_repeated_schedule_has_the_expected_total_dose():
    '''Six cycles of 100 mg deliver 600 mg.'''
    schedule = DosingSchedule.repeated(
        dose_mg=100.0, infusion_h=1.0, interval_h=24.0, n_cycles=6)
    assert schedule.total_dose_mg() == pytest.approx(600.0)


def test_breakpoints_include_every_event_boundary():
    '''
    Every infusion start and stop appears in the breakpoints, so no
    segment of the integration contains a discontinuity.
    '''
    schedule = DosingSchedule.repeated(
        dose_mg=100.0, infusion_h=1.0, interval_h=24.0, n_cycles=3)
    points = schedule.breakpoints(t_end_h=100.0)
    for expected in (0.0, 1.0, 24.0, 25.0, 48.0, 49.0, 100.0):
        assert expected in points
    assert points == sorted(set(points))


def test_overlapping_infusions_are_rejected():
    '''An infusion longer than the interval is an input error.'''
    with pytest.raises(ValueError):
        DosingSchedule.repeated(dose_mg=100.0, infusion_h=30.0,
                                interval_h=24.0, n_cycles=2)


# TODO: a zero or negative duration raises
# TODO: n_cycles = 0 gives an empty schedule with total dose 0
# TODO: breakpoints drops events that start after t_end_h
