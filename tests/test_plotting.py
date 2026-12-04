'''
Tests for the figure builders.

A figure cannot be checked by looking at it in a test, so these tests
check the things that silently go wrong and would not be noticed by
looking either: a curve plotted against the wrong array, an axis with
no unit on it, a missing untreated comparison, a legend that grows one
entry per dose cycle, a mismatch between labels and scenarios.

The fakes here are built locally rather than imported from
scripts/fake_result.py, so that the tests keep passing when that
development script is deleted.
'''

import numpy as np
import pandas as pd
import pytest

from oncosim import plotting
from oncosim.sensitivity import TORNADO_COLUMNS
from oncosim.simulate import SimulationResult


class StubInfusion:
    '''
    The parts of an InfusionEvent that a figure reads.

    Values:

        * start_h (float): infusion start time, h
        * duration_h (float): infusion duration, h
    '''

    def __init__(self, start_h, duration_h):
        '''
        **Parameters**

            start_h: *float*
            duration_h: *float*
        '''
        self.start_h = start_h
        self.duration_h = duration_h

    def stop_h(self):
        '''
        The time the infusion ends.

        **Returns**

            stop: *float*
                h.
        '''
        return self.start_h + self.duration_h


class StubSchedule:
    '''
    The part of a DosingSchedule that a figure reads.

    Values:

        * events (tuple, StubInfusion): the infusions
    '''

    def __init__(self, events):
        '''
        **Parameters**

            events: *iterable, StubInfusion*
        '''
        self.events = tuple(events)


@pytest.fixture
def result():
    '''
    A SimulationResult with four distinguishable arrays.

    The arrays are deliberately unlike each other, so a figure that
    plots the wrong one is caught rather than looking plausible.

    **Returns**

        result: *SimulationResult*
    '''
    t_h = np.linspace(0.0, 100.0, 50)
    return SimulationResult(
        t_h=t_h,
        concentration=np.full_like(t_h, 2.0),
        tumor_volume=np.full_like(t_h, 10.0),
        tumor_untreated=np.full_like(t_h, 20.0),
        metrics={'cmax_mg_L': 2.0, 'auc_mg_h_L': 200.0,
                 'final_volume_cm3': 10.0, 'change_percent': 0.0},
        provenance={'CL': 'test'},
    )


@pytest.fixture
def ranking():
    '''
    A tornado ranking with both signs present.

    **Returns**

        ranking: *pandas.DataFrame*
    '''
    return pd.DataFrame(
        [('EC50', -0.7), ('Emax', 0.5), ('CL', -0.2)],
        columns=list(TORNADO_COLUMNS),
    )


def test_concentration_is_plotted_against_time(result):
    '''
    The concentration trace carries the time grid and the
    concentration array, not some other pair of the four arrays.
    '''
    fig = plotting.concentration_figure(result)
    trace = fig.data[0]
    assert np.allclose(trace.x, result.t_h)
    assert np.allclose(trace.y, result.concentration)


def test_concentration_axes_carry_their_units(result):
    '''
    Both axis titles name a unit. A concentration read in the wrong
    unit is a mistake no amount of correct arithmetic prevents.
    '''
    fig = plotting.concentration_figure(result)
    assert 'h' in fig.layout.xaxis.title.text
    assert 'mg/L' in fig.layout.yaxis.title.text


def test_infusions_are_shaded_as_windows(result):
    '''
    Each infusion is shaded from its start to its stop, so the figure
    shows an infusion as the window it is rather than an instant.
    '''
    schedule = StubSchedule([StubInfusion(0.0, 3.0),
                             StubInfusion(50.0, 3.0)])
    fig = plotting.concentration_figure(result, schedule)
    windows = [(shape.x0, shape.x1) for shape in fig.layout.shapes]
    assert (0.0, 3.0) in windows
    assert (50.0, 53.0) in windows


def test_shading_adds_one_legend_entry_at_most(result):
    '''
    A four-cycle regimen must not put four identical annotations in
    the figure; only the first window is named.
    '''
    schedule = StubSchedule(
        [StubInfusion(cycle * 24.0, 3.0) for cycle in range(4)])
    fig = plotting.concentration_figure(result, schedule)
    assert len(fig.layout.shapes) == 4
    assert len(fig.layout.annotations) == 1


def test_no_shading_without_a_schedule(result):
    '''
    The schedule is optional, and leaving it out draws no windows
    rather than failing.
    '''
    fig = plotting.concentration_figure(result)
    assert fig.layout.shapes == ()


def test_tumor_figure_draws_both_courses(result):
    '''
    The untreated course is always drawn alongside the treated one. A
    slowed tumor that is still growing must not read as a drug that
    did nothing.
    '''
    fig = plotting.tumor_figure(result)
    plotted = {trace.name: trace.y for trace in fig.data}
    assert set(plotted) == {'treated', 'untreated'}
    assert np.allclose(plotted['treated'], result.tumor_volume)
    assert np.allclose(plotted['untreated'], result.tumor_untreated)


def test_untreated_course_is_visually_distinct(result):
    '''
    The untreated curve is dashed, so the two courses are told apart
    without reading the legend or relying on colour.
    '''
    fig = plotting.tumor_figure(result)
    styles = {trace.name: trace.line.dash for trace in fig.data}
    assert styles['untreated'] == 'dash'
    assert styles['treated'] is None


def test_tumor_axis_carries_its_unit(result):
    '''The volume axis names cm^3.'''
    fig = plotting.tumor_figure(result)
    assert 'cm' in fig.layout.yaxis.title.text


def test_comparison_labels_every_scenario(result):
    '''
    Each scenario appears under the label it was given, plus one
    shared untreated curve.
    '''
    fig = plotting.comparison_figure([result, result],
                                     ['low dose', 'high dose'])
    names = [trace.name for trace in fig.data]
    assert names == ['untreated', 'low dose', 'high dose']


def test_comparison_draws_the_untreated_course_once(result):
    '''
    Every scenario shares the same untreated course, so it is drawn
    once rather than once per scenario.
    '''
    fig = plotting.comparison_figure([result] * 3, ['a', 'b', 'c'])
    assert [trace.name for trace in fig.data].count('untreated') == 1


def test_comparison_gives_each_scenario_its_own_colour(result):
    '''
    Overlaid scenarios are distinguishable, which they are not if two
    of them come out the same colour.
    '''
    fig = plotting.comparison_figure([result] * 3, ['a', 'b', 'c'])
    colours = [trace.line.color for trace in fig.data[1:]]
    assert len(set(colours)) == 3


def test_comparison_rejects_a_label_mismatch(result):
    '''
    Two results and one label would silently mislabel a curve, so it
    is refused.
    '''
    with pytest.raises(ValueError) as excinfo:
        plotting.comparison_figure([result, result], ['only one'])
    assert '2' in str(excinfo.value)


def test_comparison_rejects_an_empty_comparison():
    '''There is nothing to compare with no scenarios.'''
    with pytest.raises(ValueError):
        plotting.comparison_figure([], [])


def test_tornado_puts_the_strongest_parameter_on_top(ranking):
    '''
    Plotly builds a horizontal bar axis from the bottom up, so the
    ranking has to be reversed for the strongest parameter to appear
    at the top of the plot.
    '''
    fig = plotting.sensitivity_figure(ranking)
    assert list(fig.data[0].y)[-1] == 'EC50'


def test_tornado_colours_bars_by_sign(ranking):
    '''
    A parameter that raises the metric is distinguishable from one
    that lowers it without reading the numbers.
    '''
    fig = plotting.sensitivity_figure(ranking)
    colours = dict(zip(fig.data[0].y, fig.data[0].marker.color))
    assert colours['Emax'] != colours['EC50']
    assert colours['EC50'] == colours['CL']


def test_tornado_says_it_is_not_a_confidence_interval(ranking):
    '''
    A tornado plot is read as a statistical interval unless it says
    otherwise, and this one rests on assumed input ranges.
    '''
    fig = plotting.sensitivity_figure(ranking)
    text = ' '.join(note.text for note in fig.layout.annotations)
    assert 'confidence interval' in text


def test_tornado_rejects_a_frame_it_cannot_read():
    '''
    A frame that did not come from sensitivity.tornado is reported
    by name rather than raising a KeyError from inside Plotly.
    '''
    frame = pd.DataFrame([('EC50', -0.7)], columns=['name', 'value'])
    with pytest.raises(ValueError) as excinfo:
        plotting.sensitivity_figure(frame)
    assert 'parameter' in str(excinfo.value)


def test_every_figure_can_be_serialised(result, ranking):
    '''
    A figure that cannot be converted to JSON cannot be rendered by
    Streamlit or written to HTML, and the failure would otherwise
    only show up in the browser.
    '''
    schedule = StubSchedule([StubInfusion(0.0, 3.0)])
    figures = [
        plotting.concentration_figure(result, schedule),
        plotting.tumor_figure(result),
        plotting.comparison_figure([result], ['one']),
        plotting.sensitivity_figure(ranking),
    ]
    for fig in figures:
        assert len(fig.to_json()) > 0
