'''
Tests for oncosim/plotting.py. We cannot look at a figure in a test,
so we check the data and the labels inside it.
'''

import numpy as np
import pandas as pd
import pytest

from oncosim import plotting
from oncosim.dosing import DosingSchedule
from oncosim.simulate import SimulationResult


@pytest.fixture
def result():
    '''A fake result where every array has a different value.'''
    t_h = np.linspace(0.0, 100.0, 50)
    return SimulationResult(
        t_h=t_h,
        concentration=np.full_like(t_h, 2.0),
        tumor_volume=np.full_like(t_h, 10.0),
        tumor_untreated=np.full_like(t_h, 20.0),
        metrics={}, provenance={})


def test_concentration_figure(result):
    schedule = DosingSchedule.repeated(100.0, 3.0, 24.0, 3)
    fig = plotting.concentration_figure(result, schedule)
    assert np.allclose(fig.data[0].y, result.concentration)
    assert 'mg/L' in fig.layout.yaxis.title.text
    # one shaded window per infusion, from start to stop
    assert len(fig.layout.shapes) == 3
    assert fig.layout.shapes[0].x1 == 3.0


def test_tumor_figure(result):
    fig = plotting.tumor_figure(result)
    assert [trace.name for trace in fig.data] == ['untreated', 'treated']
    assert np.allclose(fig.data[0].y, result.tumor_untreated)
    assert np.allclose(fig.data[1].y, result.tumor_volume)
    assert fig.data[0].line.dash == 'dash'
    assert 'cm³' in fig.layout.yaxis.title.text


def test_comparison_figure(result):
    fig = plotting.comparison_figure([result, result], ['1 x', '2 x'],
                                     result)
    assert [trace.name for trace in fig.data] == ['untreated', '1 x', '2 x']
    assert fig.data[1].line.color != fig.data[2].line.color


def test_tornado_figure():
    ranking = pd.DataFrame([('ec50', -0.7), ('emax', 0.5)],
                           columns=['parameter', 'influence'])
    fig = plotting.sensitivity_figure(ranking)
    bar = fig.data[0]
    # the strongest parameter is drawn last, which is the top
    assert list(bar.y) == ['emax', 'ec50']
    assert list(bar.marker.color) == [plotting.BLUE, plotting.RED]
    assert 'not a confidence interval' in fig.layout.xaxis.title.text
