'''
Tests for oncosim/sensitivity.py.
'''

import numpy as np
import pandas as pd
import pytest

from oncosim.dosing import DosingSchedule
from oncosim.sensitivity import latin_hypercube, run_sweep, tornado

BOUNDS = {'clearance': (10.0, 20.0), 'emax': (0.0, 1.0)}


def test_samples_are_inside_the_ranges():
    samples = latin_hypercube(BOUNDS, 50)
    assert len(samples) == 50
    for sample in samples:
        assert 10.0 <= sample['clearance'] <= 20.0
        assert 0.0 <= sample['emax'] <= 1.0


def test_each_piece_of_the_range_is_used_once():
    # Cut the clearance range into 10 pieces: each gets one sample
    samples = latin_hypercube(BOUNDS, 10)
    pieces = [int(s['clearance'] - 10.0) for s in samples]
    assert sorted(pieces) == list(range(10))


def test_same_seed_gives_same_samples():
    assert latin_hypercube(BOUNDS, 5, seed=1) == \
        latin_hypercube(BOUNDS, 5, seed=1)
    assert latin_hypercube(BOUNDS, 5, seed=1) != \
        latin_hypercube(BOUNDS, 5, seed=2)


def test_range_of_zero_width_stays_fixed():
    # a parameter that is 0 gives the range (0, 0) and must not break
    samples = latin_hypercube({'clearance': (10.0, 20.0),
                               'emax': (0.0, 0.0)}, 10)
    assert len(samples) == 10
    for sample in samples:
        assert sample['emax'] == 0.0
        assert 10.0 <= sample['clearance'] <= 20.0
    # nothing to vary at all
    assert latin_hypercube({'emax': (0.0, 0.0)}, 3) == [{'emax': 0.0}] * 3


def test_tornado_ranks_and_signs():
    # the result goes up with 'rises', down with 'falls', and does not
    # depend on 'noise'
    rng = np.random.default_rng(0)
    frame = pd.DataFrame({'rises': rng.uniform(0, 1, 50),
                          'falls': rng.uniform(0, 1, 50),
                          'noise': rng.uniform(0, 1, 50)})
    frame['final_volume_cm3'] = 10 * frame['rises'] - 5 * frame['falls']
    frame['cmax_mg_L'] = 1.0

    ranking = tornado(frame, 'final_volume_cm3')
    assert list(ranking['parameter']) == ['rises', 'falls', 'noise']
    assert ranking['influence'][0] > 0
    assert ranking['influence'][1] < 0
    # a result that never changes gives 0 for everything
    assert all(tornado(frame, 'cmax_mg_L')['influence'] == 0.0)


def test_sweep_with_real_engine(simple_patient, simple_case):
    schedule = DosingSchedule.repeated(100.0, 1.0, 24.0, 2)
    bounds = {'clearance': (5.0, 20.0), 'ec50': (0.5, 2.0)}
    frame = run_sweep(simple_patient, simple_case, schedule, 72.0, bounds,
                      n_samples=20)
    assert len(frame) == 20
    # AUC = dose / CL, so higher clearance must give lower AUC
    ranking = tornado(frame, 'auc_mg_h_L')
    assert ranking['parameter'][0] == 'clearance'
    assert ranking['influence'][0] == pytest.approx(-1.0, abs=0.05)
    # the original case is not changed
    assert simple_case.overrides == {}


@pytest.mark.parametrize('bounds,count', [({}, 10), (BOUNDS, 1),
                                          ({'emax': (2, 1)}, 10),
                                          ({'emax': (0, float('nan'))}, 10)])
def test_invalid_sweep_inputs_fail(bounds, count):
    # no ranges, only one sample, low above high, nan as a limit
    with pytest.raises(ValueError):
        latin_hypercube(bounds, count)
