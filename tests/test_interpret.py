'''
Tests for oncosim/interpret.py, using small fake results.
'''

from types import SimpleNamespace

import numpy as np
import pandas as pd

from oncosim.interpret import CAVEAT, read_run, read_sweep


def fake_result(cmax, start, end, untreated):
    '''A stand-in for SimulationResult.'''
    return SimpleNamespace(
        tumor_volume=np.array([start, end]),
        tumor_untreated=np.array([start, untreated]),
        metrics={'cmax_mg_L': cmax,
                 'change_percent': 100.0 * (end - start) / start})


def test_tumor_sentence(simple_case):
    assert 'shrank' in read_run(fake_result(1, 4, 2, 40), simple_case)[0]
    assert 'grew' in read_run(fake_result(1, 4, 8, 40), simple_case)[0]
    assert 'same' in read_run(fake_result(1, 4, 4.1, 40), simple_case)[0]


def test_drug_sentence(simple_case):
    # simple_case has EC50 = 1 mg/L
    assert read_run(fake_result(0, 4, 8, 8), simple_case)[1] == \
        'No drug was given.'
    assert 'never reached' in read_run(fake_result(0.5, 4, 8, 9),
                                       simple_case)[1]
    # a peak of 3 mg/L gives 3 / (1 + 3) = 75% of the maximum effect
    assert '75%' in read_run(fake_result(3, 4, 2, 40), simple_case)[1]


def test_last_sentence_matches_evidence(simple_case):
    sentences = read_run(fake_result(1, 4, 2, 40), simple_case)
    assert sentences[-1] == CAVEAT[simple_case.weakest_evidence()]


def test_sweep_sentence():
    ranking = pd.DataFrame([('clearance', -0.9), ('ec50', 0.1)],
                           columns=['parameter', 'influence'])
    text = read_sweep(ranking, 'auc_mg_h_L', 100)
    assert 'clearance (CL)' in text
    assert 'lowers' in text


def test_weak_influence_is_not_reported():
    # with 100 samples anything below 2 / sqrt(99) = 0.2 is noise
    ranking = pd.DataFrame([('ec50', 0.15)],
                           columns=['parameter', 'influence'])
    text = read_sweep(ranking, 'final_volume_cm3', 100)
    assert text.startswith('No parameter')
