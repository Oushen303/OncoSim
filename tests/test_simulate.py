'''
End-to-end tests of the coupled simulation.

These are the invariants that must hold no matter what the parameters
are. They are the tests worth writing first, because they describe what
the model means rather than what one particular run produces.
'''

import numpy as np
import pytest

from oncosim import tumor
from oncosim.dosing import DosingSchedule
from oncosim.simulate import simulate


def test_zero_dose_reproduces_untreated_growth(simple_patient,
                                               simple_case):
    '''
    With no drug given, the treated curve must coincide with the
    analytic untreated logistic curve.
    '''
    schedule = DosingSchedule(events=())
    result = simulate(simple_patient, simple_case, schedule,
                      t_end_h=500.0)
    expected = tumor.logistic_analytic(
        result.t_h,
        t0_volume=simple_patient.tumor_volume_cm3,
        growth_rate=simple_case.tumor.growth_rate.value,
        carrying_capacity=simple_case.tumor.carrying_capacity.value)
    assert np.allclose(result.tumor_volume, expected, rtol=1e-4)


def test_zero_sensitivity_means_no_treatment_effect(simple_patient,
                                                    simple_case):
    '''
    With Emax set to zero the drug is still given, but the treated and
    untreated curves must be identical.
    '''
    # TODO: rebuild simple_case with emax = 0, run a real schedule,
    #       and assert the two curves match.
    pytest.skip('not written yet')


def test_higher_dose_gives_a_smaller_final_tumor(simple_patient,
                                                 simple_case):
    '''Monotonicity: more drug must not make the tumor larger.'''
    low = DosingSchedule.repeated(dose_mg=50.0, infusion_h=1.0,
                                  interval_h=24.0, n_cycles=10)
    high = DosingSchedule.repeated(dose_mg=200.0, infusion_h=1.0,
                                   interval_h=24.0, n_cycles=10)
    result_low = simulate(simple_patient, simple_case, low,
                          t_end_h=500.0)
    result_high = simulate(simple_patient, simple_case, high,
                           t_end_h=500.0)
    assert (result_high.tumor_volume[-1]
            <= result_low.tumor_volume[-1])


def test_tumor_volume_is_always_positive(simple_patient, simple_case):
    '''
    Integrating in log space guarantees this. The test exists so the
    guarantee is not quietly lost in a refactor.
    '''
    schedule = DosingSchedule.repeated(dose_mg=1000.0, infusion_h=1.0,
                                       interval_h=12.0, n_cycles=40)
    result = simulate(simple_patient, simple_case, schedule,
                      t_end_h=500.0)
    assert np.all(result.tumor_volume > 0.0)


def test_result_carries_parameter_provenance(simple_patient,
                                             simple_case):
    '''
    Every simulation must be able to say where its numbers came from.
    '''
    result = simulate(simple_patient, simple_case,
                      DosingSchedule(events=()), t_end_h=100.0)
    assert result.provenance
    assert 'CL' in result.provenance


# TODO: an implausible patient profile raises PatientValidationError
# TODO: metrics match hand-computed values on the simple fixture
# TODO: to_dataframe has the documented columns and row count
