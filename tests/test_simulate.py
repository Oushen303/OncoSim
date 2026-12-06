'''
End-to-end tests of the coupled simulation.

These are the invariants that must hold no matter what the parameters
are. They are the tests worth writing first, because they describe what
the model means rather than what one particular run produces.
'''

from dataclasses import replace

import numpy as np
import pytest

from oncosim import metrics, tumor
from oncosim.dosing import DosingSchedule
from oncosim.patient import PatientValidationError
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
    zero_emax = replace(simple_case.drug.emax, value=0.0)
    drug = replace(simple_case.drug, emax=zero_emax)
    case = replace(simple_case, drug=drug)
    schedule = DosingSchedule.repeated(
        dose_mg=100.0, infusion_h=1.0, interval_h=24.0, n_cycles=4)
    result = simulate(simple_patient, case, schedule, t_end_h=100.0)
    assert np.allclose(result.tumor_volume, result.tumor_untreated,
                       rtol=1e-4)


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


def test_implausible_patient_profile_is_rejected(
        simple_patient, simple_case):
    '''The simulation rejects an impossible virtual patient.'''
    invalid_patient = replace(simple_patient, weight_kg=-1.0)
    with pytest.raises(PatientValidationError):
        simulate(invalid_patient, simple_case, DosingSchedule(events=()),
                 t_end_h=24.0)


def test_result_dataframe_has_documented_columns_and_rows(simple_patient,
                                                          simple_case):
    '''The exported time series follows the frozen interface contract.'''
    result = simulate(
        simple_patient, simple_case, DosingSchedule(events=()),
        t_end_h=24.0, n_points=25)
    frame = result.to_dataframe()
    assert list(frame.columns) == [
        'time_h',
        'concentration_mg_L',
        'tumor_cm3',
        'tumor_untreated_cm3',
    ]
    assert len(frame) == 25


def test_csv_export_does_not_include_dataframe_index(simple_patient,
                                                     simple_case, tmp_path):
    '''CSV export contains only the four documented data columns.'''
    result = simulate(
        simple_patient, simple_case, DosingSchedule(events=()),
        t_end_h=4.0, n_points=5)
    path = tmp_path / 'simulation.csv'
    result.to_csv(path)
    header = path.read_text().splitlines()[0]
    assert header == ('time_h,concentration_mg_L,tumor_cm3,'
                      'tumor_untreated_cm3')


def test_override_value_and_source_are_used(simple_patient, simple_case):
    '''A canonical override changes the effective value and provenance.'''
    override = replace(simple_case.drug.clearance, value=20.0,
                       source='override source')
    case = replace(simple_case, overrides={'CL': override})
    schedule = DosingSchedule.repeated(
        dose_mg=100.0, infusion_h=1.0, interval_h=24.0, n_cycles=1)
    result = simulate(simple_patient, case, schedule, t_end_h=24.0)
    assert result.provenance['CL'] == 'override source'
    assert result.metrics['auc_mg_h_L'] < 10.0


def test_off_grid_short_infusion_runs_full_simulation(simple_patient,
                                                      simple_case):
    '''Empty output masks do not prevent PK or tumor state propagation.'''
    schedule = DosingSchedule.repeated(
        dose_mg=100.0, infusion_h=0.1, interval_h=24.0,
        n_cycles=1, start_h=100.12)
    result = simulate(
        simple_patient, simple_case, schedule,
        t_end_h=500.0, n_points=2000)
    assert len(result.t_h) == 2000
    assert np.all(result.tumor_volume > 0.0)


def test_auc_supports_numpy_without_trapezoid(monkeypatch):
    '''NumPy 1.24 uses trapz rather than the newer trapezoid name.'''
    monkeypatch.delattr(metrics.np, 'trapezoid')
    area = metrics.auc(
        np.array([0.0, 1.0, 2.0]), np.array([0.0, 2.0, 0.0]))
    assert area == pytest.approx(2.0)


def test_pd_and_metrics_do_not_depend_on_export_grid(simple_patient,
                                                     simple_case):
    '''Export row count does not change the modeled trajectory or exposure.'''
    schedule = DosingSchedule.repeated(
        dose_mg=100.0, infusion_h=0.1, interval_h=24.0, n_cycles=1)
    coarse = simulate(simple_patient, simple_case, schedule,
                      t_end_h=100.0, n_points=3)
    fine = simulate(simple_patient, simple_case, schedule,
                    t_end_h=100.0, n_points=2001)
    assert coarse.metrics['cmax_mg_L'] == pytest.approx(
        fine.metrics['cmax_mg_L'], rel=1e-5)
    assert coarse.metrics['auc_mg_h_L'] == pytest.approx(
        fine.metrics['auc_mg_h_L'], rel=1e-5)
    assert coarse.metrics['final_volume_cm3'] == pytest.approx(
        fine.metrics['final_volume_cm3'], rel=1e-4)


def test_reported_tumor_volume_stays_positive_after_underflow(
        simple_patient, simple_case):
    '''The public volume series preserves its documented positivity.'''
    emax = replace(simple_case.drug.emax, value=2.0)
    ec50 = replace(simple_case.drug.ec50, value=0.01)
    case = replace(
        simple_case,
        drug=replace(simple_case.drug, emax=emax, ec50=ec50),
    )
    schedule = DosingSchedule.repeated(
        dose_mg=50000.0, infusion_h=500.0,
        interval_h=500.0, n_cycles=1)
    result = simulate(simple_patient, case, schedule, t_end_h=500.0)
    assert np.all(result.tumor_volume > 0.0)


def test_metrics_match_hand_computed_values():
    '''Exposure and tumor response metrics use their documented formulas.'''
    t_h = np.array([0.0, 1.0, 2.0])
    conc = np.array([0.0, 2.0, 0.0])
    volume = np.array([10.0, 9.0, 8.0])
    summary = metrics.summarize(t_h, conc, volume)
    assert summary == {
        'cmax_mg_L': pytest.approx(2.0),
        'auc_mg_h_L': pytest.approx(2.0),
        'final_volume_cm3': pytest.approx(8.0),
        'change_percent': pytest.approx(-20.0),
    }


@pytest.mark.parametrize(
    't_h, conc, volume',
    [
        (np.array([]), np.array([]), np.array([])),
        (np.array([0.0, 1.0]), np.array([1.0]), np.array([10.0, 9.0])),
        (np.array([0.0, 0.0]), np.array([1.0, 1.0]),
         np.array([10.0, 9.0])),
        (np.array([0.0, 1.0]), np.array([1.0, 1.0]),
         np.array([0.0, 1.0])),
    ],
)
def test_metrics_reject_invalid_series(t_h, conc, volume):
    '''Malformed time courses fail instead of producing misleading metrics.'''
    with pytest.raises(ValueError):
        metrics.summarize(t_h, conc, volume)
