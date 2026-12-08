'''
Tests for oncosim/config.py. Most tests break one thing in a working
drug file and check that loading fails.
'''

import copy

import pytest
import yaml

from oncosim.config import (DRUG_FIELDS, TUMOR_FIELDS, CaseConfig,
                            ConfigError, Evidence, load_drug, load_tumor)
from oncosim.dosing import DosingSchedule
from oncosim.simulate import simulate


def entry(value, unit):
    '''One parameter entry with test provenance.'''
    return {'value': value, 'unit': unit, 'source': 'test',
            'population': 'none', 'evidence': 'assumed'}


GOOD_DRUG = {
    'name': 'TestDrug',
    'dose_basis': 'mg',
    'parameters': {
        'clearance': entry(10.0, 'L/h'),
        'volume_dist': entry(100.0, 'L'),
        'emax': entry(0.05, '1/h'),
        'ec50': entry(1.0, 'mg/L'),
    },
}


def write_drug(tmp_path, field=None, key=None, value=None):
    '''Write the good drug file, optionally with one value changed.'''
    config = copy.deepcopy(GOOD_DRUG)
    if field is not None:
        config['parameters'][field][key] = value
    path = tmp_path / 'drug.yaml'
    path.write_text(yaml.safe_dump(config))
    return str(path)


def test_shipped_files_load():
    drug = load_drug('data/drugs/paclitaxel.yaml')
    tumor = load_tumor('data/tumors/breast_cancer.yaml')
    assert drug.name == 'Paclitaxel'
    assert drug.clearance.name == 'CL'
    assert tumor.carrying_capacity.value > 0


def test_good_file_loads(tmp_path):
    drug = load_drug(write_drug(tmp_path))
    assert drug.clearance.value == 10.0
    assert drug.ec50.unit == 'mg/L'


def test_units_are_converted(tmp_path):
    # 10 mL/min = 0.6 L/h
    drug = load_drug(write_drug(tmp_path, 'clearance', 'unit', 'mL/min'))
    assert drug.clearance.value == pytest.approx(0.6)
    # 1 ng/mL = 0.001 mg/L
    drug = load_drug(write_drug(tmp_path, 'ec50', 'unit', 'ng/mL'))
    assert drug.ec50.value == pytest.approx(0.001)


def test_missing_source_fails(tmp_path):
    with pytest.raises(ConfigError, match='source'):
        load_drug(write_drug(tmp_path, 'clearance', 'source', ''))


def test_placeholder_cannot_be_human(tmp_path):
    config = copy.deepcopy(GOOD_DRUG)
    config['parameters']['clearance']['source'] = 'PLACEHOLDER'
    config['parameters']['clearance']['evidence'] = 'human'
    path = tmp_path / 'drug.yaml'
    path.write_text(yaml.safe_dump(config))
    with pytest.raises(ConfigError, match='PLACEHOLDER'):
        load_drug(str(path))


def test_unknown_evidence_fails(tmp_path):
    with pytest.raises(ConfigError, match='evidence'):
        load_drug(write_drug(tmp_path, 'clearance', 'evidence', 'strong'))


def test_unknown_unit_fails(tmp_path):
    with pytest.raises(ConfigError, match='gallons/h'):
        load_drug(write_drug(tmp_path, 'clearance', 'unit', 'gallons/h'))


def test_zero_clearance_fails(tmp_path):
    with pytest.raises(ConfigError, match='clearance'):
        load_drug(write_drug(tmp_path, 'clearance', 'value', 0.0))


def test_zero_emax_is_allowed(tmp_path):
    drug = load_drug(write_drug(tmp_path, 'emax', 'value', 0.0))
    assert drug.emax.value == 0.0


def test_text_value_fails(tmp_path):
    with pytest.raises(ConfigError, match='number'):
        load_drug(write_drug(tmp_path, 'clearance', 'value', 'ten'))


def test_missing_parameter_fails(tmp_path):
    config = copy.deepcopy(GOOD_DRUG)
    del config['parameters']['ec50']
    path = tmp_path / 'drug.yaml'
    path.write_text(yaml.safe_dump(config))
    with pytest.raises(ConfigError, match='ec50'):
        load_drug(str(path))


def test_missing_or_broken_file_fails(tmp_path):
    with pytest.raises(ConfigError):
        load_drug(str(tmp_path / 'nothing.yaml'))
    path = tmp_path / 'broken.yaml'
    path.write_text('name: [unclosed\n')
    with pytest.raises(ConfigError, match='YAML'):
        load_drug(str(path))


def test_dose_conversion(simple_drug):
    assert simple_drug.dose_to_mg(100.0, 1.8) == 100.0
    simple_drug.dose_basis = 'mg/m2'
    assert simple_drug.dose_to_mg(175.0, 2.0) == 350.0
    with pytest.raises(ConfigError):
        simple_drug.dose_to_mg(-1.0, 1.8)


def test_with_values_makes_a_changed_copy(simple_case):
    case = simple_case.with_values({'clearance': 20.0}, 'typed in')
    assert list(case.overrides) == ['CL']
    assert case.effective('clearance').value == 20.0
    assert case.effective('clearance').evidence == Evidence.ASSUMED
    # the original case is not changed
    assert simple_case.effective('clearance').value == 10.0


def test_with_values_rejects_bad_values(simple_case):
    with pytest.raises(ConfigError, match='clearance'):
        simple_case.with_values({'clearance': 0.0}, 'typed in')
    with pytest.raises(ConfigError, match='emax'):
        simple_case.with_values({'emax': -1.0}, 'typed in')


def test_weakest_evidence(simple_case):
    case = CaseConfig(simple_case.tumor, simple_case.drug)
    for name in DRUG_FIELDS + TUMOR_FIELDS:
        case.effective(name).evidence = Evidence.HUMAN
    assert case.weakest_evidence() == Evidence.HUMAN
    case.drug.emax.evidence = Evidence.PRECLINICAL
    assert case.weakest_evidence() == Evidence.PRECLINICAL


def test_engine_uses_every_override(simple_patient, simple_case):
    '''
    Change all six parameters and check that simulate() used each one.
    This catches a mismatch between our names and the engine symbols.
    '''
    case = simple_case
    for name in DRUG_FIELDS + TUMOR_FIELDS:
        value = case.effective(name).value * 1.5
        case = case.with_values({name: value}, 'override ' + name)

    result = simulate(simple_patient, case, DosingSchedule(events=()),
                      t_end_h=24.0, n_points=5)
    for name in DRUG_FIELDS + TUMOR_FIELDS:
        symbol = case.effective(name).name
        assert result.provenance[symbol] == 'override ' + name
