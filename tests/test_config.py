'''
Tests for parameter configuration loading.

The point of these tests is not that YAML parses. It is that a file
without provenance, with a bad unit, or with a typo in a key fails to
load loudly, instead of producing a simulation that looks fine.

Each test starts from a known-good configuration dictionary, breaks
exactly one thing, writes it out, and checks that loading complains
about that thing. Building the file from a dictionary rather than by
editing text keeps a test's intent visible: the diff from a working
file is one line of Python.
'''

import copy

import pytest
import yaml

from oncosim.config import ConfigError, Evidence, load_drug, load_tumor


def provenance(**overrides):
    '''
    A complete set of provenance fields, with optional changes.

    **Parameters**

        overrides: *dict, str*
            Fields to replace, ex. evidence='human'.

    **Returns**

        fields: *dict*
            source, population and evidence.
    '''
    fields = {
        'source': 'test',
        'population': 'none',
        'evidence': 'assumed',
    }
    fields.update(overrides)
    return fields


def good_drug():
    '''
    A drug configuration that loads without complaint.

    The values match the simple_drug fixture in conftest, so k = 0.1
    per hour and the numbers are easy to check by hand.

    **Returns**

        config: *dict*
            A mapping ready to be written as YAML.
    '''
    return {
        'name': 'TestDrug',
        'dose_basis': 'mg',
        'notes': 'a test drug',
        'parameters': {
            'clearance': dict(value=10.0, unit='L/h', **provenance()),
            'volume_dist': dict(value=100.0, unit='L', **provenance()),
            'emax': dict(value=0.05, unit='1/h', **provenance()),
            'ec50': dict(value=1.0, unit='mg/L', **provenance()),
        },
    }


def good_tumor():
    '''
    A tumor configuration that loads without complaint.

    **Returns**

        config: *dict*
            A mapping ready to be written as YAML.
    '''
    return {
        'name': 'TestTumor',
        'parameters': {
            'growth_rate': dict(value=0.01, unit='1/h', **provenance()),
            'carrying_capacity': dict(value=1000.0, unit='cm3',
                                      **provenance()),
        },
    }


def write(tmp_path, config, name='config.yaml'):
    '''
    Write a configuration dictionary to a temporary YAML file.

    **Parameters**

        tmp_path: *pathlib.Path*
            The pytest-provided temporary directory.
        config: *dict*
            The configuration to write.
        name: *str, optional*
            The file name to use.

    **Returns**

        path: *str*
            The path the file was written to.
    '''
    path = tmp_path / name
    path.write_text(yaml.safe_dump(config))
    return str(path)


def broken(breakage):
    '''
    A good drug configuration with one thing changed.

    **Parameters**

        breakage: *function*
            Called with the configuration dictionary; mutates it in
            place to introduce exactly one fault.

    **Returns**

        config: *dict*
            The broken configuration.
    '''
    config = copy.deepcopy(good_drug())
    breakage(config)
    return config


def test_shipped_drug_file_loads():
    '''
    The configuration file in the repository is loadable, so a broken
    template is caught by the test suite rather than at demo time.
    '''
    drug = load_drug('data/drugs/paclitaxel.yaml')
    assert drug.name == 'Paclitaxel'
    assert drug.dose_basis == 'mg/m2'
    assert len(drug.parameters()) == 4


def test_shipped_tumor_file_loads():
    '''The tumor template in the repository is loadable.'''
    tumor = load_tumor('data/tumors/breast_cancer.yaml')
    assert tumor.name == 'Breast cancer'
    assert tumor.carrying_capacity.unit == 'cm3'


def test_tumor_round_trips(tmp_path):
    '''A written tumor configuration comes back with its values.'''
    tumor = load_tumor(write(tmp_path, good_tumor()))
    assert tumor.name == 'TestTumor'
    assert tumor.growth_rate.value == pytest.approx(0.01)
    assert tumor.carrying_capacity.value == pytest.approx(1000.0)


def test_parameters_are_labelled_with_model_symbols(tmp_path):
    '''
    A Parameter carries the symbol used in the model, not the key used
    in the file, so a plot legend and the equations agree.
    '''
    drug = load_drug(write(tmp_path, good_drug()))
    symbols = [p.name for p in drug.parameters()]
    assert symbols == ['CL', 'Vd', 'Emax', 'EC50']


def test_weakest_evidence_is_the_weakest_present(tmp_path):
    '''
    One assumed parameter is enough to make the whole configuration
    assumed. A scenario must not be presented as resting on human data
    when any part of it does not.
    '''
    config = broken(lambda c: c['parameters']['clearance'].update(
        provenance(source='a human PK study', population='adults',
                   evidence='human')))
    drug = load_drug(write(tmp_path, config))
    assert drug.clearance.evidence is Evidence.HUMAN
    assert drug.weakest_evidence() is Evidence.ASSUMED


def test_units_are_converted_to_canonical(tmp_path):
    '''
    A clearance given in mL/min arrives as L/h. 10 L/h is the same as
    10000 / 60 mL/min, so the two files must produce the same number.
    '''
    config = broken(lambda c: c['parameters']['clearance'].update(
        value=10000.0 / 60.0, unit='mL/min'))
    drug = load_drug(write(tmp_path, config))
    assert drug.clearance.value == pytest.approx(10.0)
    assert drug.clearance.unit == 'L/h'


def test_missing_provenance_fails_to_load(tmp_path):
    '''
    A parameter with no source does not load. This is the rule the
    whole configuration layer exists to enforce.
    '''
    config = broken(
        lambda c: c['parameters']['clearance'].pop('source'))
    with pytest.raises(ConfigError) as excinfo:
        load_drug(write(tmp_path, config))
    assert 'source' in str(excinfo.value)


def test_placeholder_source_cannot_claim_real_evidence(tmp_path):
    '''
    Upgrading the evidence class without replacing the placeholder
    source is caught, so provenance cannot be claimed falsely by
    editing one line.
    '''
    config = broken(lambda c: c['parameters']['clearance'].update(
        source='PLACEHOLDER', evidence='human'))
    with pytest.raises(ConfigError) as excinfo:
        load_drug(write(tmp_path, config))
    assert 'placeholder' in str(excinfo.value)


def test_unknown_evidence_class_is_rejected(tmp_path):
    '''Only the three defined evidence classes are accepted.'''
    config = broken(lambda c: c['parameters']['emax'].update(
        evidence='pretty sure'))
    with pytest.raises(ConfigError) as excinfo:
        load_drug(write(tmp_path, config))
    assert 'pretty sure' in str(excinfo.value)


def test_unknown_unit_fails_and_lists_what_is_accepted(tmp_path):
    '''
    A bad unit names the units that would have worked, so the file is
    a one-line fix rather than a guessing game.
    '''
    config = broken(lambda c: c['parameters']['clearance'].update(
        unit='gallons/h'))
    with pytest.raises(ConfigError) as excinfo:
        load_drug(write(tmp_path, config))
    message = str(excinfo.value)
    assert 'gallons' in message
    assert 'mL' in message


def test_wrong_unit_shape_is_rejected(tmp_path):
    '''
    A clearance written as a plain volume is a dimensional error, not
    a missing conversion, and is reported as such.
    '''
    config = broken(
        lambda c: c['parameters']['clearance'].update(unit='L'))
    with pytest.raises(ConfigError) as excinfo:
        load_drug(write(tmp_path, config))
    assert 'shape' in str(excinfo.value)


def test_rate_numerator_must_be_dimensionless(tmp_path):
    '''
    A rate constant is 1/h. Writing mg/h would mean something else
    entirely, so it is not quietly accepted.
    '''
    config = broken(
        lambda c: c['parameters']['emax'].update(unit='mg/h'))
    with pytest.raises(ConfigError):
        load_drug(write(tmp_path, config))


def test_misspelled_parameter_key_is_rejected(tmp_path):
    '''
    An unexpected key is reported instead of ignored. Silently
    ignoring it would look like a missing parameter and send the
    reader hunting in the wrong place.
    '''
    def misspell(config):
        params = config['parameters']
        params['volume_distribution'] = params.pop('volume_dist')

    with pytest.raises(ConfigError) as excinfo:
        load_drug(write(tmp_path, broken(misspell)))
    assert 'volume_distribution' in str(excinfo.value)


def test_non_positive_clearance_is_rejected(tmp_path):
    '''A zero clearance is not a slow drug; it is a bad entry.'''
    config = broken(
        lambda c: c['parameters']['clearance'].update(value=0.0))
    with pytest.raises(ConfigError):
        load_drug(write(tmp_path, config))


def test_a_zero_emax_is_allowed(tmp_path):
    '''
    An ineffective drug is a legitimate scenario, and the no-effect
    case is what the simulation invariants are checked against, so
    emax may be zero even though clearance may not.
    '''
    config = broken(
        lambda c: c['parameters']['emax'].update(value=0.0))
    drug = load_drug(write(tmp_path, config))
    assert drug.emax.value == 0.0


def test_non_numeric_value_is_rejected(tmp_path):
    '''A value that is not a number is reported, not coerced.'''
    config = broken(
        lambda c: c['parameters']['ec50'].update(value='about one'))
    with pytest.raises(ConfigError) as excinfo:
        load_drug(write(tmp_path, config))
    assert 'ec50' in str(excinfo.value)


def test_every_problem_is_reported_at_once(tmp_path):
    '''
    A file with several faults names all of them, matching how
    Patient.validate behaves, so the user never fixes errors one
    round trip at a time.
    '''
    def break_three_things(config):
        config.pop('name')
        config['parameters']['clearance'].update(unit='gallons/h')
        config['parameters'].pop('ec50')

    with pytest.raises(ConfigError) as excinfo:
        load_drug(write(tmp_path, broken(break_three_things)))
    message = str(excinfo.value)
    assert 'name' in message
    assert 'gallons' in message
    assert 'ec50' in message


def test_bad_dose_basis_is_rejected(tmp_path):
    '''
    Dosing is either flat or per square meter. Anything else would
    silently change what a dose means.
    '''
    config = broken(lambda c: c.update(dose_basis='mg/kg'))
    with pytest.raises(ConfigError) as excinfo:
        load_drug(write(tmp_path, config))
    assert 'dose_basis' in str(excinfo.value)


def test_missing_dose_basis_is_rejected(tmp_path):
    '''A drug file without a dose basis is incomplete, not flat-dosed.'''
    config = broken(lambda c: c.pop('dose_basis'))
    with pytest.raises(ConfigError) as excinfo:
        load_drug(write(tmp_path, config))
    assert 'dose_basis' in str(excinfo.value)


def test_missing_file_names_the_path(tmp_path):
    '''A missing file says which file, not just that one is missing.'''
    missing = str(tmp_path / 'nope.yaml')
    with pytest.raises(ConfigError) as excinfo:
        load_drug(missing)
    assert 'nope.yaml' in str(excinfo.value)


def test_malformed_yaml_is_reported_as_a_config_error(tmp_path):
    '''
    A syntax error in the file surfaces as a ConfigError, so the
    interface has one exception type to catch.
    '''
    path = tmp_path / 'bad.yaml'
    path.write_text('name: [unclosed\n')
    with pytest.raises(ConfigError):
        load_drug(str(path))


def test_an_empty_file_is_reported_as_a_config_error(tmp_path):
    '''An empty file is not an empty configuration.'''
    path = tmp_path / 'empty.yaml'
    path.write_text('')
    with pytest.raises(ConfigError):
        load_drug(str(path))
