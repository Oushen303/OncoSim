'''
Drug and tumor parameters, loaded from the YAML files in data/.

Every parameter must say where its value came from (source), who it
was measured in (population) and how good the evidence is. If one of
these is missing, the file does not load.
'''

import math
import os
from dataclasses import dataclass, field
from enum import Enum

import yaml


class ConfigError(ValueError):
    '''Raised when a configuration file or a parameter value is wrong.'''


class Evidence(Enum):
    '''How well a parameter value is supported.'''
    HUMAN = 'human'
    PRECLINICAL = 'preclinical'
    ASSUMED = 'assumed'


# From weakest to strongest
EVIDENCE_ORDER = [Evidence.ASSUMED, Evidence.PRECLINICAL, Evidence.HUMAN]

# For each parameter: (symbol used by the engine, unit used inside
# OncoSim, allowed units in the YAML file with the factor to convert
# them, True if the value has to be greater than 0)
PARAMETER_INFO = {
    'clearance': ('CL', 'L/h', {'L/h': 1.0, 'mL/min': 0.06}, True),
    'volume_dist': ('Vd', 'L', {'L': 1.0, 'mL': 0.001}, True),
    'emax': ('Emax', '1/h', {'1/h': 1.0, '1/day': 1 / 24}, False),
    'ec50': ('EC50', 'mg/L', {'mg/L': 1.0, 'ng/mL': 0.001}, True),
    'growth_rate': ('r', '1/h', {'1/h': 1.0, '1/day': 1 / 24}, False),
    'carrying_capacity': ('K', 'cm3', {'cm3': 1.0, 'mm3': 0.001}, True),
}

DRUG_FIELDS = ('clearance', 'volume_dist', 'emax', 'ec50')
TUMOR_FIELDS = ('growth_rate', 'carrying_capacity')
REQUIRED_KEYS = ('value', 'unit', 'source', 'population', 'evidence')


def check_value(name, value):
    '''
    Check that a parameter value is a usable number and return it as a
    float. Emax and r may be 0, the others must be greater than 0.

    **Parameters**

        name: *str*
            Parameter name, ex. 'clearance'.
        value: *float*

    **Returns**

        value: *float*
    '''
    try:
        value = float(value)
    except (TypeError, ValueError):
        raise ConfigError('%s must be a number, got %r' % (name, value))

    if not math.isfinite(value) or value < 0:
        raise ConfigError('%s must be a positive number, got %r'
                          % (name, value))
    if value == 0 and PARAMETER_INFO[name][3]:
        raise ConfigError('%s must be greater than 0' % name)
    return value


@dataclass
class Parameter:
    '''One model parameter and where its value came from.'''
    name: str
    value: float
    unit: str
    source: str
    population: str
    evidence: Evidence


@dataclass
class DrugConfig:
    '''Parameters of one drug. dose_basis is 'mg' or 'mg/m2'.'''
    name: str
    clearance: Parameter
    volume_dist: Parameter
    emax: Parameter
    ec50: Parameter
    dose_basis: str
    notes: str = ''

    def dose_to_mg(self, dose, bsa_m2):
        '''
        Turn the dose typed into the app into mg.

        **Parameters**

            dose: *float*
                In mg, or in mg/m2 if dose_basis is 'mg/m2'.
            bsa_m2: *float*
                Body surface area, m2.

        **Returns**

            dose_mg: *float*
        '''
        if dose < 0:
            raise ConfigError('dose cannot be negative')
        if self.dose_basis == 'mg/m2':
            return dose * bsa_m2
        return dose

    def parameters(self):
        '''The four parameters of the drug, as a list.'''
        return [self.clearance, self.volume_dist, self.emax, self.ec50]


@dataclass
class TumorConfig:
    '''Growth parameters of one tumor type.'''
    name: str
    growth_rate: Parameter
    carrying_capacity: Parameter
    notes: str = ''


@dataclass
class CaseConfig:
    '''
    A tumor and a drug that are simulated together.

    overrides holds parameters that were changed (by the sensitivity
    sweep). Its keys are the engine symbols ('CL', 'Vd', ...) because
    simulate() reads them that way.
    '''
    tumor: TumorConfig
    drug: DrugConfig
    overrides: dict = field(default_factory=dict)

    def effective(self, name):
        '''
        The parameter really used for a field name like 'clearance'.

        **Parameters**

            name: *str*

        **Returns**

            param: *Parameter*
        '''
        if name not in PARAMETER_INFO:
            raise ConfigError("unknown parameter '%s'" % name)
        symbol = PARAMETER_INFO[name][0]
        if symbol in self.overrides:
            return self.overrides[symbol]
        if name in DRUG_FIELDS:
            return getattr(self.drug, name)
        return getattr(self.tumor, name)

    def with_values(self, values, source):
        '''
        A copy of this case with some values changed. The new values
        are marked as assumed. This case itself is not changed.

        **Parameters**

            values: *dict, str: float*
                Ex. {'clearance': 20.0}.
            source: *str*
                Where the new values came from.

        **Returns**

            case: *CaseConfig*
        '''
        overrides = dict(self.overrides)
        for name, value in values.items():
            old = self.effective(name)
            overrides[old.name] = Parameter(
                old.name, check_value(name, value), old.unit, source,
                old.population, Evidence.ASSUMED)
        return CaseConfig(self.tumor, self.drug, overrides)

    def weakest_evidence(self):
        '''
        The weakest evidence among all six parameters.

        **Returns**

            evidence: *Evidence*
        '''
        weakest = Evidence.HUMAN
        for name in DRUG_FIELDS + TUMOR_FIELDS:
            evidence = self.effective(name).evidence
            if EVIDENCE_ORDER.index(evidence) < EVIDENCE_ORDER.index(weakest):
                weakest = evidence
        return weakest


def read_parameter(name, entry):
    '''
    Turn one parameter from a YAML file into a Parameter.

    **Parameters**

        name: *str*
            Ex. 'clearance'.
        entry: *dict*
            The keys under that name in the file.

    **Returns**

        param: *Parameter*
    '''
    if not isinstance(entry, dict):
        raise ConfigError("'%s' needs value, unit, source, population and "
                          "evidence" % name)
    for key in REQUIRED_KEYS:
        if entry.get(key) is None or str(entry[key]).strip() == '':
            raise ConfigError("'%s' is missing '%s'" % (name, key))

    try:
        evidence = Evidence(entry['evidence'])
    except ValueError:
        raise ConfigError("'%s': evidence must be human, preclinical or "
                          "assumed" % name)

    # A value without a real source can only be 'assumed'
    if 'PLACEHOLDER' in entry['source'] and evidence != Evidence.ASSUMED:
        raise ConfigError("'%s' has a PLACEHOLDER source, so its evidence "
                          "must be 'assumed'" % name)

    symbol, unit, allowed_units, _ = PARAMETER_INFO[name]
    if entry['unit'] not in allowed_units:
        raise ConfigError("'%s': unknown unit '%s', use one of: %s"
                          % (name, entry['unit'], ', '.join(allowed_units)))
    value = check_value(name, entry['value']) * allowed_units[entry['unit']]

    return Parameter(symbol, value, unit, entry['source'],
                     entry['population'], evidence)


def read_file(path, fields):
    '''
    Read a YAML file and the parameters it must contain.

    **Parameters**

        path: *str*
        fields: *tuple, str*
            The parameter names the file must have.

    **Returns**

        data: *dict*
            Everything in the file.
        params: *dict, str: Parameter*
    '''
    if not os.path.isfile(path):
        raise ConfigError('no configuration file at %s' % path)
    with open(path) as f:
        try:
            data = yaml.safe_load(f)
        except yaml.YAMLError:
            raise ConfigError('%s is not valid YAML' % path)
    if not isinstance(data, dict) or 'name' not in data \
            or not isinstance(data.get('parameters'), dict):
        raise ConfigError("%s needs 'name' and 'parameters'" % path)

    params = {}
    for name in fields:
        if name not in data['parameters']:
            raise ConfigError("%s: missing parameter '%s'" % (path, name))
        try:
            params[name] = read_parameter(name, data['parameters'][name])
        except ConfigError as error:
            raise ConfigError('%s: %s' % (path, error))
    return data, params


def load_drug(path):
    '''
    Load a drug from a YAML file in data/drugs/.

    **Parameters**

        path: *str*

    **Returns**

        drug: *DrugConfig*
    '''
    data, params = read_file(path, DRUG_FIELDS)
    if data.get('dose_basis') not in ('mg', 'mg/m2'):
        raise ConfigError('%s: dose_basis must be mg or mg/m2' % path)
    return DrugConfig(data['name'], params['clearance'],
                      params['volume_dist'], params['emax'], params['ec50'],
                      data['dose_basis'], data.get('notes', '').strip())


def load_tumor(path):
    '''
    Load a tumor from a YAML file in data/tumors/.

    **Parameters**

        path: *str*

    **Returns**

        tumor: *TumorConfig*
    '''
    data, params = read_file(path, TUMOR_FIELDS)
    return TumorConfig(data['name'], params['growth_rate'],
                       params['carrying_capacity'],
                       data.get('notes', '').strip())


# Keys every case in data/cases/*.yaml must have
CASE_KEYS = ('id', 'display_name', 'tumor_file', 'drug_file', 'model_scope',
             'schedule')
SCHEDULE_KEYS = ('dose_mg_per_m2', 'infusion_h', 'interval_h',
                 'example_cycles')


def load_cases(path):
    '''
    Load the list of tumor-drug cases with their example schedules.

    **Parameters**

        path: *str*
            Ex. 'data/cases/fda_supported_cases.yaml'.

    **Returns**

        cases: *list, dict*
            One dict per case, as written in the file.
    '''
    if not os.path.isfile(path):
        raise ConfigError('no case file at %s' % path)
    with open(path) as f:
        try:
            data = yaml.safe_load(f)
        except yaml.YAMLError:
            raise ConfigError('%s is not valid YAML' % path)
    if not isinstance(data, dict) or not isinstance(data.get('cases'), list):
        raise ConfigError("%s needs a list called 'cases'" % path)
    if not data['cases']:
        raise ConfigError('%s has no cases' % path)

    seen = set()
    for case in data['cases']:
        if not isinstance(case, dict):
            raise ConfigError('%s: each case needs keys like id and schedule'
                              % path)
        for key in CASE_KEYS:
            if key not in case:
                raise ConfigError('%s: a case is missing %s' % (path, key))
        if case['id'] in seen:
            raise ConfigError('%s: case %s is listed twice'
                              % (path, case['id']))
        seen.add(case['id'])
        if not isinstance(case['schedule'], dict):
            raise ConfigError('%s: case %s has no schedule'
                              % (path, case['id']))
        plan = case['schedule']
        for key in SCHEDULE_KEYS:
            if key not in plan:
                raise ConfigError('%s: case %s is missing %s'
                                  % (path, case['id'], key))
            # nan fails 0 < value, so it is caught here too
            if not isinstance(plan[key], (int, float)) \
                    or not 0 < plan[key] < math.inf:
                raise ConfigError('%s: case %s: %s must be a positive number'
                                  % (path, case['id'], key))
        if not isinstance(plan['example_cycles'], int):
            raise ConfigError('%s: case %s: example_cycles must be a whole '
                              'number' % (path, case['id']))
        if plan['infusion_h'] > plan['interval_h']:
            raise ConfigError('%s: case %s: the infusion is longer than the '
                              'time between doses' % (path, case['id']))
    return data['cases']
