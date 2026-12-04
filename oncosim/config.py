'''
Parameter configurations for drugs and tumors.

Every model parameter carries its own provenance: where the number came
from, what population it was measured in, and how strong that evidence
is. The interface shows this alongside the simulation, so a result is
never separated from the assumptions behind it.

Configurations live in data/drugs/*.yaml and data/tumors/*.yaml.
'''

import os

from dataclasses import dataclass, field
from enum import Enum

import yaml

from oncosim import units


class ConfigError(ValueError):
    '''Raised when a configuration file is missing or malformed.'''


class Evidence(Enum):
    '''
    How well supported a parameter value is.

        HUMAN        measured in a human study
        PRECLINICAL  measured in animals or in vitro
        ASSUMED      a demonstration value with no source behind it
    '''

    HUMAN = 'human'
    PRECLINICAL = 'preclinical'
    ASSUMED = 'assumed'


# A higher rank is stronger evidence. Used to find the weakest
# parameter in a configuration, which is what a whole scenario has to
# be labelled with.
EVIDENCE_RANK = {
    Evidence.ASSUMED: 0,
    Evidence.PRECLINICAL: 1,
    Evidence.HUMAN: 2,
}


@dataclass(frozen=True)
class Parameter:
    '''
    A single model parameter together with its provenance.

    Values:

        * name (str): the symbol used in the model, ex. 'CL'
        * value (float): the number, in canonical units
        * unit (str): the canonical unit, ex. 'L/h'
        * source (str): citation, URL, or 'demonstration assumption'
        * population (str): who or what it was measured in
        * evidence (Evidence): the evidence class
    '''

    name: str
    value: float
    unit: str
    source: str
    population: str
    evidence: Evidence


@dataclass(frozen=True)
class DrugConfig:
    '''
    PK and PD parameters for one drug.

    Values:

        * name (str): display name, ex. 'Paclitaxel'
        * clearance (Parameter): CL, L/h
        * volume_dist (Parameter): Vd, L
        * emax (Parameter): maximum drug-induced loss rate, 1/h
        * ec50 (Parameter): concentration at half of emax, mg/L
        * dose_basis (str): 'mg' for a flat dose, 'mg/m2' for BSA-based
        * notes (str): formulation, context, and any caveats

    Functions:

        * parameters(), every Parameter in this config
        * weakest_evidence(), the lowest evidence class present
    '''

    name: str
    clearance: Parameter
    volume_dist: Parameter
    emax: Parameter
    ec50: Parameter
    dose_basis: str
    notes: str = ''

    def parameters(self):
        '''
        List every Parameter held by this configuration.

        **Returns**

            params: *list, Parameter*
        '''
        return [self.clearance, self.volume_dist, self.emax, self.ec50]

    def weakest_evidence(self):
        '''
        The weakest evidence class among this drug's parameters.

        Used by the interface to label a whole scenario, so that a
        simulation resting on one assumed parameter is not presented as
        if it rested on human data.

        **Returns**

            evidence: *Evidence*
        '''
        return min(
            (p.evidence for p in self.parameters()),
            key=lambda e: EVIDENCE_RANK[e],
        )


@dataclass(frozen=True)
class TumorConfig:
    '''
    Growth parameters for one tumor type.

    Values:

        * name (str): display name, ex. 'Breast cancer'
        * growth_rate (Parameter): r, 1/h
        * carrying_capacity (Parameter): K, cm^3
        * notes (str): context and caveats
    '''

    name: str
    growth_rate: Parameter
    carrying_capacity: Parameter
    notes: str = ''


@dataclass(frozen=True)
class CaseConfig:
    '''
    A tumor-drug pairing, with any parameters specific to the pair.

    Drug sensitivity is a property of the pairing, not of the drug
    alone, so emax and ec50 may be overridden here. A pairing without
    its own sensitivity data must not silently inherit another tumor's.

    Values:

        * tumor (TumorConfig)
        * drug (DrugConfig)
        * overrides (dict, str: Parameter): pair-specific parameters
    '''

    tumor: TumorConfig
    drug: DrugConfig
    overrides: dict = field(default_factory=dict)


# How each parameter is described in a configuration file. For every
# field: the model symbol, the canonical unit, the table used to
# convert the numerator, the table used to convert the denominator,
# and whether the value has to be strictly positive.
#
# A None numerator table means the numerator is dimensionless, as in
# the '1/h' of a rate constant.
_SPECS = {
    'clearance': ('CL', 'L/h', units.VOLUME_TO_LITER,
                  units.TIME_TO_HOUR, True),
    'volume_dist': ('Vd', 'L', units.VOLUME_TO_LITER, None, True),
    'emax': ('Emax', '1/h', None, units.TIME_TO_HOUR, False),
    'ec50': ('EC50', 'mg/L', units.MASS_TO_MG,
             units.VOLUME_TO_LITER, True),
    'growth_rate': ('r', '1/h', None, units.TIME_TO_HOUR, False),
    'carrying_capacity': ('K', 'cm3', units.TUMOR_VOLUME_TO_CM3,
                          None, True),
}

DRUG_FIELDS = ('clearance', 'volume_dist', 'emax', 'ec50')
TUMOR_FIELDS = ('growth_rate', 'carrying_capacity')

DOSE_BASES = ('mg', 'mg/m2')

REQUIRED_KEYS = ('value', 'unit', 'source', 'population', 'evidence')


def _factor(unit, table):
    '''
    How many canonical units one of the given unit is worth.

    **Parameters**

        unit: *str*
            The unit as written in the configuration file. A
            dimensionless part is written as '1'.
        table: *dict, str, float or None*
            The conversion table for this part of the unit, or None if
            the part is dimensionless.

    **Returns**

        factor: *float*
            The number of canonical units in one of the given unit.

    **Raises**

        UnitError
            If the unit does not belong to the table, or a
            dimensionless part was written as something other than '1'.
    '''
    if table is None:
        if unit != '1':
            raise units.UnitError(
                "expected a dimensionless '1' here, got '%s'" % (unit,))
        return 1.0
    return units.convert(1.0, unit, table)


def _to_canonical(value, unit, spec):
    '''
    Convert one parameter value into its canonical unit.

    A compound unit is split on '/' and each part is converted with its
    own table, so 'mL/min' and 'L/h' both arrive as L/h without having
    to enumerate every pair of units anyone might write.

    **Parameters**

        value: *float*
            The value as written in the configuration file.
        unit: *str*
            The unit as written in the configuration file.
        spec: *tuple*
            One entry of _SPECS.

    **Returns**

        converted: *float*
            The value in the canonical unit.

    **Raises**

        UnitError
            If the unit has the wrong shape or an unknown part.
    '''
    _, canonical, num_table, den_table, _ = spec

    parts = unit.split('/')
    expected_parts = len(canonical.split('/'))
    if len(parts) != expected_parts:
        raise units.UnitError(
            "unit '%s' does not have the shape of '%s'"
            % (unit, canonical))

    numerator = _factor(parts[0], num_table)
    denominator = 1.0
    if expected_parts == 2:
        denominator = _factor(parts[1], den_table)

    return value * numerator / denominator


def _build_parameter(field_name, raw, problems):
    '''
    Validate one parameter entry and turn it into a Parameter.

    Problems are appended to the given list rather than raised, so the
    caller can report everything wrong with a file at once instead of
    one error per edit.

    **Parameters**

        field_name: *str*
            The key this entry appeared under, ex. 'clearance'.
        raw: *dict*
            The mapping read from the configuration file.
        problems: *list, str*
            Collects human-readable descriptions of what is wrong.
            Appended to in place.

    **Returns**

        param: *Parameter or None*
            The parameter, or None if the entry could not be built.
    '''
    symbol, canonical, _, _, positive = _SPECS[field_name]

    if not isinstance(raw, dict):
        problems.append("'%s' must be a mapping of %s"
                        % (field_name, ', '.join(REQUIRED_KEYS)))
        return None

    # Provenance is not optional. A parameter with no source is the one
    # thing this project refuses to simulate with, so the check happens
    # here at the boundary rather than being left to whoever reads the
    # resulting plot.
    missing = [key for key in REQUIRED_KEYS
               if raw.get(key) in (None, '')]
    if missing:
        problems.append("'%s' is missing %s"
                        % (field_name, ', '.join(missing)))
        return None

    try:
        evidence = Evidence(raw['evidence'])
    except ValueError:
        problems.append(
            "'%s' has evidence '%s'; it must be one of %s"
            % (field_name, raw['evidence'],
               ', '.join(e.value for e in Evidence)))
        return None

    source = str(raw['source'])
    if evidence is not Evidence.ASSUMED and 'PLACEHOLDER' in source:
        problems.append(
            "'%s' still has a placeholder source but claims '%s' "
            'evidence' % (field_name, evidence.value))
        return None

    try:
        value = float(raw['value'])
    except (TypeError, ValueError):
        problems.append("'%s' has a non-numeric value %r"
                        % (field_name, raw['value']))
        return None

    try:
        value = _to_canonical(value, str(raw['unit']),
                              _SPECS[field_name])
    except units.UnitError as error:
        problems.append("'%s': %s" % (field_name, error))
        return None

    if positive and value <= 0.0:
        problems.append("'%s' must be greater than 0, got %.4g %s"
                        % (field_name, value, canonical))
        return None
    if not positive and value < 0.0:
        problems.append("'%s' must not be negative, got %.4g %s"
                        % (field_name, value, canonical))
        return None

    return Parameter(
        name=symbol,
        value=value,
        unit=canonical,
        source=source,
        population=str(raw['population']),
        evidence=evidence,
    )


def _read_config(path, expected_fields, extra_keys):
    '''
    Read a configuration file and validate its shared structure.

    **Parameters**

        path: *str*
            Path to the YAML file.
        expected_fields: *tuple, str*
            The parameter keys this kind of file must define, and the
            only ones it may define.
        extra_keys: *tuple, str*
            Top-level keys besides 'name' and 'parameters' that this
            kind of file must also define.

    **Returns**

        contents: *tuple*
            The raw mapping read from the file, and a dict mapping each
            expected field name to its Parameter.

    **Raises**

        ConfigError
            If the file is missing, unreadable, or malformed. The
            message names the file and every problem found in it.
    '''
    if not os.path.isfile(path):
        raise ConfigError('no configuration file at %s' % (path,))

    try:
        with open(path) as handle:
            raw = yaml.safe_load(handle)
    except yaml.YAMLError as error:
        raise ConfigError('%s is not valid YAML: %s' % (path, error))

    if not isinstance(raw, dict):
        raise ConfigError('%s must contain a mapping at the top level'
                          % (path,))

    problems = []

    for key in ('name',) + extra_keys:
        if raw.get(key) in (None, ''):
            problems.append("missing top-level '%s'" % (key,))

    entries = raw.get('parameters')
    if not isinstance(entries, dict):
        problems.append("missing a 'parameters' mapping")
        entries = {}

    unexpected = sorted(set(entries) - set(expected_fields))
    if unexpected:
        # Caught rather than ignored: a misspelled key would otherwise
        # look like a missing parameter and send the reader hunting in
        # the wrong place.
        problems.append('unexpected parameter(s) %s; this file may '
                        'define only %s'
                        % (', '.join(unexpected),
                           ', '.join(expected_fields)))

    params = {}
    for field_name in expected_fields:
        if field_name not in entries:
            problems.append("missing parameter '%s'" % (field_name,))
            continue
        param = _build_parameter(field_name, entries[field_name],
                                 problems)
        if param is not None:
            params[field_name] = param

    if problems:
        raise ConfigError(
            '%s is not a usable configuration: %s'
            % (path, '; '.join(problems)))

    return raw, params


def load_drug(path):
    '''
    Read a drug configuration from a YAML file.

    **Parameters**

        path: *str*
            Path to a file under data/drugs/.

    **Returns**

        config: *DrugConfig*

    **Raises**

        ConfigError
            If a required field or unit is missing, naming the file and
            the field so the problem can be found quickly.
    '''
    raw, params = _read_config(path, DRUG_FIELDS, ('dose_basis',))

    dose_basis = str(raw['dose_basis'])
    if dose_basis not in DOSE_BASES:
        raise ConfigError(
            "%s has dose_basis '%s'; it must be one of %s"
            % (path, dose_basis, ', '.join(DOSE_BASES)))

    return DrugConfig(
        name=str(raw['name']),
        clearance=params['clearance'],
        volume_dist=params['volume_dist'],
        emax=params['emax'],
        ec50=params['ec50'],
        dose_basis=dose_basis,
        notes=str(raw.get('notes', '')).strip(),
    )


def load_tumor(path):
    '''
    Read a tumor configuration from a YAML file.

    **Parameters**

        path: *str*
            Path to a file under data/tumors/.

    **Returns**

        config: *TumorConfig*
    '''
    raw, params = _read_config(path, TUMOR_FIELDS, ())

    return TumorConfig(
        name=str(raw['name']),
        growth_rate=params['growth_rate'],
        carrying_capacity=params['carrying_capacity'],
        notes=str(raw.get('notes', '')).strip(),
    )
