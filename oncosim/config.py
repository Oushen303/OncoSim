'''
Parameter configurations for drugs and tumors.

Every model parameter carries its own provenance: where the number came
from, what population it was measured in, and how strong that evidence
is. The interface shows this alongside the simulation, so a result is
never separated from the assumptions behind it.

Configurations live in data/drugs/*.yaml and data/tumors/*.yaml.
'''

from dataclasses import dataclass, field
from enum import Enum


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
        # TODO: return the four Parameter fields as a list.
        raise NotImplementedError('parameters() still needs to be written.')

    def weakest_evidence(self):
        '''
        The weakest evidence class among this drug's parameters.

        Used by the interface to label a whole scenario, so that a
        simulation resting on one assumed parameter is not presented as
        if it rested on human data.

        **Returns**

            evidence: *Evidence*
        '''
        # TODO: rank HUMAN > PRECLINICAL > ASSUMED and return the
        #       weakest one found.
        raise NotImplementedError(
            'weakest_evidence() still needs to be written.')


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
    # TODO: parse YAML, convert every value to canonical units via
    #       oncosim.units, and build the Parameter objects. Require
    #       source, population and evidence on every parameter - a
    #       parameter with no provenance should fail to load.
    raise NotImplementedError('load_drug() still needs to be written.')


def load_tumor(path):
    '''
    Read a tumor configuration from a YAML file.

    **Parameters**

        path: *str*
            Path to a file under data/tumors/.

    **Returns**

        config: *TumorConfig*
    '''
    # TODO: as load_drug.
    raise NotImplementedError('load_tumor() still needs to be written.')


class ConfigError(ValueError):
    '''Raised when a configuration file is missing or malformed.'''
