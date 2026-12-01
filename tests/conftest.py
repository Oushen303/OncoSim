'''
Shared pytest fixtures.

The parameter values here are deliberately round numbers chosen to make
hand calculation easy. They are not meant to resemble any real drug.
'''

import pytest

from oncosim.config import (CaseConfig, DrugConfig, Evidence, Parameter,
                            TumorConfig)
from oncosim.patient import Patient


def _param(name, value, unit):
    '''
    Build a Parameter with test provenance.

    **Parameters**

        name: *str*
        value: *float*
        unit: *str*

    **Returns**

        param: *Parameter*
    '''
    return Parameter(
        name=name,
        value=value,
        unit=unit,
        source='test fixture',
        population='none',
        evidence=Evidence.ASSUMED,
    )


@pytest.fixture
def simple_drug():
    '''
    A drug with CL = 10 L/h and Vd = 100 L, so k = 0.1 1/h.

    **Returns**

        drug: *DrugConfig*
    '''
    return DrugConfig(
        name='TestDrug',
        clearance=_param('CL', 10.0, 'L/h'),
        volume_dist=_param('Vd', 100.0, 'L'),
        emax=_param('Emax', 0.05, '1/h'),
        ec50=_param('EC50', 1.0, 'mg/L'),
        dose_basis='mg',
        notes='test fixture',
    )


@pytest.fixture
def simple_tumor():
    '''
    A tumor with r = 0.01 1/h and K = 1000 cm^3.

    **Returns**

        tumor: *TumorConfig*
    '''
    return TumorConfig(
        name='TestTumor',
        growth_rate=_param('r', 0.01, '1/h'),
        carrying_capacity=_param('K', 1000.0, 'cm3'),
        notes='test fixture',
    )


@pytest.fixture
def simple_case(simple_tumor, simple_drug):
    '''
    The two fixtures above, paired.

    **Returns**

        case: *CaseConfig*
    '''
    return CaseConfig(tumor=simple_tumor, drug=simple_drug)


@pytest.fixture
def simple_patient():
    '''
    A 70 kg, 170 cm patient with a 10 cm^3 tumor.

    **Returns**

        patient: *Patient*
    '''
    return Patient(weight_kg=70.0, height_cm=170.0,
                   tumor_volume_cm3=10.0)
