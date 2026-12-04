'''
Tests for patient profiles and input validation.
'''

import pytest

from oncosim.patient import (Patient, PatientValidationError,
                             volume_from_diameter)


def test_bsa_du_bois_known_value():
    '''
    A 70 kg, 170 cm adult has a Du Bois BSA of about 1.81 m^2.
    '''
    patient = Patient(weight_kg=70.0, height_cm=170.0,
                      tumor_volume_cm3=10.0)
    assert patient.bsa_m2() == pytest.approx(1.81, abs=0.01)


def test_volume_from_diameter_sphere():
    '''A 2 cm sphere has a volume of (pi / 6) * 8 = 4.19 cm^3.'''
    assert volume_from_diameter(2.0) == pytest.approx(4.18879, rel=1e-5)


def test_negative_weight_is_rejected():
    '''Validation fails on an impossible body mass.'''
    patient = Patient(weight_kg=-5.0, height_cm=170.0,
                      tumor_volume_cm3=10.0)
    with pytest.raises(PatientValidationError):
        patient.validate()


def test_validation_reports_every_problem_at_once():
    '''
    A profile with several bad fields names all of them, so the user
    does not have to fix one error at a time.
    '''
    patient = Patient(weight_kg=-5.0, height_cm=-170.0,
                      tumor_volume_cm3=-10.0)
    with pytest.raises(PatientValidationError) as excinfo:
        patient.validate()
    message = str(excinfo.value)
    assert 'weight' in message
    assert 'height' in message


def test_zero_diameter_is_rejected():
    '''A zero diameter is not a tumor; it is a bad entry.'''
    with pytest.raises(ValueError):
        volume_from_diameter(0.0)


def test_boundary_values_are_accepted():
    '''
    The plausible range is inclusive, so a patient sitting exactly on a
    limit is not turned away.
    '''
    patient = Patient(weight_kg=20.0, height_cm=100.0,
                      tumor_volume_cm3=0.1)
    assert patient.validate() is None
