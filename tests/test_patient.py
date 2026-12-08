'''
Tests for oncosim/patient.py.
'''

import pytest

from oncosim.patient import (Patient, PatientValidationError, inch_to_cm,
                             lb_to_kg, volume_from_diameter)


def test_bsa_known_value():
    # A 70 kg, 170 cm adult has a BSA of about 1.81 m2
    assert Patient(70.0, 170.0, 10.0).bsa_m2() == pytest.approx(1.81,
                                                                abs=0.01)


def test_volume_from_diameter():
    # pi / 6 * 2^3 = 4.18879
    assert volume_from_diameter(2.0) == pytest.approx(4.18879, rel=1e-5)
    with pytest.raises(ValueError):
        volume_from_diameter(0.0)


def test_all_problems_are_in_one_message():
    with pytest.raises(PatientValidationError) as error:
        Patient(-5.0, -170.0, -10.0).validate()
    assert 'weight' in str(error.value)
    assert 'height' in str(error.value)
    assert 'tumor volume' in str(error.value)


def test_values_on_the_limits_are_allowed():
    Patient(20.0, 100.0, 0.1).validate()
    Patient(300.0, 250.0, 0.1).validate()


def test_infinite_tumor_size_fails():
    with pytest.raises(PatientValidationError):
        Patient(70.0, 170.0, float('inf')).validate()


def test_us_units():
    assert lb_to_kg(1.0) == pytest.approx(0.4536, abs=1e-4)
    assert inch_to_cm(1.0) == 2.54
    # 154 lb and 67 in is about the same person as 70 kg and 170 cm
    patient = Patient(lb_to_kg(154.0), inch_to_cm(67.0), 10.0)
    assert patient.bsa_m2() == pytest.approx(1.81, abs=0.01)
