'''
Virtual patient: body size and starting tumor volume. These are
made-up profiles typed into the app, not real patient data.
'''

import math
from dataclasses import dataclass

# Allowed adult ranges
MIN_WEIGHT_KG = 20.0
MAX_WEIGHT_KG = 300.0
MIN_HEIGHT_CM = 100.0
MAX_HEIGHT_CM = 250.0


class PatientValidationError(ValueError):
    '''Raised when a patient value is out of range.'''


@dataclass(frozen=True)
class Patient:
    '''Weight (kg), height (cm) and tumor volume at the start (cm3).'''
    weight_kg: float
    height_cm: float
    tumor_volume_cm3: float

    def bsa_m2(self):
        '''
        Body surface area (m2) with the Du Bois formula.
        Du Bois D, Du Bois EF. Arch Intern Med. 1916;17:863-871.
        '''
        return 0.007184 * self.weight_kg ** 0.425 * self.height_cm ** 0.725

    def validate(self):
        '''Raise PatientValidationError listing every value out of range.'''
        problems = []
        if not MIN_WEIGHT_KG <= self.weight_kg <= MAX_WEIGHT_KG:
            problems.append('weight must be 20-300 kg')
        if not MIN_HEIGHT_CM <= self.height_cm <= MAX_HEIGHT_CM:
            problems.append('height must be 100-250 cm')
        if not math.isfinite(self.tumor_volume_cm3) \
                or self.tumor_volume_cm3 <= 0:
            problems.append('tumor volume must be a positive number')
        if problems:
            raise PatientValidationError('; '.join(problems))


def volume_from_diameter(diameter_cm):
    '''
    Tumor volume (cm3) from its diameter (cm), treating it as a sphere:
    V = pi / 6 * d^3.
    '''
    if not math.isfinite(diameter_cm) or diameter_cm <= 0:
        raise ValueError('tumor diameter must be a positive number')
    return math.pi / 6 * diameter_cm ** 3


def lb_to_kg(pounds):
    '''Weight in pounds to kilograms.'''
    return pounds * 0.45359237


def inch_to_cm(inches):
    '''Length in inches to centimeters.'''
    return inches * 2.54
