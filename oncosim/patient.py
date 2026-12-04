'''
Virtual patient profiles.

A Patient holds the body measurements a simulation needs, plus the
baseline tumor burden. All values are in canonical units (see
oncosim.units).

Note: these are synthetic profiles entered by the user. OncoSim never
reads, stores, or requires data from a real patient.
'''

import math

from dataclasses import dataclass


# Plausible adult ranges. A value outside these is almost always a
# typo or a unit mix-up rather than a patient OncoSim should simulate.
MIN_WEIGHT_KG = 20.0
MAX_WEIGHT_KG = 300.0
MIN_HEIGHT_CM = 100.0
MAX_HEIGHT_CM = 250.0


class PatientValidationError(ValueError):
    '''Raised when a patient profile is physically implausible.'''


@dataclass(frozen=True)
class Patient:
    '''
    A virtual patient profile.

    Values:

        * weight_kg (float): body mass in kilograms
        * height_cm (float): standing height in centimeters
        * tumor_volume_cm3 (float): initial tumor volume in cm^3

    Functions:

        * bsa_m2(), body surface area via the Du Bois formula
        * validate(), raise if any field is out of plausible range
    '''

    weight_kg: float
    height_cm: float
    tumor_volume_cm3: float

    def bsa_m2(self):
        '''
        Body surface area from the Du Bois formula.

            BSA = 0.007184 * weight_kg^0.425 * height_cm^0.725

        BSA is used only where a drug is dosed per square meter. It is
        not used to adjust clearance or any other PK parameter unless a
        drug configuration explicitly defines such a covariate model.

        **Returns**

            bsa: *float*
                Body surface area in m^2.

        **References**

            Du Bois D, Du Bois EF. Arch Intern Med. 1916;17:863-871.
        '''
        return (0.007184
                * self.weight_kg ** 0.425
                * self.height_cm ** 0.725)

    def validate(self):
        '''
        Check that every field is within a plausible adult range.

        **Returns**

            None

        **Raises**

            PatientValidationError
                If a value is non-positive or outside the accepted
                range. The message should name the offending field and
                the range it must fall in.
        '''
        problems = []

        # Every field is checked before anything is raised, so the
        # interface can show the user the complete list of corrections
        # in one pass instead of one error per round trip.
        if not MIN_WEIGHT_KG <= self.weight_kg <= MAX_WEIGHT_KG:
            problems.append(
                'weight is %.4g kg; it must be between %g and %g kg'
                % (self.weight_kg, MIN_WEIGHT_KG, MAX_WEIGHT_KG))

        if not MIN_HEIGHT_CM <= self.height_cm <= MAX_HEIGHT_CM:
            problems.append(
                'height is %.4g cm; it must be between %g and %g cm'
                % (self.height_cm, MIN_HEIGHT_CM, MAX_HEIGHT_CM))

        if self.tumor_volume_cm3 <= 0.0:
            problems.append(
                'tumor volume is %.4g cm^3; it must be greater than 0'
                % (self.tumor_volume_cm3,))

        if problems:
            raise PatientValidationError(
                'invalid patient profile: ' + '; '.join(problems))


def volume_from_diameter(diameter_cm):
    '''
    Convert a tumor diameter to a volume using a spherical approximation.

        V = (pi / 6) * d^3

    The spherical assumption is a simplification and is surfaced to the
    user in the interface whenever this conversion is applied.

    **Parameters**

        diameter_cm: *float*
            The longest tumor diameter, in centimeters.

    **Returns**

        volume: *float*
            Tumor volume in cm^3.
    '''
    if diameter_cm <= 0.0:
        raise ValueError(
            'tumor diameter must be greater than 0, got %.4g cm'
            % (diameter_cm,))
    return (math.pi / 6.0) * diameter_cm ** 3
