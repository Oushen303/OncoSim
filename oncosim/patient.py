'''
Virtual patient profiles.

A Patient holds the body measurements a simulation needs, plus the
baseline tumor burden. All values are in canonical units (see
oncosim.units).

Note: these are synthetic profiles entered by the user. OncoSim never
reads, stores, or requires data from a real patient.
'''

from dataclasses import dataclass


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
        # TODO: implement the Du Bois formula.
        raise NotImplementedError('bsa_m2() still needs to be written.')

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
        # TODO: check weight (20-300 kg), height (100-250 cm) and
        #       tumor volume (> 0). Collect ALL problems and raise once,
        #       rather than stopping at the first one.
        raise NotImplementedError('validate() still needs to be written.')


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
    # TODO: implement; raise ValueError for a non-positive diameter.
    raise NotImplementedError(
        'volume_from_diameter() still needs to be written.')
