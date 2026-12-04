'''
Canonical units and unit conversion helpers.

Every quantity inside OncoSim is stored in the canonical units defined
here. Conversion happens once, at the boundary, when a value is read
from user input or from a parameter configuration file. Nothing in the
model layer should ever deal with a non-canonical unit.

Canonical units
---------------
    time             hour  (h)
    mass (drug)      milligram  (mg)
    volume (fluid)   liter  (L)
    concentration    milligram per liter  (mg/L)
    clearance        liter per hour  (L/h)
    tumor volume     cubic centimeter  (cm^3)
    length           centimeter  (cm)
    body mass        kilogram  (kg)
    body surface     square meter  (m^2)
'''

# Multiply a value in the given unit by this factor to get the canonical
# unit. Extend these tables as new source units appear in the parameter
# configuration files.
TIME_TO_HOUR = {
    'h': 1.0,
    'hr': 1.0,
    'hour': 1.0,
    'min': 1.0 / 60.0,
    'day': 24.0,
    'd': 24.0,
    'week': 168.0,
}

MASS_TO_MG = {
    'mg': 1.0,
    'g': 1000.0,
    'ug': 1e-3,
    'mcg': 1e-3,
    'ng': 1e-6,
}

VOLUME_TO_LITER = {
    'L': 1.0,
    'mL': 1e-3,
    'dL': 0.1,
}

# Tumor volume is kept in cm^3 rather than liters, because that is the
# unit clinical imaging reports. Note that 1 cm^3 and 1 mL are the same
# volume; both spellings appear in the literature.
TUMOR_VOLUME_TO_CM3 = {
    'cm3': 1.0,
    'cc': 1.0,
    'mL': 1.0,
    'mm3': 1e-3,
    'L': 1000.0,
}


class UnitError(ValueError):
    '''Raised when a unit is unknown or incompatible with the target.'''


def convert(value, from_unit, table):
    '''
    Convert a value into the canonical unit of a given quantity.

    **Parameters**

        value: *float*
            The numeric value to convert.
        from_unit: *str*
            The unit that value is currently expressed in.
        table: *dict, str, float*
            One of the conversion tables in this module
            (ex. TIME_TO_HOUR).

    **Returns**

        converted: *float*
            The value expressed in the canonical unit.

    **Raises**

        UnitError
            If from_unit is not present in the table.
    '''
    if from_unit not in table:
        # List what IS accepted, so a typo in a config file is a
        # one-line fix rather than a guessing game.
        supported = ', '.join(sorted(table.keys()))
        raise UnitError(
            "unknown unit '%s'; supported units are: %s"
            % (from_unit, supported))
    return value * table[from_unit]
