'''
Summary metrics computed from a simulation.

The first version reports exposure and tumor response only. Survival,
cure probability and toxicity are deliberately absent: they need data
and model structure this project does not have.
'''

import numpy as np
from scipy.integrate import trapezoid


def cmax(conc):
    '''
    Peak simulated concentration.

    **Parameters**

        conc: *numpy.ndarray*
            Concentration time course, mg/L.

    **Returns**

        peak: *float*
            The maximum value, mg/L.
    '''
    values = np.asarray(conc)
    if values.size == 0:
        raise ValueError('concentration series cannot be empty')
    return float(np.max(values))


def auc(t_h, conc):
    '''
    Area under the concentration-time curve, by the trapezoid rule.

    **Parameters**

        t_h: *numpy.ndarray*
            Time grid, h.
        conc: *numpy.ndarray*
            Concentration at each time, mg/L.

    **Returns**

        area: *float*
            Exposure over the simulated window, in mg*h/L.
    '''
    times = np.asarray(t_h)
    values = np.asarray(conc)
    if times.size == 0 or values.size == 0:
        raise ValueError('time and concentration series cannot be empty')
    if times.shape != values.shape:
        raise ValueError('time and concentration series must match')
    if np.any(np.diff(times) <= 0):
        raise ValueError('time values must be strictly increasing')
    return float(trapezoid(values, times))


def tumor_change_percent(volume):
    '''
    Change in tumor volume relative to baseline.

    **Parameters**

        volume: *numpy.ndarray*
            Tumor volume time course, cm^3.

    **Returns**

        percent: *float*
            100 * (final - initial) / initial. Negative means the
            simulated tumor shrank.
    '''
    values = np.asarray(volume)
    if values.size == 0:
        raise ValueError('tumor volume series cannot be empty')
    if values[0] <= 0:
        raise ValueError('initial tumor volume must be positive')
    return float(100.0 * (values[-1] - values[0]) / values[0])


def summarize(t_h, conc, volume):
    '''
    Collect every metric into one dictionary.

    **Parameters**

        t_h: *numpy.ndarray*
            Time grid, h.
        conc: *numpy.ndarray*
            Concentration time course, mg/L.
        volume: *numpy.ndarray*
            Tumor volume time course, cm^3.

    **Returns**

        metrics: *dict, str: float*
            Keys: cmax_mg_L, auc_mg_h_L, final_volume_cm3,
            change_percent.
    '''
    times = np.asarray(t_h)
    concentrations = np.asarray(conc)
    volumes = np.asarray(volume)
    if times.shape != volumes.shape:
        raise ValueError('time and tumor volume series must match')
    return {
        'cmax_mg_L': cmax(concentrations),
        'auc_mg_h_L': auc(times, concentrations),
        'final_volume_cm3': float(volumes[-1]),
        'change_percent': tumor_change_percent(volumes),
    }
