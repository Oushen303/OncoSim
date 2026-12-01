'''
Summary metrics computed from a simulation.

The first version reports exposure and tumor response only. Survival,
cure probability and toxicity are deliberately absent: they need data
and model structure this project does not have.
'''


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
    # TODO: implement.
    raise NotImplementedError('cmax() still needs to be written.')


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
    # TODO: implement with numpy.trapezoid.
    raise NotImplementedError('auc() still needs to be written.')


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
    # TODO: implement.
    raise NotImplementedError(
        'tumor_change_percent() still needs to be written.')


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
    # TODO: implement.
    raise NotImplementedError('summarize() still needs to be written.')
