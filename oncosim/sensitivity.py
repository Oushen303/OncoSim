'''
Sensitivity analysis.

Varying one parameter at a time says nothing about what happens when
several are uncertain together, which is the realistic case here. The
parameter space is therefore sampled jointly with a Latin hypercube,
which covers each dimension evenly with far fewer runs than a grid.

The spread produced by this analysis is a scenario range. It is not a
confidence interval: it reflects the ranges assumed for the inputs,
not a statistical inference from data.
'''


# The columns of a tornado ranking. Pinned here so that plotting and
# sensitivity cannot drift apart: 'influence' is a signed measure in
# [-1, 1], negative meaning the metric falls as the parameter rises.
TORNADO_COLUMNS = ('parameter', 'influence')


def latin_hypercube(bounds, n_samples, seed=0):
    '''
    Draw a Latin hypercube sample over the given parameter ranges.

    **Parameters**

        bounds: *dict, str: tuple*
            Parameter name to (low, high).
        n_samples: *int*
            Number of samples to draw.
        seed: *int, optional*
            Seed, so a run can be reproduced.

    **Returns**

        samples: *list, dict*
            Each entry maps a parameter name to a sampled value.
    '''
    # TODO: implement with scipy.stats.qmc.LatinHypercube and
    #       scipy.stats.qmc.scale.
    raise NotImplementedError(
        'latin_hypercube() still needs to be written.')


def run_sweep(patient, case, schedule, t_end_h, bounds, n_samples=200,
              seed=0):
    '''
    Simulate across a sampled parameter space.

    **Parameters**

        patient: *Patient*
        case: *CaseConfig*
        schedule: *DosingSchedule*
        t_end_h: *float*
        bounds: *dict, str: tuple*
            Which parameters to vary, and over what range.
        n_samples: *int, optional*
        seed: *int, optional*

    **Returns**

        frame: *pandas.DataFrame*
            One row per sample: the sampled parameter values plus the
            resulting metrics.

    Note: this is the slowest thing in the project. Each sample is a
    full simulation. Build it against a small n_samples first, time one
    run, then decide how many samples the interface can afford.
    '''
    # TODO: implement.
    raise NotImplementedError('run_sweep() still needs to be written.')


def tornado(frame, target):
    '''
    Rank parameters by how strongly they move a chosen metric.

    **Parameters**

        frame: *pandas.DataFrame*
            Output of run_sweep.
        target: *str*
            Name of the metric column to explain.

    **Returns**

        ranking: *pandas.DataFrame*
            One row per parameter, ordered by absolute influence,
            strongest first. Columns are TORNADO_COLUMNS: the
            parameter symbol, and a signed influence in [-1, 1] that
            is negative when the metric falls as the parameter rises.
    '''
    # TODO: implement. Start with a rank correlation per parameter;
    #       Sobol indices are the fuller answer if time allows.
    raise NotImplementedError('tornado() still needs to be written.')
