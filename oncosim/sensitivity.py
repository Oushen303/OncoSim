'''
Sensitivity analysis.

Several parameters are changed at the same time (Latin hypercube
sampling), one simulation is run per sample, and the parameters are
ranked by their Spearman rank correlation with a result.

The spread only comes from the ranges we chose, so it is a scenario
range, not a confidence interval.
'''

import math

import pandas as pd
from scipy.stats import qmc, spearmanr

from oncosim.simulate import simulate

# The result columns added by run_sweep (same keys as result.metrics)
METRIC_COLUMNS = ['cmax_mg_L', 'auc_mg_h_L', 'final_volume_cm3',
                  'change_percent']


def latin_hypercube(bounds, n_samples, seed=0):
    '''
    Latin hypercube samples: each range is cut into n_samples pieces
    and every piece is used once.

    **Parameters**

        bounds: *dict, str: tuple*
            Parameter name to (low, high).
        n_samples: *int*
        seed: *int, optional*

    **Returns**

        samples: *list, dict*
            One dict of parameter values per sample.
    '''
    if not isinstance(n_samples, int) or n_samples < 2:
        raise ValueError('n_samples must be a whole number of at least 2')
    if not bounds:
        raise ValueError('no parameter ranges were given')
    for name, (low, high) in bounds.items():
        if not math.isfinite(low) or not math.isfinite(high) or low > high:
            raise ValueError('the range for %s is not valid' % name)

    # Sorted, so the same seed always gives the same samples.
    # A parameter with low == high (ex. a value of 0) is kept fixed.
    names = sorted(bounds)
    varied = [name for name in names if bounds[name][0] < bounds[name][1]]
    if varied:
        lows = [bounds[name][0] for name in varied]
        highs = [bounds[name][1] for name in varied]
        sampler = qmc.LatinHypercube(d=len(varied), seed=seed)
        points = qmc.scale(sampler.random(n_samples), lows, highs)

    samples = []
    for i in range(n_samples):
        sample = {}
        for name in names:
            sample[name] = bounds[name][0]
        if varied:
            sample.update(zip(varied, points[i]))
        samples.append(sample)
    return samples


def run_sweep(patient, case, schedule, t_end_h, bounds, n_samples=100):
    '''
    Run one simulation for every sample.

    **Parameters**

        patient, case, schedule, t_end_h:
            The same inputs as simulate().
        bounds: *dict, str: tuple*
            Ex. {'clearance': (10.0, 30.0)}.
        n_samples: *int, optional*

    **Returns**

        frame: *pandas.DataFrame*
            One row per sample: the sampled values and the results.
    '''
    rows = []
    for sample in latin_hypercube(bounds, n_samples):
        new_case = case.with_values(sample, 'sensitivity sweep')
        result = simulate(patient, new_case, schedule, t_end_h)
        row = dict(sample)
        row.update(result.metrics)
        rows.append(row)
    return pd.DataFrame(rows)


def tornado(frame, target):
    '''
    Rank the parameters by how strongly they change one result.

    **Parameters**

        frame: *pandas.DataFrame*
            Output of run_sweep.
        target: *str*
            One of METRIC_COLUMNS.

    **Returns**

        ranking: *pandas.DataFrame*
            Columns 'parameter' and 'influence' (between -1 and 1),
            strongest first.
    '''
    rows = []
    for name in frame.columns:
        if name in METRIC_COLUMNS:
            continue
        # A column that never changes has no correlation
        if frame[name].nunique() < 2 or frame[target].nunique() < 2:
            rho = 0.0
        else:
            rho = spearmanr(frame[name], frame[target]).statistic
        rows.append((name, float(rho)))

    rows.sort(key=lambda row: abs(row[1]), reverse=True)
    return pd.DataFrame(rows, columns=['parameter', 'influence'])
