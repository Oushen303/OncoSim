'''
Parameter estimation.

Given an observed tumor growth curve, recover the growth parameters
that best reproduce it. This is the same idea as the curve fitting done
in class, with two differences: the model is an ODE rather than a
closed-form line, so every objective evaluation costs an integration,
and the parameters are strictly positive, so they are searched in log
space.

Observed curves are digitized from published figures; the source of
each dataset is recorded alongside it in data/observed/.
'''

import numpy as np
from scipy.optimize import least_squares

from oncosim import tumor


def residuals(params_log, t_obs, volume_obs, t0_volume):
    '''
    Residuals between the logistic model and observed volumes.

    **Parameters**

        params_log: *numpy.ndarray*
            Natural logarithms of [r, K]. Fitting in log space keeps
            both parameters positive without a constrained optimizer.
        t_obs: *numpy.ndarray*
            Observation times, h.
        volume_obs: *numpy.ndarray*
            Observed tumor volumes, cm^3.
        t0_volume: *float*
            Initial tumor volume, cm^3.

    **Returns**

        resid: *numpy.ndarray*
            Log model minus log observation at each time point.

    Note: consider fitting on log volume rather than raw volume. Tumor
    volumes span orders of magnitude, and a plain least-squares fit
    will otherwise be dominated by the largest points.
    '''
    growth_rate, carrying_capacity = np.exp(params_log)
    predicted = tumor.logistic_analytic(
        t_obs,
        t0_volume=t0_volume,
        growth_rate=growth_rate,
        carrying_capacity=carrying_capacity,
    )
    return np.log(predicted) - np.log(volume_obs)


def fit_growth(t_obs, volume_obs, t0_volume, n_starts=10, seed=0):
    '''
    Estimate r and K from an observed growth curve.

    **Parameters**

        t_obs: *numpy.ndarray*
            Observation times, h.
        volume_obs: *numpy.ndarray*
            Observed tumor volumes, cm^3.
        t0_volume: *float*
            Initial tumor volume, cm^3.
        n_starts: *int, optional*
            Number of random initial guesses. The objective is not
            convex, so a single start can land in a local minimum.
        seed: *int, optional*
            Seed for the starting points, so a fit is reproducible.

    **Returns**

        result: *dict*
            Keys: r, K, rss, r_squared, n_obs, converged, seed.

    **Raises**

        ValueError
            If fewer than three observations are supplied, since two
            parameters cannot be identified from two points.
    '''
    times = np.asarray(t_obs, dtype=float)
    volumes = np.asarray(volume_obs, dtype=float)
    if times.ndim != 1 or volumes.ndim != 1:
        raise ValueError('observations must be one-dimensional')
    if len(times) != len(volumes):
        raise ValueError('time and volume observations must match')
    if len(times) < 3:
        raise ValueError('at least three observations are required')
    if not np.all(np.isfinite(times)) or not np.all(np.isfinite(volumes)):
        raise ValueError('observations must be finite')
    if np.any(times < 0) or np.any(np.diff(times) <= 0):
        raise ValueError('observation times must be non-negative and ordered')
    if np.any(volumes <= 0) or t0_volume <= 0:
        raise ValueError('tumor volumes must be positive')
    if not isinstance(n_starts, int) or n_starts < 1:
        raise ValueError('n_starts must be a positive integer')

    lower_k = max(1e-6, float(np.min(volumes)) * 0.01)
    upper_k = max(float(np.max(volumes)), t0_volume) * 1e4
    start_lower = np.log([1e-8, lower_k])
    start_upper = np.log([10.0, upper_k])
    rng = np.random.default_rng(seed)

    initial_k = max(float(np.max(volumes)) * 2.0, t0_volume)
    informed = np.log([0.01, initial_k])
    starts = [np.clip(informed, start_lower, start_upper)]
    starts.extend(
        rng.uniform(start_lower, start_upper)
        for _ in range(n_starts - 1)
    )

    best = None
    best_rss = np.inf
    for start in starts:
        candidate = least_squares(
            residuals,
            start,
            args=(times, volumes, t0_volume),
        )
        candidate_rss = float(np.sum(candidate.fun ** 2))
        if candidate.success and candidate_rss < best_rss:
            best = candidate
            best_rss = candidate_rss

    if best is None:
        raise RuntimeError('growth fitting failed for every initial guess')

    growth_rate, carrying_capacity = np.exp(best.x)
    log_volumes = np.log(volumes)
    total_variation = float(np.sum(
        (log_volumes - np.mean(log_volumes)) ** 2))
    if total_variation == 0.0:
        r_squared = 1.0 if best_rss == 0.0 else float('nan')
    else:
        r_squared = 1.0 - best_rss / total_variation

    return {
        'r': float(growth_rate),
        'K': float(carrying_capacity),
        'rss': best_rss,
        'r_squared': float(r_squared),
        'n_obs': len(times),
        'converged': bool(best.success),
        'seed': seed,
    }
