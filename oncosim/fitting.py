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
            Model minus observation at each time point.

    Note: consider fitting on log volume rather than raw volume. Tumor
    volumes span orders of magnitude, and a plain least-squares fit
    will otherwise be dominated by the largest points.
    '''
    # TODO: implement using tumor.logistic_analytic.
    raise NotImplementedError('residuals() still needs to be written.')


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
    # TODO: implement with scipy.optimize.least_squares over the log
    #       parameters, looping over random starts and keeping the
    #       best. Record the seed in the result so the fit can be
    #       reproduced exactly.
    raise NotImplementedError('fit_growth() still needs to be written.')
