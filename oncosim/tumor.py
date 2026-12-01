'''
Pharmacodynamics: logistic tumor growth with a saturating drug effect.

    dT/dt = r * T * (1 - T / K) - E(C) * T
    E(C)  = Emax * C / (EC50 + C)

where T is tumor volume (cm^3), r the untreated growth rate (1/h), K
the carrying capacity (cm^3), Emax the maximum drug-induced loss rate
(1/h) and EC50 the concentration giving half of Emax (mg/L).

This is a simplified teaching framework in the spirit of published
PK/PD tumor-growth-inhibition models. It is not the Simeoni model, and
preclinical parameters from such models are not human parameters.

Numerical note: the state integrated is ln(T), not T. Effective
treatment drives T across several orders of magnitude, and integrating
the logarithm keeps the volume strictly positive and the problem well
conditioned. In log space the equation is

    d(ln T)/dt = r * (1 - exp(ln T) / K) - E(C)

Module name: this is the PD half of the model, but the module is called
tumor rather than pd so that it never collides with the conventional
`import pandas as pd`.
'''


def drug_effect(conc, emax, ec50):
    '''
    Saturating (Emax) drug effect.

        E(C) = Emax * C / (EC50 + C)

    **Parameters**

        conc: *float or numpy.ndarray*
            Plasma concentration, mg/L.
        emax: *float*
            Maximum drug-induced loss rate, 1/h.
        ec50: *float*
            Concentration producing half of emax, mg/L.

    **Returns**

        effect: *float or numpy.ndarray*
            The loss rate at this concentration, 1/h.
    '''
    # TODO: implement. Guard against a negative concentration, which
    #       can only come from a solver tolerance that is too loose.
    raise NotImplementedError('drug_effect() still needs to be written.')


def rhs_log(t, state, conc_fn, growth_rate, carrying_capacity, emax,
            ec50):
    '''
    Right-hand side of the tumor ODE, in log space.

    **Parameters**

        t: *float*
            Time, h.
        state: *numpy.ndarray*
            One-element array holding ln(T), with T in cm^3.
        conc_fn: *callable*
            A function of t returning the concentration at that time,
            in mg/L.
        growth_rate: *float*
            r, 1/h.
        carrying_capacity: *float*
            K, cm^3.
        emax: *float*
            Maximum drug-induced loss rate, 1/h.
        ec50: *float*
            Concentration at half of emax, mg/L.

    **Returns**

        derivative: *list, float*
            [d(ln T)/dt], in 1/h.
    '''
    # TODO: implement the log-space equation given in the module
    #       docstring.
    raise NotImplementedError('rhs_log() still needs to be written.')


def logistic_analytic(t, t0_volume, growth_rate, carrying_capacity):
    '''
    Closed-form logistic growth, with no drug present.

        T(t) = K / (1 + ((K - T0) / T0) * exp(-r * t))

    Used to check that a simulation with zero dose reproduces untreated
    growth exactly.

    **Parameters**

        t: *float or numpy.ndarray*
            Time, h.
        t0_volume: *float*
            Initial tumor volume T0, cm^3.
        growth_rate: *float*
            r, 1/h.
        carrying_capacity: *float*
            K, cm^3.

    **Returns**

        volume: *float or numpy.ndarray*
            Tumor volume in cm^3.
    '''
    # TODO: implement.
    raise NotImplementedError(
        'logistic_analytic() still needs to be written.')
