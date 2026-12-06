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

import numpy as np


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
    if emax < 0:
        raise ValueError('Emax must be non-negative')
    if ec50 <= 0:
        raise ValueError('EC50 must be positive')
    nonnegative_conc = np.maximum(np.asarray(conc), 0.0)
    return emax * nonnegative_conc / (ec50 + nonnegative_conc)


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
    if growth_rate < 0:
        raise ValueError('growth rate must be non-negative')
    if carrying_capacity <= 0:
        raise ValueError('carrying capacity must be positive')
    volume = np.exp(state[0])
    effect = drug_effect(conc_fn(t), emax, ec50)
    return [growth_rate * (1.0 - volume / carrying_capacity) - effect]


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
    if t0_volume <= 0:
        raise ValueError('initial tumor volume must be positive')
    if growth_rate < 0:
        raise ValueError('growth rate must be non-negative')
    if carrying_capacity <= 0:
        raise ValueError('carrying capacity must be positive')

    time = np.asarray(t)
    initial_ratio = (carrying_capacity - t0_volume) / t0_volume
    return carrying_capacity / (
        1.0 + initial_ratio * np.exp(-growth_rate * time))
