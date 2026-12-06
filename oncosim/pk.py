'''
Pharmacokinetics: a one-compartment model with intravenous infusion.

    dA/dt = R_in(t) - CL * C(t)
    C(t)  = A(t) / Vd

where A is the amount of drug in the body (mg), R_in is the infusion
rate (mg/h), CL is clearance (L/h), Vd is the apparent volume of
distribution (L) and C is plasma concentration (mg/L).

One compartment is a teaching simplification. Taxanes in particular are
usually described with two or three compartments and non-linear
disposition; a drug configuration records which formulation and study
its parameters came from.
'''

import numpy as np


def rhs(t, state, schedule, clearance, volume_dist):
    '''
    Right-hand side of the PK ODE, for use with scipy's solve_ivp.

    **Parameters**

        t: *float*
            Time, h.
        state: *numpy.ndarray*
            One-element array holding the drug amount A, in mg.
        schedule: *DosingSchedule*
            The dosing schedule, supplying R_in(t).
        clearance: *float*
            CL, in L/h.
        volume_dist: *float*
            Vd, in L.

    **Returns**

        derivative: *list, float*
            [dA/dt], in mg/h.
    '''
    if clearance <= 0:
        raise ValueError('clearance must be positive')
    if volume_dist <= 0:
        raise ValueError('volume of distribution must be positive')
    conc = concentration(state[0], volume_dist)
    return [schedule.rate_at(t) - clearance * conc]


def concentration(amount_mg, volume_dist):
    '''
    Plasma concentration from the amount of drug in the body.

    **Parameters**

        amount_mg: *float or numpy.ndarray*
            Drug amount A, in mg.
        volume_dist: *float*
            Vd, in L.

    **Returns**

        conc: *float or numpy.ndarray*
            Concentration in mg/L.
    '''
    if volume_dist <= 0:
        raise ValueError('volume of distribution must be positive')
    return np.asarray(amount_mg) / volume_dist


def analytic_single_infusion(t, dose_mg, infusion_h, clearance,
                             volume_dist):
    '''
    Closed-form concentration for one infusion into one compartment.

    With k = CL / Vd and R = dose_mg / infusion_h:

        during the infusion, t <= T:
            C(t) = (R / CL) * (1 - exp(-k * t))

        after the infusion, t > T:
            C(t) = (R / CL) * (1 - exp(-k * T)) * exp(-k * (t - T))

    This exists so the numerical solver can be checked against an exact
    answer. It is the strongest correctness test in the suite - if the
    integrator and this function disagree, one of them is wrong.

    **Parameters**

        t: *float or numpy.ndarray*
            Time, h.
        dose_mg: *float*
            Total dose, mg.
        infusion_h: *float*
            Infusion duration, h.
        clearance: *float*
            CL, L/h.
        volume_dist: *float*
            Vd, L.

    **Returns**

        conc: *float or numpy.ndarray*
            Concentration in mg/L.
    '''
    if infusion_h <= 0:
        raise ValueError('infusion duration must be positive')
    if clearance <= 0:
        raise ValueError('clearance must be positive')
    if volume_dist <= 0:
        raise ValueError('volume of distribution must be positive')
    if dose_mg < 0:
        raise ValueError('dose must be non-negative')

    time = np.asarray(t)
    elimination_rate = clearance / volume_dist
    infusion_rate = dose_mg / infusion_h
    during = ((infusion_rate / clearance)
              * (1.0 - np.exp(-elimination_rate * time)))
    concentration_at_stop = ((infusion_rate / clearance)
                             * (1.0 - np.exp(
                                 -elimination_rate * infusion_h)))
    after = concentration_at_stop * np.exp(
        -elimination_rate * (time - infusion_h))
    return np.where(time <= infusion_h, during, after)
