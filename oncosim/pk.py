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
    # TODO: implement. C = A / Vd, then dA/dt = R_in(t) - CL * C.
    raise NotImplementedError('pk.rhs() still needs to be written.')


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
    # TODO: implement.
    raise NotImplementedError(
        'pk.concentration() still needs to be written.')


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
    # TODO: implement with numpy.where so arrays work elementwise.
    raise NotImplementedError(
        'analytic_single_infusion() still needs to be written.')
