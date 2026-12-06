'''
Coupled PK/PD simulation.

This module is the single entry point the interface calls. Everything
above it (app.py) only collects inputs and draws pictures; everything
below it (pk, tumor, dosing) knows nothing about the interface. Keeping
that line sharp is what makes the whole engine testable.

Why the integration is split
----------------------------
The infusion rate R_in(t) is piecewise constant: non-zero during an
infusion, zero outside it. An adaptive solver chooses its own steps,
and a one-hour infusion inside a 500-hour simulation is small enough
that the solver can step straight over it. The dose then never enters
the system and the concentration curve comes out quietly, wrongly low -
no error, no warning.

The fix is to integrate between consecutive breakpoints from
DosingSchedule.breakpoints(), carrying the final state of each segment
into the next as its initial condition. Within a segment R_in is
constant, so the right-hand side is smooth and the solver behaves.
'''

from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp

from oncosim import metrics, pk, tumor
from oncosim.patient import PatientValidationError


@dataclass(frozen=True)
class SimulationResult:
    '''
    Everything one simulation run produces.

    Values:

        * t_h (numpy.ndarray): time grid, h
        * concentration (numpy.ndarray): plasma concentration, mg/L
        * tumor_volume (numpy.ndarray): treated tumor volume, cm^3
        * tumor_untreated (numpy.ndarray): same run with no drug, cm^3
        * metrics (dict, str: float): summary metrics, see
          oncosim.metrics
        * provenance (dict, str: str): parameter sources, carried
          through so a figure is never separated from its assumptions

    Functions:

        * to_dataframe(), the time series as a pandas DataFrame
        * to_csv(path), write that frame out
    '''

    t_h: object
    concentration: object
    tumor_volume: object
    tumor_untreated: object
    metrics: dict
    provenance: dict

    def to_dataframe(self):
        '''
        The time series as a pandas DataFrame.

        **Returns**

            frame: *pandas.DataFrame*
                Columns: time_h, concentration_mg_L, tumor_cm3,
                tumor_untreated_cm3.
        '''
        arrays = [
            np.asarray(self.t_h),
            np.asarray(self.concentration),
            np.asarray(self.tumor_volume),
            np.asarray(self.tumor_untreated),
        ]
        if len({len(values) for values in arrays}) != 1:
            raise ValueError('simulation result arrays must have equal length')
        return pd.DataFrame({
            'time_h': arrays[0],
            'concentration_mg_L': arrays[1],
            'tumor_cm3': arrays[2],
            'tumor_untreated_cm3': arrays[3],
        })

    def to_csv(self, path):
        '''
        Write the time series to a CSV file.

        **Parameters**

            path: *str*
                Destination file path.

        **Returns**

            None
        '''
        self.to_dataframe().to_csv(path, index=False)


@dataclass(frozen=True)
class _PKTrajectory:
    '''Internal dense PK trajectory, independent of the export grid.'''

    breakpoints: object
    solutions: object
    rates: object
    clearance: float
    volume_dist: float

    def concentration_at(self, time_h):
        '''Evaluate the continuous concentration trajectory at one time.'''
        index = np.searchsorted(
            self.breakpoints, time_h, side='right') - 1
        index = int(np.clip(index, 0, len(self.solutions) - 1))
        amount = float(self.solutions[index].sol(float(time_h))[0])
        return max(amount / self.volume_dist, 0.0)

    def cmax(self):
        '''Exact peak for piecewise-constant input and first-order loss.'''
        amounts = [0.0]
        for solution in self.solutions:
            amounts.extend([solution.y[0, 0], solution.y[0, -1]])
        return max(amounts) / self.volume_dist

    def auc(self):
        '''Exposure from the integrated PK mass balance.'''
        delivered = sum(
            rate * (right - left)
            for rate, left, right in zip(
                self.rates, self.breakpoints[:-1], self.breakpoints[1:])
        )
        final_amount = float(self.solutions[-1].y[0, -1])
        return max((delivered - final_amount) / self.clearance, 0.0)


def simulate_pk(schedule, clearance, volume_dist, t_end_h,
                n_points=2000):
    '''
    Integrate the PK model over a dosing schedule.

    **Parameters**

        schedule: *DosingSchedule*
            The infusions to deliver.
        clearance: *float*
            CL, L/h.
        volume_dist: *float*
            Vd, L.
        t_end_h: *float*
            End of the simulation, h.
        n_points: *int, optional*
            Number of points on the output grid.

    **Returns**

        t_h: *numpy.ndarray*
            Time grid, h.
        conc: *numpy.ndarray*
            Concentration at each grid point, mg/L.

    Implementation notes:

        1. Get the breakpoints from schedule.breakpoints(t_end_h).
        2. For each consecutive pair, call solve_ivp with
           dense_output=True and a tight tolerance (rtol=1e-8).
        3. Carry the final state forward as the next initial condition.
        4. Evaluate every segment's dense output on the part of the
           output grid that falls inside it.
    '''
    t_h, conc, _ = _integrate_pk(
        schedule, clearance, volume_dist, t_end_h, n_points)
    return t_h, conc


def _integrate_pk(schedule, clearance, volume_dist, t_end_h, n_points):
    '''Integrate PK and retain each segment's continuous solution.'''
    if clearance <= 0:
        raise ValueError('clearance must be positive')
    if volume_dist <= 0:
        raise ValueError('volume of distribution must be positive')
    if t_end_h <= 0:
        raise ValueError('simulation end time must be positive')
    if not isinstance(n_points, int) or n_points < 2:
        raise ValueError('n_points must be an integer of at least 2')

    t_h = np.linspace(0.0, t_end_h, n_points)
    amount_mg = np.empty_like(t_h)
    state = np.array([0.0])
    breakpoints = schedule.breakpoints(t_end_h)
    solutions = []
    rates = []

    for index, (left, right) in enumerate(
            zip(breakpoints[:-1], breakpoints[1:])):
        segment_rate = schedule.rate_at((left + right) / 2.0)
        solution = solve_ivp(
            lambda _t, y, rate=segment_rate: [
                rate - clearance * y[0] / volume_dist],
            (left, right), state, dense_output=True,
            rtol=1e-8, atol=1e-10,
        )
        if not solution.success:
            raise RuntimeError(
                f'PK integration failed on [{left}, {right}]: '
                f'{solution.message}')

        if index == len(breakpoints) - 2:
            mask = (t_h >= left) & (t_h <= right)
        else:
            mask = (t_h >= left) & (t_h < right)
        if np.any(mask):
            amount_mg[mask] = solution.sol(t_h[mask])[0]
        state = solution.y[:, -1]
        solutions.append(solution)
        rates.append(segment_rate)

    conc = pk.concentration(amount_mg, volume_dist)
    if np.any(conc < -1e-8):
        raise RuntimeError('PK solver produced a negative concentration')
    trajectory = _PKTrajectory(
        breakpoints=np.asarray(breakpoints),
        solutions=tuple(solutions),
        rates=tuple(rates),
        clearance=clearance,
        volume_dist=volume_dist,
    )
    return t_h, np.maximum(conc, 0.0), trajectory


def simulate(patient, case, schedule, t_end_h, n_points=2000):
    '''
    Run a full coupled PK/PD simulation.

    The PK is solved first and interpolated, then fed into the tumor
    ODE. The two are solved sequentially rather than as one system
    because the tumor does not affect drug disposition in this model -
    the coupling is one-way. Should a future version add a tumor sink
    for the drug, the two would have to be integrated together.

    **Parameters**

        patient: *Patient*
            The virtual patient profile.
        case: *CaseConfig*
            Tumor and drug configuration for this pairing.
        schedule: *DosingSchedule*
            The dosing schedule to simulate.
        t_end_h: *float*
            End of the simulation, h.
        n_points: *int, optional*
            Number of points on the output grid.

    **Returns**

        result: *SimulationResult*

    **Raises**

        PatientValidationError
            If the patient profile is implausible.
    '''
    _validate_patient(patient)
    parameters = _effective_parameters(case)

    t_h, concentration, pk_trajectory = _integrate_pk(
        schedule,
        clearance=parameters['CL'].value,
        volume_dist=parameters['Vd'].value,
        t_end_h=t_end_h,
        n_points=n_points,
    )
    tumor_volume = _simulate_tumor(
        patient.tumor_volume_cm3,
        t_h,
        pk_trajectory.concentration_at,
        pk_trajectory.breakpoints,
        growth_rate=parameters['r'].value,
        carrying_capacity=parameters['K'].value,
        emax=parameters['Emax'].value,
        ec50=parameters['EC50'].value,
    )
    untreated = tumor.logistic_analytic(
        t_h,
        t0_volume=patient.tumor_volume_cm3,
        growth_rate=parameters['r'].value,
        carrying_capacity=parameters['K'].value,
    )
    summary = metrics.summarize(t_h, concentration, tumor_volume)
    summary['cmax_mg_L'] = float(pk_trajectory.cmax())
    summary['auc_mg_h_L'] = float(pk_trajectory.auc())
    provenance = {
        name: parameter.source
        for name, parameter in parameters.items()
    }
    return SimulationResult(
        t_h=t_h,
        concentration=concentration,
        tumor_volume=tumor_volume,
        tumor_untreated=untreated,
        metrics=summary,
        provenance=provenance,
    )


def _validate_patient(patient):
    '''Use Patient.validate, with a temporary fallback for the skeleton.'''
    try:
        patient.validate()
        return
    except NotImplementedError:
        # shortcut: remove when B's Patient.validate implementation lands.
        problems = []
        if not 20.0 <= patient.weight_kg <= 300.0:
            problems.append('weight must be between 20 and 300 kg')
        if not 100.0 <= patient.height_cm <= 250.0:
            problems.append('height must be between 100 and 250 cm')
        if patient.tumor_volume_cm3 <= 0:
            problems.append('tumor volume must be positive')
        if problems:
            raise PatientValidationError('; '.join(problems))


def _effective_parameters(case):
    '''Resolve canonical parameters, applying pair-specific overrides.'''
    parameters = {
        'CL': case.drug.clearance,
        'Vd': case.drug.volume_dist,
        'r': case.tumor.growth_rate,
        'K': case.tumor.carrying_capacity,
        'Emax': case.drug.emax,
        'EC50': case.drug.ec50,
    }
    unknown = set(case.overrides) - set(parameters)
    if unknown:
        names = ', '.join(sorted(unknown))
        raise ValueError(f'unknown parameter override(s): {names}')
    parameters.update(case.overrides)
    for name, parameter in parameters.items():
        if not hasattr(parameter, 'value') or not hasattr(parameter, 'source'):
            raise ValueError(
                f'override {name} must be a Parameter with provenance')
    return parameters


def _simulate_tumor(initial_volume, t_h, conc_fn, breakpoints,
                    growth_rate, carrying_capacity, emax, ec50):
    '''Integrate the treated tumor model in log space.'''
    log_volume = np.empty_like(t_h)
    state = np.array([np.log(initial_volume)])

    for index, (left, right) in enumerate(
            zip(breakpoints[:-1], breakpoints[1:])):
        solution = solve_ivp(
            lambda t, y: tumor.rhs_log(
                t, y, conc_fn, growth_rate, carrying_capacity,
                emax, ec50),
            (left, right), state, dense_output=True,
            rtol=1e-8, atol=1e-10,
        )
        if not solution.success:
            raise RuntimeError(
                f'tumor integration failed on [{left}, {right}]: '
                f'{solution.message}')
        if index == len(breakpoints) - 2:
            mask = (t_h >= left) & (t_h <= right)
        else:
            mask = (t_h >= left) & (t_h < right)
        if np.any(mask):
            log_volume[mask] = solution.sol(t_h[mask])[0]
        state = solution.y[:, -1]

    minimum_log = np.log(np.finfo(float).tiny)
    return np.exp(np.maximum(log_volume, minimum_log))
