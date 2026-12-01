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
        # TODO: implement.
        raise NotImplementedError(
            'to_dataframe() still needs to be written.')

    def to_csv(self, path):
        '''
        Write the time series to a CSV file.

        **Parameters**

            path: *str*
                Destination file path.

        **Returns**

            None
        '''
        # TODO: implement.
        raise NotImplementedError('to_csv() still needs to be written.')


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
    # TODO: implement as described above.
    raise NotImplementedError('simulate_pk() still needs to be written.')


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
    # TODO: validate the patient, run simulate_pk, interpolate the
    #       concentration, integrate the tumor ODE in log space over
    #       the same breakpoints, run the untreated case (zero dose),
    #       compute metrics, and collect provenance.
    raise NotImplementedError('simulate() still needs to be written.')
