'''
Dosing schedules and infusion events.

A schedule is a list of finite-duration intravenous infusions. The
infusion rate is a piecewise-constant function of time, which matters
for the solver: see oncosim.simulate for why the integration has to be
broken at every event boundary.
'''

from dataclasses import dataclass


@dataclass(frozen=True)
class InfusionEvent:
    '''
    A single intravenous infusion.

    Values:

        * start_h (float): infusion start time, h
        * duration_h (float): infusion duration, h
        * dose_mg (float): total drug delivered over the infusion, mg

    Functions:

        * rate_mg_per_h(), the constant delivery rate
        * stop_h(), the time the infusion ends
    '''

    start_h: float
    duration_h: float
    dose_mg: float

    def rate_mg_per_h(self):
        '''
        The constant infusion rate for this event.

        **Returns**

            rate: *float*
                dose_mg / duration_h, in mg/h.
        '''
        # TODO: implement; a zero or negative duration is an error.
        raise NotImplementedError(
            'rate_mg_per_h() still needs to be written.')

    def stop_h(self):
        '''
        The time at which this infusion ends.

        **Returns**

            stop: *float*
                start_h + duration_h, in hours.
        '''
        # TODO: implement.
        raise NotImplementedError('stop_h() still needs to be written.')


@dataclass(frozen=True)
class DosingSchedule:
    '''
    An ordered set of infusion events.

    Values:

        * events (list, InfusionEvent)

    Functions:

        * rate_at(t), the total infusion rate at time t
        * breakpoints(), the times the integration must be split at
        * total_dose_mg(), the sum of all doses
    '''

    events: tuple

    @classmethod
    def repeated(cls, dose_mg, infusion_h, interval_h, n_cycles,
                 start_h=0.0):
        '''
        Build a schedule of identical, evenly spaced infusions.

        **Parameters**

            dose_mg: *float*
                Dose delivered per cycle, mg.
            infusion_h: *float*
                Duration of each infusion, h.
            interval_h: *float*
                Time between the start of one cycle and the next, h.
            n_cycles: *int*
                Number of cycles.
            start_h: *float, optional*
                Time of the first infusion, h.

        **Returns**

            schedule: *DosingSchedule*

        **Raises**

            ValueError
                If infusion_h exceeds interval_h, which would make two
                infusions overlap.
        '''
        # TODO: build n_cycles InfusionEvents and return a schedule.
        raise NotImplementedError('repeated() still needs to be written.')

    def rate_at(self, t):
        '''
        Total infusion rate at a given time.

        **Parameters**

            t: *float*
                Time, h.

        **Returns**

            rate: *float*
                Sum of the rates of all events active at t, in mg/h.
                Zero when no infusion is running.

        Note: an event is active on the half-open interval
        [start_h, stop_h). Using a half-open interval keeps the total
        delivered dose exact when two events touch end to end.
        '''
        # TODO: implement.
        raise NotImplementedError('rate_at() still needs to be written.')

    def breakpoints(self, t_end_h):
        '''
        Every time the infusion rate changes, plus the interval ends.

        The ODE solver integrates between consecutive breakpoints so
        that it can never step over a short infusion.

        **Parameters**

            t_end_h: *float*
                End of the simulation, h.

        **Returns**

            times: *list, float*
                Sorted, de-duplicated times starting at 0.0 and ending
                at t_end_h, with every event start and stop in between.
                Times beyond t_end_h are dropped.
        '''
        # TODO: implement.
        raise NotImplementedError('breakpoints() still needs to be written.')

    def total_dose_mg(self):
        '''
        Total drug delivered by the whole schedule.

        This is the analytic value that the numerically integrated
        input is checked against in the test suite.

        **Returns**

            total: *float*
                Sum of every event's dose, mg.
        '''
        # TODO: implement.
        raise NotImplementedError(
            'total_dose_mg() still needs to be written.')
