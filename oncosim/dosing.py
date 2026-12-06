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
        if self.duration_h <= 0:
            raise ValueError('infusion duration must be positive')
        if self.dose_mg < 0:
            raise ValueError('dose must be non-negative')
        return self.dose_mg / self.duration_h

    def stop_h(self):
        '''
        The time at which this infusion ends.

        **Returns**

            stop: *float*
                start_h + duration_h, in hours.
        '''
        if self.start_h < 0:
            raise ValueError('infusion start time must be non-negative')
        if self.duration_h <= 0:
            raise ValueError('infusion duration must be positive')
        return self.start_h + self.duration_h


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
        if dose_mg < 0:
            raise ValueError('dose must be non-negative')
        if infusion_h <= 0:
            raise ValueError('infusion duration must be positive')
        if interval_h <= 0:
            raise ValueError('dosing interval must be positive')
        if not isinstance(n_cycles, int) or n_cycles < 0:
            raise ValueError('n_cycles must be a non-negative integer')
        if start_h < 0:
            raise ValueError('start time must be non-negative')
        if n_cycles > 1 and infusion_h > interval_h:
            raise ValueError('repeated infusions cannot overlap')

        events = tuple(
            InfusionEvent(
                start_h=start_h + cycle * interval_h,
                duration_h=infusion_h,
                dose_mg=dose_mg,
            )
            for cycle in range(n_cycles)
        )
        return cls(events=events)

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
        return sum(
            event.rate_mg_per_h()
            for event in self.events
            if event.start_h <= t < event.stop_h()
        )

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
        if t_end_h <= 0:
            raise ValueError('simulation end time must be positive')

        times = {0.0, float(t_end_h)}
        for event in self.events:
            stop_h = event.stop_h()
            if 0.0 <= event.start_h <= t_end_h:
                times.add(float(event.start_h))
            if 0.0 <= stop_h <= t_end_h:
                times.add(float(stop_h))
        return sorted(times)

    def total_dose_mg(self):
        '''
        Total drug delivered by the whole schedule.

        This is the analytic value that the numerically integrated
        input is checked against in the test suite.

        **Returns**

            total: *float*
                Sum of every event's dose, mg.
        '''
        return sum(event.dose_mg for event in self.events)
