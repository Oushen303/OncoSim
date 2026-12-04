'''
A stand-in SimulationResult for developing the interface.

Why this exists
---------------
The interface and the engine are written in parallel. Until the engine
lands, plotting.py and app.py have nothing to draw, which would leave
the interface blocked for days. This script fabricates a result with
the right shape and roughly the right behaviour, so every figure and
every page element can be written and looked at now.

What this is NOT
----------------
This is not a second implementation of the model, and nothing in the
oncosim package may import it. The curves here are a closed-form
sketch, not the engine's output: the real engine integrates the ODEs
numerically, splits the integration at every dosing boundary, and
solves the tumor equation in log space. Numbers from this script must
never appear in the report, the presentation, or any figure shown to
anyone.

Delete this file once oncosim.simulate.simulate is implemented and the
interface runs against the real engine.

Usage
-----
    python3 scripts/fake_result.py

Writes one HTML file per figure into a directory, by default
build/figures, so the figures can be opened in a browser.
'''

import os
import sys

import numpy as np

# This script lives outside the package, so make the project root
# importable when it is run directly from anywhere.
sys.path.insert(
    0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from oncosim.simulate import SimulationResult  # noqa: E402


class FakeInfusion:
    '''
    Stands in for oncosim.dosing.InfusionEvent.

    Only the parts the figures touch are provided: the start time, the
    duration, and stop_h(). The real InfusionEvent is a frozen
    dataclass with the same names, so a figure written against this
    works unchanged against the engine.

    Values:

        * start_h (float): infusion start time, h
        * duration_h (float): infusion duration, h
        * dose_mg (float): total drug delivered, mg
    '''

    def __init__(self, start_h, duration_h, dose_mg):
        '''
        **Parameters**

            start_h: *float*
            duration_h: *float*
            dose_mg: *float*
        '''
        self.start_h = start_h
        self.duration_h = duration_h
        self.dose_mg = dose_mg

    def rate_mg_per_h(self):
        '''
        The constant infusion rate.

        **Returns**

            rate: *float*
                mg/h.
        '''
        return self.dose_mg / self.duration_h

    def stop_h(self):
        '''
        The time the infusion ends.

        **Returns**

            stop: *float*
                h.
        '''
        return self.start_h + self.duration_h


class FakeSchedule:
    '''
    Stands in for oncosim.dosing.DosingSchedule.

    Values:

        * events (tuple, FakeInfusion): the infusions
    '''

    def __init__(self, events):
        '''
        **Parameters**

            events: *iterable, FakeInfusion*
        '''
        self.events = tuple(events)

    def total_dose_mg(self):
        '''
        The total drug delivered by the whole schedule.

        **Returns**

            total: *float*
                mg.
        '''
        return sum(event.dose_mg for event in self.events)


def fake_schedule(dose_mg=300.0, infusion_h=3.0, interval_h=504.0,
                  n_cycles=4):
    '''
    A repeated-infusion schedule, by default four 3 h infusions three
    weeks apart.

    **Parameters**

        dose_mg: *float, optional*
            Dose per cycle, mg.
        infusion_h: *float, optional*
            Infusion duration, h.
        interval_h: *float, optional*
            Time between the start of one cycle and the next, h.
        n_cycles: *int, optional*
            Number of cycles.

    **Returns**

        schedule: *FakeSchedule*
    '''
    return FakeSchedule([
        FakeInfusion(start_h=cycle * interval_h,
                     duration_h=infusion_h,
                     dose_mg=dose_mg)
        for cycle in range(n_cycles)
    ])


def _infusion_concentration(t_h, event, clearance, volume_dist):
    '''
    Closed-form concentration from one finite infusion.

    For an infusion of constant rate R starting at t0 and lasting T,
    with elimination rate constant k = CL / Vd:

        during:  C = R / (Vd k) * (1 - exp(-k (t - t0)))
        after:   C = C(t0 + T) * exp(-k (t - t0 - T))

    **Parameters**

        t_h: *numpy.ndarray*
            Time grid, h.
        event: *FakeInfusion*
            The infusion to evaluate.
        clearance: *float*
            CL, L/h.
        volume_dist: *float*
            Vd, L.

    **Returns**

        conc: *numpy.ndarray*
            Contribution of this infusion, mg/L.
    '''
    k = clearance / volume_dist
    plateau = event.rate_mg_per_h() / (volume_dist * k)

    since_start = t_h - event.start_h
    delivered_for = np.clip(since_start, 0.0, event.duration_h)
    during = plateau * (1.0 - np.exp(-k * delivered_for))

    elapsed_since_stop = np.clip(
        since_start - event.duration_h, 0.0, None)
    after = np.exp(-k * elapsed_since_stop)

    return np.where(since_start < 0.0, 0.0, during * after)


def _logistic(t_h, v0, growth_rate, carrying_capacity):
    '''
    Closed-form logistic growth.

        V(t) = K V0 exp(r t) / (K + V0 (exp(r t) - 1))

    **Parameters**

        t_h: *numpy.ndarray*
            Time grid, h.
        v0: *float*
            Initial volume, cm^3.
        growth_rate: *float*
            r, 1/h.
        carrying_capacity: *float*
            K, cm^3.

    **Returns**

        volume: *numpy.ndarray*
            Volume at each time, cm^3.
    '''
    grown = np.exp(growth_rate * t_h)
    return (carrying_capacity * v0 * grown
            / (carrying_capacity + v0 * (grown - 1.0)))


def fake_result(schedule=None, t_end_h=2016.0, n_points=2000,
                clearance=21.7, volume_dist=182.0,
                v0_cm3=10.0, growth_rate=0.0012,
                carrying_capacity=500.0, response=0.45):
    '''
    Build a SimulationResult that looks like the engine's output.

    The concentration curve is the superposition of the closed-form
    solutions for each infusion, so it has the sawtooth shape of a
    real multi-cycle regimen. The tumor curves are logistic, with
    treatment represented crudely as a reduced net growth rate rather
    than a concentration-driven effect.

    **Parameters**

        schedule: *FakeSchedule, optional*
            The dosing schedule. Defaults to fake_schedule().
        t_end_h: *float, optional*
            End of the simulation, h. Defaults to 12 weeks.
        n_points: *int, optional*
            Points on the output grid.
        clearance: *float, optional*
            CL, L/h.
        volume_dist: *float, optional*
            Vd, L.
        v0_cm3: *float, optional*
            Initial tumor volume, cm^3.
        growth_rate: *float, optional*
            Untreated r, 1/h.
        carrying_capacity: *float, optional*
            K, cm^3.
        response: *float, optional*
            Fraction by which treatment reduces the net growth rate.
            A value above 1 makes the tumor shrink.

    **Returns**

        result: *SimulationResult*
    '''
    if schedule is None:
        schedule = fake_schedule()

    t_h = np.linspace(0.0, t_end_h, n_points)

    conc = np.zeros_like(t_h)
    for event in schedule.events:
        conc += _infusion_concentration(t_h, event, clearance,
                                        volume_dist)

    untreated = _logistic(t_h, v0_cm3, growth_rate, carrying_capacity)
    treated = _logistic(t_h, v0_cm3, growth_rate * (1.0 - response),
                        carrying_capacity)

    # Mirrors metrics.summarize, so the interface reads the same keys
    # it will read from the engine.
    metrics = {
        'cmax_mg_L': float(conc.max()),
        'auc_mg_h_L': float(np.trapezoid(conc, t_h)),
        'final_volume_cm3': float(treated[-1]),
        'change_percent': float(100.0 * (treated[-1] - v0_cm3)
                                / v0_cm3),
    }

    provenance = {
        'CL': 'fake_result.py stand-in, not a real source',
        'Vd': 'fake_result.py stand-in, not a real source',
        'Emax': 'fake_result.py stand-in, not a real source',
        'EC50': 'fake_result.py stand-in, not a real source',
        'r': 'fake_result.py stand-in, not a real source',
        'K': 'fake_result.py stand-in, not a real source',
    }

    return SimulationResult(
        t_h=t_h,
        concentration=conc,
        tumor_volume=treated,
        tumor_untreated=untreated,
        metrics=metrics,
        provenance=provenance,
    )


def fake_tornado():
    '''
    A stand-in for the output of sensitivity.tornado.

    **Returns**

        ranking: *pandas.DataFrame*
            Columns as named by sensitivity.TORNADO_COLUMNS.
    '''
    import pandas as pd

    from oncosim.sensitivity import TORNADO_COLUMNS

    rows = [
        ('EC50', -0.72),
        ('Emax', 0.61),
        ('r', 0.44),
        ('CL', -0.28),
        ('Vd', 0.11),
        ('K', 0.03),
    ]
    return pd.DataFrame(rows, columns=list(TORNADO_COLUMNS))


def main(out_dir=os.path.join('build', 'figures')):
    '''
    Write every figure to HTML so they can be opened in a browser.

    **Parameters**

        out_dir: *str, optional*
            Directory to write the HTML files into. Created if needed.

    **Returns**

        None
    '''
    from oncosim import plotting

    schedule = fake_schedule()
    result = fake_result(schedule)
    shrinking = fake_result(schedule, response=1.6)

    figures = {
        'concentration': plotting.concentration_figure(result,
                                                       schedule),
        'tumor': plotting.tumor_figure(result),
        'comparison': plotting.comparison_figure(
            [result, shrinking], ['300 mg q3w', '300 mg q3w, responder']),
        'sensitivity': plotting.sensitivity_figure(fake_tornado()),
    }

    os.makedirs(out_dir, exist_ok=True)
    for name, fig in figures.items():
        path = os.path.join(out_dir, '%s.html' % (name,))
        fig.write_html(path)
        print('wrote %s' % (path,))

    print('\nmetrics from the stand-in result:')
    for key, value in result.metrics.items():
        print('  %-18s %.4g' % (key, value))


if __name__ == '__main__':
    main()
