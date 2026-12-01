# Division of work

Two people, nine days. The rule that makes this work: **each file has
exactly one owner.** Nobody edits a file they do not own. If you need a
change in the other person's file, ask for it — do not reach in.

Person A — engine. Person B — interface and configuration.

## File ownership

| Owner | Files |
|---|---|
| **A** | `oncosim/dosing.py`, `oncosim/pk.py`, `oncosim/tumor.py`, `oncosim/simulate.py`, `oncosim/metrics.py`, `oncosim/fitting.py`, `tests/test_dosing.py`, `tests/test_pk.py`, `tests/test_tumor.py`, `tests/test_simulate.py` |
| **B** | `app.py`, `oncosim/config.py`, `oncosim/units.py`, `oncosim/patient.py`, `oncosim/plotting.py`, `oncosim/sensitivity.py`, `data/**`, `tests/test_patient.py`, `tests/test_config.py`, `tests/test_plotting.py` |
| **Shared** | `README.md`, `tests/conftest.py`, `requirements.txt` — edit only in a commit of its own, never alongside code changes |

`oncosim/sensitivity.py` calls A's `simulate`, but only through the
public signature, so B can own it.

## The contract

These signatures are frozen. Neither person changes them alone; a
change needs both people to agree, and the commit that makes it says
so in its message.

```python
simulate(patient, case, schedule, t_end_h, n_points=2000)
    -> SimulationResult

SimulationResult(
    t_h,              # numpy.ndarray, hours
    concentration,    # numpy.ndarray, mg/L
    tumor_volume,     # numpy.ndarray, cm^3
    tumor_untreated,  # numpy.ndarray, cm^3
    metrics,          # dict: cmax_mg_L, auc_mg_h_L,
                      #       final_volume_cm3, change_percent
    provenance,       # dict: parameter name -> source string
)

Patient(weight_kg, height_cm, tumor_volume_cm3)
DosingSchedule.repeated(dose_mg, infusion_h, interval_h, n_cycles)
CaseConfig(tumor, drug, overrides={})
```

B does not wait for A. Build a `SimulationResult` by hand from numpy
arrays and develop the whole interface against it:

```python
import numpy as np
from oncosim.simulate import SimulationResult

t = np.linspace(0, 500, 2000)
fake = SimulationResult(
    t_h=t,
    concentration=5 * np.exp(-0.05 * t),
    tumor_volume=10 * np.exp(0.002 * t),
    tumor_untreated=10 * np.exp(0.004 * t),
    metrics={'cmax_mg_L': 5.0, 'auc_mg_h_L': 100.0,
             'final_volume_cm3': 27.2, 'change_percent': 172.0},
    provenance={'CL': 'test'},
)
```

Keep this in `scripts/fake_result.py`, outside the package, and delete
it once the engine lands.

## Schedule

| Day | A (engine) | B (interface) |
|---|---|---|
| **12/2** | `dosing.py` — all of `test_dosing.py` green | `units.py` + `patient.py` — `test_patient.py` green |
| **12/3** | `pk.py` + `simulate_pk` — analytic comparison and the short-infusion test green | `config.py` + YAML loading; real parameter files start |
| **12/4** | `tumor.py` + full `simulate` — zero-dose invariant green | `plotting.py` against the fake result; page layout in `app.py` |
| **12/5** | `metrics.py`; wire provenance through | `app.py` on the real engine; CSV export |
| **12/6** | `fitting.py`; fit growth parameters to a digitized curve | scenario comparison (two parameter sets side by side) |
| **12/7** | help with the literature search; harden error handling | `sensitivity.py` + tornado figure |
| **12/8** | finish `test_simulate.py`; every TODO test written | `test_config.py`, `test_plotting.py`; flake8 clean everywhere |
| **12/9** | model section of the README; rehearse the demo | interface section of the README; prepare slides |
| **12/10** | tag the release, submit, present | tag the release, submit, present |

Buffer: 12/7 is deliberately light. Something will run over.

## Daily rhythm

1. `git pull` before you start.
2. Commit at least twice a day, with a real message. Contribution is
   graded, and the history is the evidence.
3. `pytest` and `flake8` before every push — never push red.
4. One message at the end of the day: what landed, what is stuck.

## Branches

```bash
git switch -c engine/dosing      # A
git switch -c ui/config-loader   # B
```

Merge into `main` when the tests are green. Short branches, merged
often — a branch alive for three days will conflict.

## Who writes what in the README

A: the model section, the two implementation notes, the tests section.
B: installation, usage, the parameter provenance section, the project
layout. Both in separate commits.

## If you fall behind

Drop in this order: Sobol indices before Latin hypercube; the second
tumor-drug pairing before the first; `fitting.py` before everything
else. Protect the core: one validated engine, a working interface, a
green test suite, a clear README.
