# Division of work

OncoSim was written by two people. Each file has one owner, and only
the owner edits it. If you need a change in the other person's file,
ask for it.

- **Lu Li (A)** - the engine: dosing, PK, tumor growth, the coupled
  simulation, metrics, parameter fitting, and the parameter data.
- **Ou Shen (B)** - the interface and configuration: the Streamlit app,
  loading and checking the data files, the virtual patient, plots,
  sensitivity analysis and the short summary of a run.

## Files

| Owner | Files |
|---|---|
| **Lu Li** | `oncosim/dosing.py`, `oncosim/pk.py`, `oncosim/tumor.py`, `oncosim/simulate.py`, `oncosim/metrics.py`, `oncosim/fitting.py`, `data/**`, `docs/MODEL_EQUATIONS.md`, `tests/test_dosing.py`, `tests/test_pk.py`, `tests/test_tumor.py`, `tests/test_simulate.py`, `tests/test_fitting.py` |
| **Ou Shen** | `app.py`, `.streamlit/config.toml`, `oncosim/config.py`, `oncosim/patient.py`, `oncosim/plotting.py`, `oncosim/sensitivity.py`, `oncosim/interpret.py`, `tests/test_config.py`, `tests/test_patient.py`, `tests/test_plotting.py`, `tests/test_sensitivity.py`, `tests/test_interpret.py`, `tests/test_app.py` |
| **Shared** | `README.md`, `docs/DIVISION_OF_WORK.md`, `tests/conftest.py`, `requirements.txt`, `pytest.ini`, `.flake8`, `.gitignore` |

Shared files are changed in a commit of their own, not together with
code.

## What each person did

**Lu Li**

- Dosing schedules made of IV infusions (`dosing.py`).
- One-compartment PK model. It is integrated piece by piece between
  infusion start and stop times, so a short infusion is never skipped
  (`pk.py`, `simulate.py`).
- Logistic tumor growth with an Emax drug effect, solved in log space
  so the volume stays positive (`tumor.py`, `simulate.py`).
- Cmax, AUC, final tumor volume and percent change (`metrics.py`).
- Fitting r and K to a tumor growth curve (`fitting.py`).
- The model equations document (`docs/MODEL_EQUATIONS.md`).
- The parameter values and their sources (`data/**`, since 12/8).

**Ou Shen**

- Project skeleton: module layout, interfaces and the first tests
  (12/1).
- Loading the YAML files and checking every parameter: value, unit,
  source, population and evidence (`config.py`).
- Virtual patient, body surface area (Du Bois), range checks, and
  pounds/inches to kg/cm (`patient.py`).
- Streamlit app: one page with the inputs at the top, then results,
  dose comparison and sensitivity analysis, CSV download (`app.py`).
- Plots (`plotting.py`).
- Sensitivity analysis: Latin hypercube sampling and Spearman ranking
  (`sensitivity.py`).
- A short plain-language summary of a run (`interpret.py`).

**Both:** README, presentation.

## README sections

| Who | Sections |
|---|---|
| Lu Li | The model, Two implementation notes, Tests |
| Ou Shen | Installation, Usage, Parameter provenance, Project layout, Sensitivity analysis |

## Parameter data

For each of the six parameters (CL, Vd, Emax, EC50, r, K) Lu Li gives:

- the value and its unit,
- a citation precise enough to find the number,
- the population or model system it was measured in,
- the evidence class: `human`, `preclinical` or `assumed`.

The file has to pass the checks in `config.py`, or it does not load.

Status on 12/8: all six values are still placeholders, marked
`assumed`.

## The contract

These signatures connect the two halves. Changing one needs both
people.

```python
simulate(patient, case, schedule, t_end_h, n_points=2000)
    -> SimulationResult

SimulationResult(t_h, concentration, tumor_volume, tumor_untreated,
                 metrics, provenance)
# metrics: cmax_mg_L, auc_mg_h_L, final_volume_cm3, change_percent

Patient(weight_kg, height_cm, tumor_volume_cm3)
DosingSchedule.repeated(dose_mg, infusion_h, interval_h, n_cycles)
CaseConfig(tumor, drug, overrides={})
```

`CaseConfig.overrides` is keyed by the engine symbols (`'CL'`, `'Vd'`,
`'Emax'`, `'EC50'`, `'r'`, `'K'`), because that is what `simulate`
reads. The sensitivity sweep does not write it by hand: it calls
`case.with_values(...)` with field names such as `'clearance'`, and
`case.effective(...)` reads them back.
`tests/test_config.py::test_engine_uses_every_override` checks that
both sides agree.

## Open items (12/8)

- Parameter values with sources (Lu Li). Until then the app says that
  every run is based on assumed values.
- `fitting.py` has not been run on real tumor data yet (Lu Li).
- `simulate.py` still has a fallback from before `Patient.validate`
  existed. It can be removed (Lu Li).
- Final README check and the presentation on 12/10 (both).
