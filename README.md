# OncoSim

An interactive simulator that couples a pharmacokinetic (PK) model of
drug disposition with a pharmacodynamic (PD) model of tumor growth.
Pick a cancer and a drug (30 FDA-supported pairs), enter a virtual
patient profile, adjust the dosing schedule, and watch plasma
concentration and tumor volume evolve over time.

**Final project for EN.540.635 Software Carpentry, Fall 2026.**
Authors: Ou Shen, Lu Li.

> OncoSim is a teaching and model-exploration tool. It does not give
> dosing or treatment recommendations, and it produces no survival or
> toxicity predictions. Parameters without a human-data source are
> labeled as demonstration assumptions in the interface.

## Status

Complete. The engine, the interface and the test suite are finished.
The data set has 30 tumor-drug cases built from 12 drugs and 13 tumors.
Clearance, volume of distribution and most growth rates come from drug
labels or published human studies; Emax, EC50 and the carrying capacity
are demonstration assumptions (see Parameter provenance).

## Installation

```bash
git clone https://github.com/Oushen303/OncoSim.git
cd OncoSim
python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

Requires Python 3.10 or newer.

## Usage

Launch the interface:

```bash
streamlit run app.py
```

The page starts with two lists, Cancer and Drug. The drug list only
shows drugs that have an FDA case for the chosen cancer. Choosing a pair
fills in its FDA example schedule (dose, infusion time, days between
doses, number of doses); every number can still be changed. Weight, height and
tumor size can be entered in kg/cm or lb/in. Below the inputs are the
results, a dose comparison and a sensitivity analysis.

Or drive the engine directly:

```python
from oncosim.config import load_drug, load_tumor, CaseConfig
from oncosim.dosing import DosingSchedule
from oncosim.patient import Patient
from oncosim.simulate import simulate

patient = Patient(weight_kg=70.0, height_cm=170.0,
                  tumor_volume_cm3=10.0)
case = CaseConfig(tumor=load_tumor('data/tumors/breast_cancer.yaml'),
                  drug=load_drug('data/drugs/paclitaxel.yaml'))
schedule = DosingSchedule.repeated(dose_mg=300.0, infusion_h=3.0,
                                   interval_h=504.0, n_cycles=4)

result = simulate(patient, case, schedule, t_end_h=2016.0)
result.to_csv('run.csv')
```

## The model

**Pharmacokinetics** — one compartment, intravenous infusion:

```
dA/dt = R_in(t) - CL * C(t)
C(t)  = A(t) / Vd
```

**Tumor growth and drug effect** — logistic growth with a saturating
(Emax) effect:

```
dT/dt = r * T * (1 - T / K) - E(C) * T
E(C)  = Emax * C / (EC50 + C)
```

| Symbol | Meaning | Unit |
|---|---|---|
| `A` | drug amount in the body | mg |
| `R_in` | infusion rate | mg/h |
| `CL` | clearance | L/h |
| `Vd` | apparent volume of distribution | L |
| `C` | plasma concentration | mg/L |
| `T` | tumor volume | cm³ |
| `r` | untreated growth rate | 1/h |
| `K` | carrying capacity | cm³ |
| `Emax` | maximum drug-induced loss rate | 1/h |
| `EC50` | concentration at half of Emax | mg/L |

Both are simplifications. One compartment is a teaching approximation
for drugs usually described with two or three; the growth equation is a
simplified framework in the spirit of published tumor-growth-inhibition
models, not any specific published model.

## Two implementation notes

**Infusions are integrated piecewise.** `R_in(t)` is piecewise
constant, and an adaptive solver will step straight over a short
infusion inside a long simulation — delivering no drug, with no error
raised. `DosingSchedule.breakpoints()` returns every rate change, and
`simulate_pk` integrates between consecutive breakpoints, carrying the
state forward. `tests/test_pk.py::test_short_infusion_is_not_stepped_over`
guards this.

**The tumor ODE is solved in log space.** Effective treatment moves
tumor volume across orders of magnitude; integrating `ln(T)` keeps the
volume strictly positive and the problem well conditioned.

## Parameter provenance

Every parameter carries its value, unit, source, study population and
an evidence class (`human`, `preclinical`, `assumed`). A parameter
without provenance fails to load. The summary under the plots is
based on the weakest evidence class behind the scenario, so a
simulation resting on one assumed parameter is never presented as if
it rested on human data.

Configurations: `data/drugs/*.yaml` (12 drugs), `data/tumors/*.yaml`
(13 tumors) and `data/cases/fda_supported_cases.yaml` (30 cases with
their example schedules). Sources and derivations are in
`docs/DATA_SOURCES.md` and `docs/DATA_CATALOG_30.md`.

| Parameter | Evidence class in the current data |
|---|---|
| `CL`, `Vd` | `human` for all 12 drugs (drug labels for 10, an EMA report for topotecan, a published study for fluorouracil) |
| `r` | `human` for 11 tumors, `assumed` for 2 |
| `Emax`, `EC50`, `K` | `assumed` everywhere |

Each drug has one set of Emax and EC50 values, used for every case with
that drug. Because every case contains assumed values, every run is labeled as
showing how the model behaves, not as a prediction. The model also
gives one dose at a fixed interval, so a schedule such as "Days 1, 8
and 15 of a 28-day cycle" is approximated; the interface prints the
real schedule under the two lists.

## Project layout

```
oncosim/
  patient.py      virtual patient profile, BSA, validation
  config.py       parameters with provenance; YAML loading
  dosing.py       infusion events and schedules
  pk.py           one-compartment PK model
  tumor.py        logistic growth and Emax drug effect
  simulate.py     coupled simulation, SimulationResult
  metrics.py      Cmax, AUC, tumor response
  fitting.py      parameter estimation from observed curves
  sensitivity.py  Latin-hypercube sensitivity analysis
  plotting.py     Plotly figures
  interpret.py    short plain-language summary of a run
app.py            Streamlit interface (view only, no model logic)
data/             drug and tumor parameters, 30-case list (data/cases)
docs/             division of work, model equations, data sources
tests/            pytest suite
```

`app.py` holds no model logic. Everything testable lives in the
package.

## Tests

```bash
pytest
flake8
```

The suite is built around invariants rather than golden numbers:

- the integrator matches the closed-form one-compartment solution
- a short infusion is not stepped over by the solver
- the numerically delivered dose equals the analytic total dose
- zero dose reproduces the untreated logistic curve
- zero drug sensitivity produces no treatment effect
- tumor volume stays strictly positive
- `E(EC50) = Emax / 2`, and `E(C) → Emax` as `C` grows

## Sensitivity analysis

The five parameters are changed together with Latin hypercube
sampling, not one at a time. The spread is a **scenario range**, not a
confidence interval: it only shows what the chosen ranges (50% to 150%
of each value) do, and it is not estimated from data.

## Division of work

| | |
|---|---|
| Lu Li | PK/PD equations, dosing module, numerical simulation, parameter fitting, parameter data and the 30-case catalog, model validation |
| Ou Shen | Streamlit interface and case selection, configuration and provenance checks, patient profile, visualization, sensitivity analysis, export |
| Both | README, presentation |

## References

- Du Bois D, Du Bois EF. A formula to estimate the approximate surface
  area. *Arch Intern Med.* 1916;17:863–871.
- Gabrielsson J, Weiner D. *Pharmacokinetic and Pharmacodynamic Data
  Analysis: Concepts and Applications.* 5th ed. Stockholm:
  Apotekarsocieteten; 2016. Textbook reference for the PK/PD
  equations used in the engine (the equations were taught in a JHU
  course).
- Simeoni M, et al. Predictive pharmacokinetic-pharmacodynamic modeling
  of tumor growth kinetics in xenograft models. *Cancer Res.*
  2004;64(3):1094-1101. Background for tumor growth inhibition models;
  no parameter values are taken from it.
- National Cancer Institute drug information pages, for treatment
  context: https://www.cancer.gov/about-cancer/treatment/drugs

Each value in `data/` names its own source (a drug label, an EMA
report, a published study, or "demonstration assumption"); see
`docs/DATA_SOURCES.md`.
