# OncoSim Data Sources and Derivations

## Scope

This data release records exactly **30 FDA-supported tumor-drug pairings**
across 13 tumor configurations and 12 drug configurations. Fifteen cases are
single-drug representations; fifteen are explicitly named `component` cases
that omit one or more agents from an FDA-labeled multidrug regimen. The full
case-by-case table is in `docs/DATA_CATALOG_30.md`.

The drug and tumor YAML files are directly loadable by the current
`oncosim.config` API. `data/cases/fda_supported_cases.yaml` records pairing and
schedule information, but the current repository does not yet include a YAML
case loader. It is therefore a source-of-truth manifest for later UI/config
integration, not an automatically executed treatment plan.

## Evidence policy

- `human`: measured in an FDA label or human imaging study. Arithmetic unit or
  reference-BSA conversions remain human-derived and are shown explicitly.
- `preclinical`: measured in animals or in vitro using a compatible model.
- `assumed`: an illustrative value, or a value that cannot be transferred into
  the current equation without a model-structure assumption.

Because each drug contains assumed Emax/EC50 values and every tumor contains an
assumed logistic carrying capacity, simulations must be labeled **assumed** at
the scenario level. They are educational comparisons, not patient-specific
predictions.

## Reference-patient convention

The engine expects absolute `L/h` and `L`, whereas several FDA labels report
BSA-normalized values. Until the patient layer performs covariate scaling, this
release uses a transparent reference BSA of 1.73 m2.

### Albumin-bound paclitaxel

- FDA mean clearance range: 13-30 L/h/m2.
- Catalog value: midpoint 21.5 L/h/m2 x 1.73 m2 = **37.195 L/h**.
- FDA total volume of distribution: **1741 L**.
- FDA metastatic-breast-cancer schedule: **260 mg/m2 over 30 minutes every
  3 weeks**.
- Source: [FDA ABRAXANE label (2020)](https://www.accessdata.fda.gov/drugsatfda_docs/label/2020/021660s047lbl.pdf), sections 2.2 and 12.3.

The label describes extensive distribution and does not validate OncoSim's
one-compartment approximation.

### Gemcitabine

- FDA typical clearance at age 45: 75.7 L/h/m2 in men and 57.0 L/h/m2 in
  women.
- Reference value: `(75.7 + 57.0)/2 x 1.73` = **114.7855 L/h**.
- FDA Vd for short infusions: `50 L/m2 x 1.73` = **86.5 L**.
- FDA pancreatic-cancer schedule: **1000 mg/m2 over 30 minutes weekly for the
  first 7 weeks, then one week rest; subsequently Days 1, 8, and 15 of each
  28-day cycle**.
- Source: [FDA Gemcitabine Injection label (2024)](https://www.accessdata.fda.gov/drugsatfda_docs/label/2024/200795s018lbl.pdf), sections 2.4 and 12.3.

The age-45 sex-average is a declared reference profile, not an FDA-recommended
single parameter for all patients.

### Docetaxel

- FDA mean clearance: `18 L/h/m2 x 1.73` = **31.14 L/h**.
- FDA mean steady-state volume of distribution: **113 L**.
- FDA NSCLC monotherapy schedule after platinum failure: **75 mg/m2 over 1
  hour every 3 weeks**.
- Source: [FDA Docetaxel Injection label (2024)](https://www.accessdata.fda.gov/drugsatfda_docs/label/2024/203551s012lbl.pdf), sections 2.2 and 12.3.

The label describes three-compartment disposition, so these are effective
inputs for the project's simpler one-compartment model.

### Pemetrexed

- FDA systemic clearance with normal renal function: `91.8 mL/min` =
  **5.508 L/h**.
- FDA steady-state volume of distribution: **16.1 L**.
- FDA recurrent non-squamous NSCLC single-agent schedule: **500 mg/m2 over 10
  minutes every 21 days** for patients with creatinine clearance at least
  45 mL/min.
- Source: [FDA Pemetrexed for Injection label (2024)](https://www.accessdata.fda.gov/drugsatfda_docs/label/2024/210661s000lbl.pdf), sections 1.1, 2.1, and 12.3.

Pemetrexed clearance is renal-function dependent. The reference PK value is
not appropriate for impaired renal function without covariate adjustment.

### Doxorubicin

- FDA plasma-clearance range: 324-809 mL/min/m2.
- Catalog value: midpoint `566.5 mL/min/m2` = `33.99 L/h/m2`; multiplied by
  1.73 m2 = **58.8027 L/h**.
- FDA steady-state Vd range: 809-1214 L/m2. Its midpoint multiplied by 1.73 m2
  gives **1749.895 L**.
- FDA metastatic-breast-cancer single-agent range: **60-75 mg/m2 every 21
  days**. The catalog uses the lower labeled dose, 60 mg/m2.
- Source: [FDA Doxorubicin Hydrochloride label (2024)](https://www.accessdata.fda.gov/drugsatfda_docs/label/2024/050629Orig1s033Correctedlbl.pdf), sections 1.2, 2.2, and 12.3.

The label describes multiphasic disposition and does not specify an infusion
duration for the IV dose. The catalog's 5-minute infusion is solely a numerical
bolus approximation required by the current dosing engine.

## Tumor growth-rate derivations

For an early approximately exponential phase, a volume-doubling time `TVDT`
is converted to the logistic model's low-volume growth rate by

```text
r = ln(2) / (TVDT_days x 24 h/day)
```

| Tumor | Human source | TVDT used | Derived r (1/h) |
|---|---|---:|---:|
| Invasive breast cancer | 66 untreated patients, serial ultrasound | median 141 d | 0.0002048307 |
| Pancreatic ductal adenocarcinoma | 100 untreated patients, serial CT | mean 132.3 d | 0.0002183003 |
| NSCLC | 46 patients, serial CT | median 191 d | 0.0001512101 |

Primary sources:

1. Ryu EB et al. Tumour volume doubling time of molecular breast cancer
   subtypes assessed by serial breast ultrasound. *Eur Radiol.* 2014.
   [PMID 24895040](https://pubmed.ncbi.nlm.nih.gov/24895040/).
2. Ahn SJ et al. Time to Progression of Pancreatic Cancer: Evaluation with
   Multi-Detector Computed Tomography. *J Gastrointest Cancer.* 2017.
   [PMID 27699624](https://pubmed.ncbi.nlm.nih.gov/27699624/).
3. Mackintosh JA et al. A retrospective study of volume doubling time in
   surgically resected non-small cell lung cancer. *Respirology.* 2014.
   [PMID 24797504](https://pubmed.ncbi.nlm.nih.gov/24797504/).

These studies report wide between-patient ranges. The derived rates are
population examples and should be exposed to sensitivity analysis.

## Parameters that remain assumptions

### Logistic carrying capacity K

The cited imaging studies estimate tumor growth or doubling time, not a
logistic asymptote. `K` therefore remains an explicit demonstration assumption:

- breast cancer: 1000 cm3;
- pancreatic adenocarcinoma: 1500 cm3;
- NSCLC: 1000 cm3.

### Emax and EC50

FDA prescribing information provides clinical PK and dosing, but not the two
parameters required by OncoSim's direct tumor-kill Emax equation. Published
preclinical models often use delayed, transit-compartment, cell-cycle, or
intracellular-metabolite effects that cannot be copied into this equation
without changing their meaning. The included Emax/EC50 values are therefore
marked `assumed`, restricted in the notes to one illustrative pairing, and
intended for sensitivity analysis.

## Model-use limitations

1. No file in this catalog is a treatment recommendation.
2. One-compartment PK is a deliberate educational simplification for drugs
   whose FDA labels describe more complex disposition.
3. A clinical regimen may include companion drugs, toxicity-driven holds, dose
   reductions, laboratory monitoring, and contraindications that the current
   simulator does not model.
4. The gemcitabine schedule changes after the initial eight-week phase; a
   single fixed repeated interval cannot encode the complete FDA schedule.
5. Component-only cases omit their FDA-labeled companion drugs and therefore
   must not be presented as simulations of the complete clinical regimen.
6. Results must display evidence level and source notes alongside outputs.
