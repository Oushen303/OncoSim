# OncoSim 30-Case Data Catalog

## What “implemented” means

All PK inputs, tumor-growth inputs, schedules, evidence labels, and source URLs
are stored in local YAML files. Simulation does not search the internet. Drug
and tumor YAML files load through `oncosim.config`; the case manifest remains a
local integration source until the UI/config layer adds a case loader.

`Complete` below means the selected drug is represented as the principal
single drug in the FDA-labeled schedule. It does not mean that toxicity,
supportive medication, laboratory monitoring, or all clinical context is
modeled. `Component` means the FDA label specifies a multidrug regimen and the
current case simulates only the named drug.

| # | Tumor | Drug | Representation |
|---:|---|---|---|
| 1 | Metastatic breast cancer | Albumin-bound paclitaxel | Complete |
| 2 | Pancreatic adenocarcinoma | Gemcitabine | Complete |
| 3 | NSCLC after platinum failure | Docetaxel | Complete |
| 4 | Metastatic breast cancer | Docetaxel | Complete |
| 5 | Metastatic breast cancer | Doxorubicin | Complete; bolus approximation |
| 6 | Metastatic breast cancer | Gemcitabine | Component; paclitaxel omitted |
| 7 | Recurrent non-squamous NSCLC | Pemetrexed | Complete |
| 8 | NSCLC | Albumin-bound paclitaxel | Component; carboplatin omitted |
| 9 | NSCLC | Gemcitabine | Component; cisplatin omitted |
| 10 | Pancreatic adenocarcinoma | Albumin-bound paclitaxel | Component; gemcitabine omitted |
| 11 | Recurrent ovarian carcinoma | Carboplatin | Complete fixed-dose alternative |
| 12 | Ovarian cancer | Gemcitabine | Component; carboplatin omitted |
| 13 | Metastatic ovarian carcinoma | Doxorubicin | Complete; general labeled dose |
| 14 | Metastatic ovarian cancer | Topotecan | Complete |
| 15 | Advanced ovarian cancer | Cisplatin | Complete dose-range example |
| 16 | Metastatic colorectal cancer | Irinotecan | Complete; SN-38 omitted |
| 17 | Colorectal cancer | Oxaliplatin | Component; fluorouracil/leucovorin omitted |
| 18 | Colorectal cancer | Fluorouracil | Component; bolus/leucovorin omitted |
| 19 | Advanced gastric adenocarcinoma | Docetaxel | Component; cisplatin/fluorouracil omitted |
| 20 | Metastatic gastric carcinoma | Doxorubicin | Complete; general labeled dose |
| 21 | Gastric adenocarcinoma | Fluorouracil | Component; platinum agent omitted |
| 22 | Metastatic castration-resistant prostate cancer | Docetaxel | Component; prednisone omitted |
| 23 | Locally advanced HNSCC | Docetaxel | Component; cisplatin/fluorouracil omitted |
| 24 | Malignant pleural mesothelioma | Pemetrexed | Component; cisplatin omitted |
| 25 | Platinum-sensitive SCLC | Topotecan | Complete |
| 26 | SCLC | Etoposide | Component; cisplatin omitted |
| 27 | Recurrent/persistent cervical cancer | Topotecan | Component; cisplatin omitted |
| 28 | Refractory testicular tumor | Etoposide | Component; companion drugs omitted |
| 29 | Advanced testicular cancer | Cisplatin | Schedule represented; multidrug clinical context simplified |
| 30 | Advanced bladder cancer | Cisplatin | Complete dose-range example |

## Additional FDA/regulatory PK sources

| Drug | Local effective CL | Local effective Vd | Main source |
|---|---:|---:|---|
| Carboplatin | 4.4 L/h | 16 L | FDA KYXATA label |
| Irinotecan | 23.009 L/h | 190.3 L | DailyMed CAMPTOSAR human PK table; BSA converted |
| Oxaliplatin | 13.5 L/h | 440 L | FDA oxaliplatin label; ultrafilterable platinum |
| Fluorouracil | 89.095 L/h | 31.14 L | Human PK study in 115 colorectal-cancer patients |
| Topotecan | 60 L/h | 130 L | EMA regulatory assessment |
| Etoposide | 2.6988 L/h | 20.76 L | FDA etoposide label; range midpoints and BSA converted |
| Cisplatin | 26.815 L/h | 19.895 L | FDA cisplatin label; range midpoints and BSA converted |

These effective values do not convert multiexponential, nonlinear,
metabolite-mediated, renal-function-dependent, or protein-binding PK into a
validated one-compartment model. Each drug YAML states the relevant limitation.

## Additional human tumor-growth anchors

| Tumor | TVDT/growth anchor | Evidence treatment |
|---|---:|---|
| High-grade serous ovarian cancer | 2.2 months | Human serial CT |
| Colorectal adenocarcinoma | 211 days | Human untreated serial CT |
| Gastric adenocarcinoma | 6.2 months for T4 | Human untreated follow-up |
| Prostate cancer | More than 24 months in 79% | Assumed 24-month reference, PSA-based |
| HNSCC | 43 days | Human serial CT |
| Pleural mesothelioma | 0.5-3 months | Human nodule range; midpoint used |
| SCLC | 61 days | Human pretreatment serial CT |
| Cervical cancer | 302 days | Human PET metabolic volume, small pilot |
| Testicular germ-cell tumor | 90 days | Human malignant incidentaloma cohort |
| Bladder cancer | 93 and 108 days in two progressing tumors | Assumed mean anchor; observations during treatment |

Every logistic carrying capacity remains `assumed`. Prostate and bladder growth
rates are also `assumed` because the available observations do not provide an
appropriate untreated anatomic-volume central estimate.

## Safety and interpretation

- These are educational model inputs, not treatment recommendations.
- Every Emax and EC50 remains assumed because the current direct-effect equation
  is not compatible with most published clinical or mechanistic PD models.
- A component case must never be described as the complete clinical regimen.
- Renal function, hepatic function, metabolites, cumulative toxicity, treatment
  holds, premedication, and supportive care are outside the current engine.
