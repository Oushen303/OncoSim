'''Validation tests for every shipped OncoSim data file.'''

from pathlib import Path

import yaml

from oncosim.config import Evidence, load_drug, load_tumor


ROOT = Path(__file__).resolve().parents[1]
DRUG_DIR = ROOT / 'data' / 'drugs'
TUMOR_DIR = ROOT / 'data' / 'tumors'
CASE_FILE = ROOT / 'data' / 'cases' / 'fda_supported_cases.yaml'


def test_all_drug_files_load_with_provenance():
    paths = sorted(DRUG_DIR.glob('*.yaml'))
    assert len(paths) >= 12
    for path in paths:
        drug = load_drug(path)
        assert drug.name
        assert len(drug.parameters()) == 4
        assert all(parameter.source for parameter in drug.parameters())


def test_all_tumor_files_load_with_provenance():
    paths = sorted(TUMOR_DIR.glob('*.yaml'))
    assert len(paths) >= 13
    for path in paths:
        tumor = load_tumor(path)
        assert tumor.name
        assert tumor.growth_rate.evidence in (Evidence.HUMAN, Evidence.ASSUMED)
        assert tumor.growth_rate.source
        assert tumor.carrying_capacity.evidence is Evidence.ASSUMED


def test_case_catalog_references_existing_files_and_positive_schedules():
    catalog = yaml.safe_load(CASE_FILE.read_text())
    assert catalog['schema_version'] == 1
    assert len(catalog['cases']) == 30

    case_ids = [case['id'] for case in catalog['cases']]
    assert len(case_ids) == len(set(case_ids))

    assert len({case['drug_file'] for case in catalog['cases']}) == 12
    assert len({case['tumor_file'] for case in catalog['cases']}) == 13

    for case in catalog['cases']:
        assert case['model_scope']
        assert (ROOT / case['drug_file']).is_file()
        assert (ROOT / case['tumor_file']).is_file()
        schedule = case['schedule']
        assert schedule['dose_mg_per_m2'] > 0
        assert schedule['infusion_h'] > 0
        assert schedule['interval_h'] >= schedule['infusion_h']
        assert schedule['example_cycles'] > 0
