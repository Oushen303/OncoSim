'''
Tests for app.py. Streamlit's AppTest runs the app without a browser,
so a test can change inputs and click buttons.
'''

import os

import pytest
from streamlit.testing.v1 import AppTest

from oncosim.config import load_cases

APP = os.path.join(os.path.dirname(__file__), '..', 'app.py')
CASES = load_cases(os.path.join(os.path.dirname(__file__), '..', 'data',
                                'cases', 'fda_supported_cases.yaml'))
CASE_IDS = [case['id'] for case in CASES]


def find(widgets, label):
    '''The widget with the given label.'''
    for widget in widgets:
        if widget.label == label:
            return widget


def start():
    '''Run the app once and return it.'''
    return AppTest.from_file(APP, default_timeout=60).run()


def pick_case(app, case_id):
    '''Choose the cancer and then the drug of a case.'''
    case = CASES[CASE_IDS.index(case_id)]
    find(app.selectbox, 'Cancer').select(case['tumor_file']).run()
    find(app.selectbox, 'Drug').select(case_id).run()
    return case


def test_app_runs():
    app = start()
    assert not app.exception
    assert len(app.metric) == 4
    assert len(app.error) == 0
    # the first case in the list is filled in
    plan = CASES[0]['schedule']
    assert find(app.number_input, 'Dose (mg/m²)').value == \
        plan['dose_mg_per_m2']
    assert find(app.number_input, 'Days between doses').value == \
        plan['interval_h'] / 24
    # no sidebar: every input is on the page itself
    assert len(app.sidebar.number_input) == 0
    assert len(app.header) == 4


@pytest.mark.parametrize('case_id', ['ovarian_carboplatin',
                                     'breast_doxorubicin',
                                     'colorectal_fluorouracil_component',
                                     'ovarian_topotecan'])
def test_case_fills_in_its_schedule(case_id):
    app = start()
    plan = pick_case(app, case_id)['schedule']
    assert not app.exception
    assert len(app.error) == 0
    assert len(app.metric) == 4
    assert find(app.number_input, 'Dose (mg/m²)').value == \
        plan['dose_mg_per_m2']
    assert find(app.number_input, 'Infusion time (h)').value == \
        plan['infusion_h']
    assert find(app.number_input, 'Number of doses').value == \
        plan['example_cycles']


def test_drug_list_follows_the_cancer():
    app = start()
    pick_case(app, 'testicular_cisplatin')
    drugs = find(app.selectbox, 'Drug').options
    assert drugs == ['Etoposide component', 'Cisplatin']


def test_bad_regimen_shows_an_error():
    # a 46-hour infusion every day would overlap with the next one
    app = start()
    pick_case(app, 'colorectal_fluorouracil_component')
    find(app.number_input, 'Days between doses').set_value(1).run()
    assert not app.exception
    assert len(app.error) == 1


def test_sweep_is_kept_until_inputs_change():
    app = start()
    find(app.slider, 'Samples').set_value(20).run()
    find(app.button, 'Run sweep').click().run()
    assert not app.exception
    charts = len(app.get('plotly_chart'))

    # changing the metric uses the saved sweep
    find(app.selectbox, 'Metric to explain').select('auc_mg_h_L').run()
    assert len(app.get('plotly_chart')) == charts

    # changing an input hides the old sweep
    find(app.number_input, 'Weight (kg)').set_value(80.0).run()
    assert len(app.get('plotly_chart')) == charts - 1


def test_us_units_give_the_same_dose():
    app = start()
    app.radio[0].set_value('lb / in').run()
    assert not app.exception
    assert find(app.number_input, 'Weight (lb)').value == 154.0
    text = ' '.join(m.value for m in app.markdown)
    assert 'Body surface area: 1.81' in text
