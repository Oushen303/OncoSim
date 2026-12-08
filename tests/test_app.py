'''
Tests for app.py. Streamlit's AppTest runs the app without a browser,
so a test can change inputs and click buttons.
'''

import os

from streamlit.testing.v1 import AppTest

APP = os.path.join(os.path.dirname(__file__), '..', 'app.py')


def find(widgets, label):
    '''The widget with the given label.'''
    for widget in widgets:
        if widget.label == label:
            return widget


def test_app_runs():
    app = AppTest.from_file(APP, default_timeout=60).run()
    assert not app.exception
    assert len(app.metric) == 4
    assert find(app.number_input, 'Dose per cycle (mg/m²)').value == 175.0
    assert len(app.error) == 0
    # no sidebar: every input is on the page itself
    assert len(app.sidebar.number_input) == 0
    assert len(app.header) == 4


def test_sweep_is_kept_until_inputs_change():
    app = AppTest.from_file(APP, default_timeout=60).run()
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
    app = AppTest.from_file(APP, default_timeout=60).run()
    app.radio[0].set_value('lb / in').run()
    assert not app.exception
    assert find(app.number_input, 'Weight (lb)').value == 154.0
    text = ' '.join(m.value for m in app.markdown)
    assert 'Body surface area: 1.81' in text
