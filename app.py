'''
OncoSim - Streamlit app. Run with:  streamlit run app.py
'''

import os

import streamlit as st

from oncosim import interpret, plotting, sensitivity
from oncosim.config import CaseConfig, ConfigError, load_drug, load_tumor
from oncosim.dosing import DosingSchedule
from oncosim.patient import (Patient, inch_to_cm, lb_to_kg,
                             volume_from_diameter)
from oncosim.simulate import simulate

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data')
WEEK = 168.0  # hours

# Parameters changed in the sensitivity sweep (each by +/- 50%)
SWEEP_FIELDS = ['clearance', 'volume_dist', 'emax', 'ec50', 'growth_rate']


def list_configs(folder):
    '''Map display names to the YAML files in a folder.'''
    files = {}
    for name in sorted(os.listdir(folder)):
        if name.endswith('.yaml'):
            label = name[:-5].replace('_', ' ').title()
            files[label] = os.path.join(folder, name)
    return files


def input_section():
    '''Draw the input boxes in three columns and return the values.'''
    tumors = list_configs(os.path.join(DATA_DIR, 'tumors'))
    drugs = list_configs(os.path.join(DATA_DIR, 'drugs'))
    inputs = {}
    col1, col2, col3 = st.columns(3)

    col1.subheader('Scenario')
    tumor_name = col1.selectbox('Tumor type', list(tumors))
    drug_name = col1.selectbox('Drug', list(drugs))
    try:
        inputs['tumor'] = load_tumor(tumors[tumor_name])
        inputs['drug'] = load_drug(drugs[drug_name])
    except ConfigError as error:
        st.error('A data file could not be loaded: %s' % error)
        st.stop()
    inputs['weeks'] = col1.number_input('Simulate for (weeks)', 1, 52, 12)

    # The engine works in kg and cm, so lb and inches are converted here
    col2.subheader('Patient')
    units = col2.radio('Units', ['kg / cm', 'lb / in'], horizontal=True)
    if units == 'kg / cm':
        inputs['weight'] = col2.number_input('Weight (kg)', 20.0, 300.0,
                                             70.0)
        inputs['height'] = col2.number_input('Height (cm)', 100.0, 250.0,
                                             170.0)
        inputs['diameter'] = col2.number_input('Tumor diameter (cm)', 0.1,
                                               30.0, 2.0)
    else:
        pounds = col2.number_input('Weight (lb)', 44.1, 661.0, 154.0)
        inches = col2.number_input('Height (in)', 39.4, 98.4, 67.0)
        diameter = col2.number_input('Tumor diameter (in)', 0.04, 11.8, 0.8)
        inputs['weight'] = lb_to_kg(pounds)
        inputs['height'] = inch_to_cm(inches)
        inputs['diameter'] = inch_to_cm(diameter)

    col3.subheader('Regimen')
    unit = inputs['drug'].dose_basis.replace('m2', 'm²')
    inputs['dose'] = col3.number_input('Dose per cycle (%s)' % unit, 0.0,
                                       5000.0, 175.0, step=5.0)
    inputs['infusion'] = col3.number_input('Infusion time (h)', 0.5, 24.0,
                                           3.0)
    inputs['interval'] = col3.number_input('Weeks between cycles', 1, 12, 3)
    inputs['cycles'] = col3.number_input('Number of cycles', 1, 12, 4)
    return inputs


def make_scenario(inputs, dose_factor=1.0):
    '''
    Turn the input values into what simulate() needs.

    **Parameters**

        inputs: *dict*
            Output of input_section().
        dose_factor: *float, optional*
            Multiplies the dose (used for the dose comparison).

    **Returns**

        patient, case, schedule, t_end_h, dose_mg
    '''
    patient = Patient(inputs['weight'], inputs['height'],
                      volume_from_diameter(inputs['diameter']))
    case = CaseConfig(inputs['tumor'], inputs['drug'])
    dose_mg = inputs['drug'].dose_to_mg(inputs['dose'] * dose_factor,
                                        patient.bsa_m2())
    schedule = DosingSchedule.repeated(dose_mg, inputs['infusion'],
                                       inputs['interval'] * WEEK,
                                       inputs['cycles'])
    return patient, case, schedule, inputs['weeks'] * WEEK, dose_mg


def results_section(result, case, schedule):
    '''Four numbers, two plots, a short summary and a CSV download.'''
    m = result.metrics
    col1, col2 = st.columns(2)
    col1.metric('Final tumor volume', '%.3g cm³' % m['final_volume_cm3'])
    col2.metric('Change from start', '%+.1f%%' % m['change_percent'])
    col1.metric('Peak concentration', '%.3g mg/L' % m['cmax_mg_L'])
    col2.metric('Exposure (AUC)', '%.4g mg·h/L' % m['auc_mg_h_L'])

    st.plotly_chart(plotting.tumor_figure(result))
    st.plotly_chart(plotting.concentration_figure(result, schedule))

    st.subheader('Summary')
    for sentence in interpret.read_run(result, case):
        st.markdown('- ' + sentence)
    st.download_button('Download results (CSV)',
                       result.to_dataframe().to_csv(index=False),
                       'oncosim_run.csv')


def comparison_section(inputs, result):
    '''The tumor curve for several multiples of the dose.'''
    factors = st.multiselect('Dose multiplier', [0.5, 1.0, 1.5, 2.0],
                             [1.0, 2.0])
    results = []
    labels = []
    for factor in sorted(factors):
        patient, case, schedule, t_end_h, dose_mg = \
            make_scenario(inputs, factor)
        results.append(simulate(patient, case, schedule, t_end_h))
        labels.append('%g x (%.0f mg)' % (factor, dose_mg))
    st.plotly_chart(plotting.comparison_figure(results, labels, result))


def sensitivity_section(patient, case, schedule, t_end_h):
    '''Run the sweep and show the tornado plot.'''
    st.write('Five parameters are changed at the same time, each between '
             '50% and 150% of its value (Latin hypercube sampling).')
    col1, col2 = st.columns(2)
    n_samples = col1.slider('Samples', 20, 300, 100, step=20)
    target = col2.selectbox('Metric to explain', sensitivity.METRIC_COLUMNS,
                            index=2, format_func=interpret.METRIC_LABEL.get)

    bounds = {}
    for name in SWEEP_FIELDS:
        value = case.effective(name).value
        bounds[name] = (0.5 * value, 1.5 * value)

    # Streamlit reruns the whole script after every click, so the sweep
    # is saved in session_state together with the inputs it used
    inputs = (patient, case, schedule, t_end_h, n_samples)
    if st.button('Run sweep'):
        with st.spinner('Running %d simulations...' % n_samples):
            frame = sensitivity.run_sweep(patient, case, schedule, t_end_h,
                                          bounds, n_samples)
        st.session_state['sweep'] = (inputs, frame)

    saved = st.session_state.get('sweep')
    if saved is None or saved[0] != inputs:
        st.info('Press "Run sweep" to start.')
        return
    frame = saved[1]
    ranking = sensitivity.tornado(frame, target)
    st.plotly_chart(plotting.sensitivity_figure(ranking))
    st.write(interpret.read_sweep(ranking, target, len(frame)))


def main():
    '''Build the page from top to bottom.'''
    st.set_page_config(page_title='OncoSim')
    st.title('OncoSim')

    st.header('1. Inputs')
    inputs = input_section()
    try:
        patient, case, schedule, t_end_h, dose_mg = make_scenario(inputs)
        result = simulate(patient, case, schedule, t_end_h)
    except (ValueError, RuntimeError) as error:
        st.error('These inputs cannot be used: %s' % error)
        st.stop()
    st.write('Body surface area: %.2f m², so one cycle is %.0f mg.'
             % (patient.bsa_m2(), dose_mg))

    st.header('2. Results')
    results_section(result, case, schedule)

    st.header('3. Dose comparison')
    comparison_section(inputs, result)

    st.header('4. Sensitivity analysis')
    sensitivity_section(patient, case, schedule, t_end_h)


main()
