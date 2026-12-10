'''
OncoSim - Streamlit app. Run with:  streamlit run app.py
'''

import math
import os

import streamlit as st

from oncosim import interpret, plotting, sensitivity
from oncosim.config import (CaseConfig, ConfigError, load_cases, load_drug,
                            load_tumor)
from oncosim.dosing import DosingSchedule
from oncosim.patient import (Patient, inch_to_cm, lb_to_kg,
                             volume_from_diameter)
from oncosim.simulate import simulate

ROOT = os.path.dirname(os.path.abspath(__file__))
CASES_FILE = os.path.join(ROOT, 'data', 'cases', 'fda_supported_cases.yaml')
DAY = 24.0    # hours
WEEK = 168.0  # hours

# Parameters changed in the sensitivity sweep (each by +/- 50%)
SWEEP_FIELDS = ['clearance', 'volume_dist', 'emax', 'ec50', 'growth_rate']


def mg_text(dose_mg):
    '''A dose in mg as short text: 471 mg, 12.3 mg or 1.36 mg.'''
    if dose_mg >= 100:
        return '%.0f mg' % dose_mg
    return '%.3g mg' % dose_mg


def dose_step(dose):
    '''A step for the dose box that suits the size of the dose.'''
    if dose >= 100:
        return 5.0
    if dose >= 10:
        return 1.0
    return 0.05


def drug_label(case):
    '''The drug part of a case name, e.g. "Gemcitabine component".'''
    text = case['display_name'].split(' - ', 1)[-1]
    return text[0].upper() + text[1:]


def choose_case():
    '''
    Draw the cancer and drug lists and load the chosen pair.

    Only the drugs that have an FDA case for the chosen cancer are
    offered.
    '''
    try:
        cases = load_cases(CASES_FILE)
        tumors = {}
        for case in cases:
            if case['tumor_file'] not in tumors:
                tumors[case['tumor_file']] = load_tumor(
                    os.path.join(ROOT, case['tumor_file']))
    except ConfigError as error:
        st.error('The case list could not be loaded: %s' % error)
        st.stop()

    col1, col2 = st.columns(2)
    tumor_file = col1.selectbox('Cancer', list(tumors),
                                format_func=lambda f: tumors[f].name)
    options = {case['id']: case for case in cases
               if case['tumor_file'] == tumor_file}
    case_id = col2.selectbox('Drug', list(options),
                             format_func=lambda i: drug_label(options[i]))
    case = options[case_id]
    try:
        drug = load_drug(os.path.join(ROOT, case['drug_file']))
    except ConfigError as error:
        st.error('A data file could not be loaded: %s' % error)
        st.stop()

    # The model gives one dose at a fixed interval, so a schedule like
    # "Days 1, 8 and 15 of a 28-day cycle" can only be approximated
    st.caption('FDA case: %s. Scope: %s.'
               % (case['display_name'], case['model_scope']))
    pattern = str(case['schedule'].get('pattern', 'repeated')).strip()
    if pattern != 'repeated':
        st.caption('Real schedule: %s. The model repeats one dose at a fixed '
                   'interval.' % pattern)
    st.caption('Drug effect (Emax, EC50) was set for: %s (%s value).'
               % (drug.emax.population, drug.emax.evidence.value))
    return case, tumors[tumor_file], drug


def patient_inputs(column):
    '''Weight, height and tumor size, in kg/cm or lb/in.'''
    column.subheader('Patient')
    units = column.radio('Units', ['kg / cm', 'lb / in'], horizontal=True)
    # The engine works in kg and cm, so lb and inches are converted here
    if units == 'kg / cm':
        weight = column.number_input('Weight (kg)', 20.0, 300.0, 70.0)
        height = column.number_input('Height (cm)', 100.0, 250.0, 170.0)
        diameter = column.number_input('Tumor diameter (cm)', 0.1, 30.0, 2.0)
        return weight, height, diameter
    pounds = column.number_input('Weight (lb)', 44.1, 661.0, 154.0)
    inches = column.number_input('Height (in)', 39.4, 98.4, 67.0)
    diameter = column.number_input('Tumor diameter (in)', 0.04, 11.8, 0.8)
    return lb_to_kg(pounds), inch_to_cm(inches), inch_to_cm(diameter)


def regimen_inputs(column, case, drug):
    '''The dosing boxes, filled in with the schedule of the case.'''
    column.subheader('Regimen')
    plan = case['schedule']
    days = max(1, int(round(plan['interval_h'] / DAY)))
    cycles = int(plan['example_cycles'])
    weeks = max(12, math.ceil(cycles * days * DAY / WEEK))

    # The key holds the case id, so each case starts from its own schedule
    key = case['id'] + '_'
    unit = drug.dose_basis.replace('m2', 'm²')
    values = {}
    values['dose'] = column.number_input(
        'Dose (%s)' % unit, 0.0, 5000.0, float(plan['dose_mg_per_m2']),
        step=dose_step(plan['dose_mg_per_m2']), key=key + 'dose')
    values['infusion'] = column.number_input(
        'Infusion time (h)', 0.05, 72.0, float(plan['infusion_h']),
        key=key + 'infusion')
    values['days'] = column.number_input('Days between doses', 1, 84, days,
                                         key=key + 'days')
    values['cycles'] = column.number_input('Number of doses', 1, 30, cycles,
                                           key=key + 'cycles')
    values['weeks'] = column.number_input('Simulate for (weeks)', 1, 104,
                                          weeks, key=key + 'weeks')
    return values


def input_section():
    '''Draw all the inputs and return their values in a dict.'''
    case, tumor, drug = choose_case()
    col1, col2 = st.columns(2)
    weight, height, diameter = patient_inputs(col1)
    inputs = regimen_inputs(col2, case, drug)
    inputs.update(tumor=tumor, drug=drug, weight=weight, height=height,
                  diameter=diameter)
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
                                       inputs['days'] * DAY,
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

    # Every number used in the run, with the source written in the YAML
    with st.expander('Parameter values and sources'):
        rows = []
        for name in ('clearance', 'volume_dist', 'emax', 'ec50',
                     'growth_rate', 'carrying_capacity'):
            param = case.effective(name)
            rows.append({'Parameter': param.name, 'Value': param.value,
                         'Unit': param.unit, 'Evidence': param.evidence.value,
                         'Population': param.population,
                         'Source': param.source})
        st.dataframe(rows, hide_index=True)
        st.caption(case.drug.notes)
        st.caption(case.tumor.notes)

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
    try:
        for factor in sorted(factors):
            patient, case, schedule, t_end_h, dose_mg = \
                make_scenario(inputs, factor)
            # The 1x run is the main result, no need to run it again
            if factor == 1.0:
                results.append(result)
            else:
                results.append(simulate(patient, case, schedule, t_end_h))
            labels.append('%g x (%s)' % (factor, mg_text(dose_mg)))
    except (ValueError, RuntimeError) as error:
        st.error('The comparison could not be run: %s' % error)
        return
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
        try:
            with st.spinner('Running %d simulations...' % n_samples):
                frame = sensitivity.run_sweep(patient, case, schedule,
                                              t_end_h, bounds, n_samples)
        except (ValueError, RuntimeError) as error:
            st.error('The sweep could not be run: %s' % error)
            return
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
    st.write('Body surface area: %.2f m², so one dose is %s.'
             % (patient.bsa_m2(), mg_text(dose_mg)))

    st.header('2. Results')
    results_section(result, case, schedule)

    st.header('3. Dose comparison')
    comparison_section(inputs, result)

    st.header('4. Sensitivity analysis')
    sensitivity_section(patient, case, schedule, t_end_h)


main()
