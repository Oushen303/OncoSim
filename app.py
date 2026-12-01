'''
OncoSim - Streamlit interface.

Run with:

    streamlit run app.py

This file is a view and nothing else. It reads widget values, calls
oncosim.simulate, and hands the result to oncosim.plotting. No model
logic, no arithmetic on results, no unit conversion happens here - all
of that lives in the package, where pytest can reach it. If something
in this file starts to need a test, it belongs in the package instead.
'''

import streamlit as st


def sidebar_inputs():
    '''
    Collect every user input from the sidebar.

    **Returns**

        inputs: *dict*
            Raw widget values, in the units shown to the user. They are
            converted to canonical units by the package, not here.
    '''
    # TODO: tumor type, drug, weight, height, tumor diameter or
    #       volume, dose, infusion duration, interval, cycles, and
    #       total simulated time. Advanced section for CL, Vd, r and
    #       drug sensitivity.
    raise NotImplementedError('sidebar_inputs() still needs to be written.')


def main():
    '''
    Draw the page.

    **Returns**

        None
    '''
    st.set_page_config(page_title='OncoSim', layout='wide')
    st.title('OncoSim')

    # TODO:
    #   1. inputs = sidebar_inputs()
    #   2. build Patient, CaseConfig and DosingSchedule from them
    #   3. result = simulate(...)   - wrap in st.cache_data
    #   4. st.plotly_chart for the concentration and tumor figures
    #   5. st.metric for cmax, auc, final volume, percent change
    #   6. scenario comparison tab, sensitivity tab
    #   7. st.download_button for the CSV export
    #   8. a parameter table showing value, unit, source and evidence
    raise NotImplementedError('main() still needs to be written.')


if __name__ == '__main__':
    main()
