'''
Figures.

These functions return Plotly figure objects and draw nothing
themselves, so that they can be tested, reused and saved without a
browser or a running Streamlit server.
'''


def concentration_figure(result, schedule=None):
    '''
    Plasma concentration against time, with dosing times marked.

    **Parameters**

        result: *SimulationResult*
        schedule: *DosingSchedule, optional*
            When given, each infusion is shaded on the time axis.

    **Returns**

        fig: *plotly.graph_objects.Figure*
    '''
    # TODO: implement.
    raise NotImplementedError(
        'concentration_figure() still needs to be written.')


def tumor_figure(result):
    '''
    Treated and untreated tumor volume against time.

    **Parameters**

        result: *SimulationResult*

    **Returns**

        fig: *plotly.graph_objects.Figure*
    '''
    # TODO: implement.
    raise NotImplementedError('tumor_figure() still needs to be written.')


def comparison_figure(results, labels):
    '''
    Overlay several scenarios on one pair of axes.

    **Parameters**

        results: *list, SimulationResult*
        labels: *list, str*
            A label per scenario, used in the legend.

    **Returns**

        fig: *plotly.graph_objects.Figure*

    **Raises**

        ValueError
            If the number of labels does not match the number of
            results.
    '''
    # TODO: implement.
    raise NotImplementedError(
        'comparison_figure() still needs to be written.')


def sensitivity_figure(ranking):
    '''
    Tornado plot of parameter influence.

    **Parameters**

        ranking: *pandas.DataFrame*
            Output of sensitivity.tornado.

    **Returns**

        fig: *plotly.graph_objects.Figure*
    '''
    # TODO: implement.
    raise NotImplementedError(
        'sensitivity_figure() still needs to be written.')
