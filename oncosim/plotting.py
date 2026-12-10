'''
Plotly figures for the app. The functions only build the figures;
app.py shows them, so they can be tested without Streamlit.
'''

import plotly.graph_objects as go

BLUE = '#2563EB'
RED = '#DC2626'
# Light to dark blue, for higher and higher doses
DOSE_COLOURS = ['#60A5FA', '#2563EB', '#1E40AF', '#172554']


def _line(x, y, name, colour, dash='solid'):
    '''One line for a time plot.'''
    return go.Scatter(x=x, y=y, mode='lines', name=name,
                      line=dict(color=colour, width=2, dash=dash))


def _style(fig, title, y_title):
    '''The same layout for every time plot.'''
    # The legend goes below the axis title, so it does not cover the
    # numbers on the time axis
    fig.update_layout(title=title, template='simple_white', height=420,
                      xaxis_title='Time (h)', yaxis_title=y_title,
                      hovermode='x unified',
                      legend=dict(orientation='h', yanchor='top', y=-0.25,
                                  xanchor='left', x=0))
    return fig


def concentration_figure(result, schedule):
    '''
    Plasma concentration over time, with each infusion shaded.

    **Parameters**

        result: *SimulationResult*
        schedule: *DosingSchedule*

    **Returns**

        fig: *plotly.graph_objects.Figure*
    '''
    fig = go.Figure(_line(result.t_h, result.concentration,
                          'concentration', BLUE))
    for event in schedule.events:
        fig.add_vrect(x0=event.start_h, x1=event.stop_h(), fillcolor=BLUE,
                      opacity=0.15, line_width=0)
    return _style(fig, 'Plasma concentration',
                  'Plasma concentration (mg/L)')


def tumor_figure(result):
    '''
    Tumor volume with treatment (blue) and without (red, dashed).

    **Parameters**

        result: *SimulationResult*

    **Returns**

        fig: *plotly.graph_objects.Figure*
    '''
    fig = go.Figure()
    fig.add_trace(_line(result.t_h, result.tumor_untreated, 'untreated',
                        RED, 'dash'))
    fig.add_trace(_line(result.t_h, result.tumor_volume, 'treated', BLUE))
    return _style(fig, 'Tumor volume', 'Tumor volume (cm³)')


def comparison_figure(results, labels, baseline):
    '''
    Tumor volume for several doses in one plot.

    **Parameters**

        results: *list, SimulationResult*
        labels: *list, str*
            One label per result.
        baseline: *SimulationResult*
            Gives the untreated curve, which is the same for every dose.

    **Returns**

        fig: *plotly.graph_objects.Figure*
    '''
    fig = go.Figure()
    fig.add_trace(_line(baseline.t_h, baseline.tumor_untreated,
                        'untreated', RED, 'dash'))
    for i in range(len(results)):
        fig.add_trace(_line(results[i].t_h, results[i].tumor_volume,
                            labels[i], DOSE_COLOURS[i % 4]))
    return _style(fig, 'Tumor volume by dose', 'Tumor volume (cm³)')


def sensitivity_figure(ranking):
    '''
    Tornado plot: one bar per parameter, strongest on top.

    **Parameters**

        ranking: *pandas.DataFrame*
            Output of sensitivity.tornado.

    **Returns**

        fig: *plotly.graph_objects.Figure*
    '''
    # Plotly draws the bars from the bottom up, so reverse the order
    names = list(ranking['parameter'])[::-1]
    values = list(ranking['influence'])[::-1]
    colours = []
    for value in values:
        if value >= 0:
            colours.append(BLUE)
        else:
            colours.append(RED)

    fig = go.Figure(go.Bar(x=values, y=names, orientation='h',
                           marker_color=colours))
    fig.update_layout(title='Parameter influence', template='simple_white',
                      height=350, xaxis_range=[-1.05, 1.05],
                      xaxis_title='Spearman rank correlation '
                                  '(scenario range, not a confidence '
                                  'interval)')
    return fig
