'''
Figures.

These functions return Plotly figure objects and draw nothing
themselves, so that they can be tested, reused and saved without a
browser or a running Streamlit server. app.py is the only place that
hands a figure to Streamlit.

Two conventions are kept across every figure here:

    * An axis title always carries its unit. A concentration axis
      labelled only "concentration" is the kind of thing that ends up
      being read in the wrong unit.
    * The untreated tumor curve is drawn dashed and in grey wherever
      it appears, so the eye separates "what the drug did" from "what
      would have happened anyway" without reading the legend.
'''

import plotly.graph_objects as go

from oncosim.sensitivity import TORNADO_COLUMNS

# Shared across figures so that one scenario keeps one colour
# everywhere it is drawn.
TREATED_COLOUR = '#1f77b4'
UNTREATED_COLOUR = '#888888'
INFUSION_COLOUR = '#1f77b4'

# Qualitative palette for overlaying scenarios.
SCENARIO_COLOURS = (
    '#1f77b4',
    '#d62728',
    '#2ca02c',
    '#9467bd',
    '#ff7f0e',
    '#17becf',
)

TIME_AXIS = 'time (h)'
CONCENTRATION_AXIS = 'plasma concentration (mg/L)'
TUMOR_AXIS = 'tumor volume (cm<sup>3</sup>)'


def _layout(fig, title, y_title):
    '''
    Apply the shared layout to a figure.

    **Parameters**

        fig: *plotly.graph_objects.Figure*
            The figure to style. Modified in place.
        title: *str*
            Figure title.
        y_title: *str*
            Vertical axis title, including its unit.

    **Returns**

        fig: *plotly.graph_objects.Figure*
            The same figure, for convenience when returning.
    '''
    fig.update_layout(
        title=title,
        xaxis_title=TIME_AXIS,
        yaxis_title=y_title,
        template='simple_white',
        hovermode='x unified',
        legend=dict(orientation='h', yanchor='bottom', y=1.02,
                    xanchor='left', x=0.0),
        margin=dict(l=70, r=30, t=70, b=60),
    )
    return fig


def _shade_infusions(fig, schedule):
    '''
    Shade each infusion window on the time axis.

    An infusion is a window, not an instant, and the difference shows
    up in the shape of the concentration curve. Marking the windows
    rather than the dosing times keeps the picture honest about that.

    **Parameters**

        fig: *plotly.graph_objects.Figure*
            The figure to annotate. Modified in place.
        schedule: *DosingSchedule*
            The schedule whose events are shaded.

    **Returns**

        None
    '''
    for index, event in enumerate(schedule.events):
        # Only the first window is labelled, so a four-cycle regimen
        # does not stack four identical annotations on the figure.
        # Passing annotation_text=None is not the same as leaving it
        # out: Plotly still creates an empty annotation for it.
        label = {}
        if index == 0:
            label = dict(annotation_text='infusion',
                         annotation_position='top left')

        fig.add_vrect(
            x0=event.start_h,
            x1=event.stop_h(),
            fillcolor=INFUSION_COLOUR,
            opacity=0.12,
            line_width=0,
            layer='below',
            **label
        )


def concentration_figure(result, schedule=None):
    '''
    Plasma concentration against time, with dosing times marked.

    **Parameters**

        result: *SimulationResult*
            The run to plot.
        schedule: *DosingSchedule, optional*
            When given, each infusion is shaded on the time axis.

    **Returns**

        fig: *plotly.graph_objects.Figure*
    '''
    fig = go.Figure()
    fig.add_trace(go.Scatter(
        x=result.t_h,
        y=result.concentration,
        mode='lines',
        name='plasma concentration',
        line=dict(color=TREATED_COLOUR, width=2),
        hovertemplate='%{y:.3g} mg/L at %{x:.1f} h<extra></extra>',
    ))

    if schedule is not None:
        _shade_infusions(fig, schedule)

    return _layout(fig, 'Plasma concentration', CONCENTRATION_AXIS)


def tumor_figure(result):
    '''
    Treated and untreated tumor volume against time.

    Both curves are drawn on purpose. A tumor that grows more slowly
    under treatment is still growing, and showing only the treated
    curve invites that to be read as a failure of the drug rather than
    as a slowed course.

    **Parameters**

        result: *SimulationResult*
            The run to plot.

    **Returns**

        fig: *plotly.graph_objects.Figure*
    '''
    fig = go.Figure()
    fig.add_trace(go.Scatter(
        x=result.t_h,
        y=result.tumor_untreated,
        mode='lines',
        name='untreated',
        line=dict(color=UNTREATED_COLOUR, width=2, dash='dash'),
        hovertemplate='%{y:.3g} cm<sup>3</sup> untreated<extra></extra>',
    ))
    fig.add_trace(go.Scatter(
        x=result.t_h,
        y=result.tumor_volume,
        mode='lines',
        name='treated',
        line=dict(color=TREATED_COLOUR, width=2),
        hovertemplate='%{y:.3g} cm<sup>3</sup> treated<extra></extra>',
    ))

    return _layout(fig, 'Tumor volume', TUMOR_AXIS)


def comparison_figure(results, labels):
    '''
    Overlay several scenarios on one pair of axes.

    Tumor volume is the quantity compared, because it is the endpoint
    a regimen is chosen for. To compare exposure instead, call
    concentration_figure once per scenario.

    The untreated curve is drawn once, from the first result, since
    every scenario shares the same untreated course.

    **Parameters**

        results: *list, SimulationResult*
            The runs to overlay.
        labels: *list, str*
            A label per scenario, used in the legend.

    **Returns**

        fig: *plotly.graph_objects.Figure*

    **Raises**

        ValueError
            If the number of labels does not match the number of
            results, or if no results were given.
    '''
    if len(results) != len(labels):
        raise ValueError(
            'got %d result(s) but %d label(s); every scenario needs '
            'exactly one label' % (len(results), len(labels)))
    if not results:
        raise ValueError('there is nothing to compare')

    fig = go.Figure()
    fig.add_trace(go.Scatter(
        x=results[0].t_h,
        y=results[0].tumor_untreated,
        mode='lines',
        name='untreated',
        line=dict(color=UNTREATED_COLOUR, width=2, dash='dash'),
    ))

    for index, (result, label) in enumerate(zip(results, labels)):
        fig.add_trace(go.Scatter(
            x=result.t_h,
            y=result.tumor_volume,
            mode='lines',
            name=label,
            line=dict(
                color=SCENARIO_COLOURS[index % len(SCENARIO_COLOURS)],
                width=2,
            ),
        ))

    return _layout(fig, 'Scenario comparison', TUMOR_AXIS)


def sensitivity_figure(ranking):
    '''
    Tornado plot of parameter influence.

    Bars are drawn in the order the ranking arrives, with the
    strongest at the top of the plot, and are coloured by sign so that
    "raising this makes the tumor larger" is distinguishable at a
    glance from the opposite.

    **Parameters**

        ranking: *pandas.DataFrame*
            Output of sensitivity.tornado, with the columns named by
            sensitivity.TORNADO_COLUMNS.

    **Returns**

        fig: *plotly.graph_objects.Figure*

    **Raises**

        ValueError
            If a required column is missing.
    '''
    missing = [name for name in TORNADO_COLUMNS
               if name not in ranking.columns]
    if missing:
        raise ValueError(
            'ranking is missing the column(s) %s; it should come from '
            'sensitivity.tornado' % (', '.join(missing),))

    name_column, influence_column = TORNADO_COLUMNS
    influence = ranking[influence_column]

    fig = go.Figure()
    fig.add_trace(go.Bar(
        # Reversed so the strongest parameter, which arrives first,
        # ends up at the top: Plotly builds a horizontal bar axis
        # from the bottom up.
        x=influence[::-1],
        y=ranking[name_column][::-1],
        orientation='h',
        marker_color=[TREATED_COLOUR if value >= 0 else '#d62728'
                      for value in influence[::-1]],
        hovertemplate='%{y}: %{x:+.2f}<extra></extra>',
    ))

    fig.update_layout(
        title='Parameter influence',
        xaxis_title='influence on the chosen metric (signed, -1 to 1)',
        yaxis_title='parameter',
        template='simple_white',
        margin=dict(l=90, r=30, t=70, b=60),
        showlegend=False,
    )
    # A scenario range is not a confidence interval, and a tornado
    # plot is read as if it were one unless it is labelled.
    fig.add_annotation(
        text='Scenario range from assumed input ranges, '
             'not a statistical confidence interval.',
        xref='paper', yref='paper', x=0.0, y=-0.22,
        showarrow=False, font=dict(size=11, color='#666666'),
        align='left',
    )
    return fig
