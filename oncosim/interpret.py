'''
Explain a simulation in a few plain sentences.

The sentences come from simple if/else rules, so the same run always
gives the same text. They describe the model, they do not recommend a
dose.
'''

import math

from oncosim.config import Evidence

PARAMETER_LABEL = {
    'clearance': 'clearance (CL)',
    'volume_dist': 'volume of distribution (Vd)',
    'emax': 'maximum drug effect (Emax)',
    'ec50': 'potency (EC50)',
    'growth_rate': 'tumor growth rate (r)',
}

METRIC_LABEL = {
    'cmax_mg_L': 'peak concentration',
    'auc_mg_h_L': 'total exposure',
    'final_volume_cm3': 'final tumor volume',
    'change_percent': 'change from start',
}

CAVEAT = {
    Evidence.HUMAN: 'All parameters come from human data, but this is '
                    'still a simple model.',
    Evidence.PRECLINICAL: 'Some parameters come from animal or cell data, '
                          'so the numbers are only a rough guide.',
    Evidence.ASSUMED: 'At least one parameter is only assumed, so this '
                      'shows how the model behaves, not a prediction.',
}


def read_run(result, case):
    '''
    Three sentences about one simulation: what happened to the tumor,
    how much drug there was, and how much to trust it.

    **Parameters**

        result: *SimulationResult*
        case: *CaseConfig*

    **Returns**

        sentences: *list, str*
    '''
    start = result.tumor_volume[0]
    end = result.tumor_volume[-1]
    untreated = result.tumor_untreated[-1]
    change = result.metrics['change_percent']
    cmax = result.metrics['cmax_mg_L']
    ec50 = case.effective('ec50').value

    # 1. The tumor
    if abs(change) < 5:
        word = 'stayed about the same'
    elif change < 0:
        word = 'shrank'
    else:
        word = 'grew'
    first = ('The tumor %s: %.3g to %.3g cm³ (%+.1f%%). Without treatment '
             'it would be %.3g cm³.' % (word, start, end, change, untreated))

    # 2. The drug
    if cmax == 0:
        second = 'No drug was given.'
    elif cmax < ec50:
        second = ('The peak concentration (%.3g mg/L) never reached EC50 '
                  '(%.3g mg/L).' % (cmax, ec50))
    else:
        effect = 100 * cmax / (ec50 + cmax)
        second = ('The peak concentration was %.3g mg/L, which gives %.0f%% '
                  'of the maximum drug effect.' % (cmax, effect))

    # 3. How much to trust it
    return [first, second, CAVEAT[case.weakest_evidence()]]


def read_sweep(ranking, target, n_samples):
    '''
    One sentence about the strongest parameter in a sweep.

    A correlation smaller than 2 / sqrt(n - 1) (two standard errors)
    can come from chance alone, so it is not reported.

    **Parameters**

        ranking: *pandas.DataFrame*
            Output of sensitivity.tornado.
        target: *str*
        n_samples: *int*

    **Returns**

        text: *str*
    '''
    metric = METRIC_LABEL[target]
    name = ranking['parameter'][0]
    rho = ranking['influence'][0]

    if abs(rho) < 2 / math.sqrt(n_samples - 1):
        return 'No parameter has a clear influence on the %s.' % metric
    if rho > 0:
        direction = 'raises'
    else:
        direction = 'lowers'
    return ('The %s depends most on %s (Spearman ρ = %+.2f): raising it '
            '%s the %s.' % (metric, PARAMETER_LABEL[name], rho, direction,
                            metric))
