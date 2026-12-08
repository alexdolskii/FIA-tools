"""Display geometry from saved Plot_Data; no measurements, filtering or tests."""

from collections import defaultdict

import numpy as np
from matplotlib import cbook, mlab
from plot_palette import panel_brackets
from web_report_data import numeric, rows


def distribution(values, observation):
    """Match FIA's Matplotlib boxplot and 200-point Scott violin geometry."""
    if not values:
        return {'n': 0}
    values = np.asarray(values, dtype=float)
    box = cbook.boxplot_stats(values, whis=1.5)[0]
    result = {k: float(box[k]) for k in ('q1', 'med', 'q3', 'whislo', 'whishi')}
    result.update(n=len(values), low=float(values.min()), high=float(values.max()))
    variable = result['high'] > result['low']
    result['box'] = len(values) >= 2 and (variable or observation == 'image')
    if observation != 'image' and len(values) >= 5 and variable:
        stats = cbook.violin_stats(values, lambda x, coords: mlab.GaussianKDE(x, 'scott')(coords), points=200)[0]
        density = stats['vals'] / max(stats['vals']) * .4
        result['density'] = [[float(x), float(y)] for x, y in zip(density, stats['coords'])]
    return result


def charts(run):
    """Each chart keeps its original population, style, panel layout and statistics."""
    data = rows(run, 'Plot_Data')
    info = {r['Plot']: r for r in rows(run, 'Plot_Info') + rows(run, 'Plot_Files')}
    labels = rows(run, 'Plot_Labels')
    style = run['documents'].get('plot_style.json', {})
    groups = defaultdict(list)
    for i, row in enumerate(data):
        if numeric(row.get('Value')) is not None:
            groups[(row.get('Plot'), row.get('Metric'), row.get('Observation'))].append(i)
    # Keep recorded empty plots/conditions visible; never fabricate observations.
    for plot, details in info.items():
        observation = details.get('Observation')
        if observation in ('image', 'nucleus', 'object'):
            groups.setdefault((plot, details.get('Metric'), observation), [])
        elif observation == 'image median and descriptive objects':
            groups.setdefault((plot, details.get('Metric'), 'image'), [])
            unit = str(details.get('Metric', '')).rsplit('_', 1)[-1]
            groups.setdefault((plot, 'Area_' + unit, 'object'), [])
    result = []
    for (plot, metric, observation), indices in groups.items():
        panels = style.get('panels') or []
        if not panels:
            panel_names = list(dict.fromkeys(r.get('Panel', 'Block_01') for r in labels)) or ['Block_01']
            panels = [{'id': p, 'title': p, 'groups': list(dict.fromkeys(r['Group'] for r in labels if r.get('Panel') == p))}
                      for p in panel_names]
            if not any(p['groups'] for p in panels):
                panels[0]['groups'] = list(dict.fromkeys(data[i]['Group'] for i in indices))
        assembled = []
        for panel in panels:
            conditions = []
            for group in panel['groups']:
                selected = [i for i in indices if data[i]['Group'] == group]
                condition = next((r for r in labels if r.get('Panel') == panel['id'] and r['Group'] == group), {})
                conditions.append({'group': group, 'label': condition.get('Display_label', group),
                                   'color': condition.get('Condition_color', '#B5B1D8'),
                                   'median': condition.get('Median_color', '#111314'),
                                   'indices': selected,
                                   'images': len({data[i].get('Image_name') or data[i].get('Mask_name') for i in selected}),
                                   'wells': len({data[i].get('Well') for i in selected}),
                                   'shape': distribution([numeric(data[i]['Value']) for i in selected], observation)})
            comparisons = [r for r in rows(run, 'Statistics') if r.get('Metric') == metric
                           and r.get('Control') in panel['groups'] and r.get('Treatment') in panel['groups']]
            if plot == 'Nuclei_count_all' or observation == 'object':
                comparisons = []
            brackets = list(panel_brackets(panel, comparisons))
            assembled.append({**panel, 'conditions': conditions,
                              'comparisons': [row for _, row in brackets],
                              'bracket_levels': [level for level, _ in brackets]})
        result.append({'plot': plot, 'metric': metric, 'observation': observation,
                       'info': info.get(plot, {}), 'panels': assembled})
    return result
