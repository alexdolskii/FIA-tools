"""Panelled distributions retain every non-border nucleus, independently of the test unit."""

import math
from io import BytesIO

import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt
import plot_palette as palette
import spatial_calibration as spatial
from marker_report_data import COUNT, metric_value, report_specs
from matplotlib.font_manager import FontProperties, fontManager
from matplotlib.textpath import TextPath

PLOT_COLUMNS = ['Plot', 'Metric', 'Observation', 'Group', 'Well', 'Image_name', 'Mask_name',
                'Nucleus_ID', 'Value', *palette.POINT_COLUMNS]
LABEL_COLUMNS = ['Panel', 'Block', 'Figure_context', 'Panel_title', 'Group', 'Display_label',
                 *palette.CONDITION_COLUMNS]
FONT_SIZES = {'title': 20, 'panel': 16, 'axis': 14, 'sample': 12, 'note': 12}
PNG_DPI = 300
# Display selection only: report_specs and the complete Holm families remain unchanged.
MORPHOLOGY_PLOT_FIELDS = {'Area_um2', 'Area_px2', 'Aspect_ratio', 'Circularity', 'Solidity'}


def plot_font():
    installed = {font.name for font in fontManager.ttflist}
    return next(font for font in ('Arial', 'Liberation Sans', 'DejaVu Sans') if font in installed)


def wrap_label(text, width_points, size, weight='normal'):
    """Prefer whole-word wraps; split oversized tokens without losing their characters."""
    font = FontProperties(family=plot_font(), size=size, weight=weight)
    lines = []
    for paragraph in text.split('\n'):
        line = ''
        for word in paragraph.split():
            candidate = f'{line} {word}'.strip()
            if line and TextPath((0, 0), candidate, prop=font).get_extents().width > width_points:
                lines.append(line)
                line = word
            else:
                line = candidate
            while len(line) > 1 and TextPath((0, 0), line, prop=font).get_extents().width > width_points:
                low, high = 1, len(line)
                while low + 1 < high:
                    middle = (low + high) // 2
                    if TextPath((0, 0), line[:middle], prop=font).get_extents().width <= width_points:
                        low = middle
                    else:
                        high = middle
                lines.append(line[:low])
                line = line[low:]
        lines.append(line)
    return '\n'.join(lines)


def panel_letter(index):
    """Use stable spreadsheet-style letters, including batches with more than 26 blocks."""
    result = ''
    while index:
        index, remainder = divmod(index - 1, 26)
        result = chr(65 + remainder) + result
    return result


def plot_specs(data):
    """Nuclei reports always plot core morphology; marker reports retain significance selection."""
    if 'custom_plot_specs' in data:
        return data['custom_plot_specs']
    if data.get('report_kind') == 'marker':
        return [(marker + '_Integrated_density', marker + '_Marker_RawIntDen',
                 data.get('marker_labels', {}).get(marker, marker) + ': nuclear integrated intensity',
                 'RawIntDen (sum of pixel values)', 'nucleus') for marker in data['markers']]
    specs = [('Nuclei_count', COUNT, 'Non-border nuclei per image', 'Nuclei per image', 'image')]
    if data.get('min_nuclei', 0) > 0:
        specs.insert(0, ('Nuclei_count_all', COUNT, 'Non-border nuclei per image — before filtering',
                         'Nuclei per image', 'image'))
    specs += [(marker + '_Integrated_density', marker + '_Marker_RawIntDen',
               'Nuclear integrated density', 'Integrated density (sum of pixel values)', 'nucleus')
              for marker in data['markers']]
    significant = set()
    if data['stats_unit'] is not None:
        significant = {row['Metric'] for row in data.get('statistics', [])
                       if row['Category'] == 'Morphology' and row['Status'] == 'TESTED'
                       and row['P_Holm'] is not None and 0 <= row['P_Holm'] < 0.05}
    for category, _, field, unit in report_specs(data, []):
        if (category == 'Morphology' and field in MORPHOLOGY_PLOT_FIELDS
                and (data.get('report_kind') == 'nuclei' or field in significant)):
            label = field.removesuffix('_px2').removesuffix('_px').removesuffix('_um2').removesuffix('_um').replace('_', ' ').capitalize()
            display_unit = {'px2': 'px²', 'um2': 'µm²', 'um': 'µm'}.get(unit, unit)
            ylabel = label + f' ({display_unit})'
            specs.append(('Morphology_' + field, field, 'Nuclear morphology: ' + label, ylabel, 'nucleus'))
    return specs


def plot_rows(data):
    rows = []
    style = data.get('plot_style') or prepare_plot_style(data)
    image_styles = {palette.image_identity(row): row for row in style['images']}
    for name, field, _, _, observation in plot_specs(data):
        population = data['images'] if observation == 'image' else data['nuclei']
        if name == 'Nuclei_count_all':
            population = data.get('calibration_images_before_filter', data['images'])
        for row in population:
            value = metric_value(row, field)
            if value is None:
                continue
            rows.append({'Plot': name, 'Metric': field, 'Observation': observation, 'Group': row['Group'],
                         'Well': row['Well'], 'Image_name': row['Image_name'], 'Mask_name': row['Mask_name'],
                         'Nucleus_ID': row.get('Nucleus_ID') if observation == 'nucleus' else None,
                         'Value': value,
                         **({key: image_styles[palette.image_identity(row)][key] for key in palette.POINT_COLUMNS}
                            if observation == 'image' else
                            {key: (True if key == 'Used_for_analysis' else
                                   False if key == 'Below_min_nuclei' else None) for key in palette.POINT_COLUMNS})})
    return rows


def p_label(row):
    p = row['P_Holm']
    if p is None:
        return 'Not tested'
    return '****' if p < 0.0001 else '***' if p < 0.001 else '**' if p < 0.01 else '*' if p < 0.05 else 'ns'


def short_labels(groups, *, suffix=False):
    """Move shared whole words into a title without changing group identities."""
    tokens = [group.split() for group in groups]
    shared = 0
    ordered = [reversed(words) for words in tokens] if suffix else tokens
    for words in zip(*ordered):
        if len(set(words)) != 1:
            break
        shared += 1
    shared = min(shared, min(map(len, tokens)) - 1)
    if shared <= 0:
        return '', {group: group for group in groups}
    labels = {group: ' '.join(words[:-shared] if suffix else words[shared:])
              for group, words in zip(groups, tokens)}
    if len(set(labels.values())) != len(groups):
        return '', {group: group for group in groups}
    return ' '.join(tokens[0][-shared:] if suffix else tokens[0][:shared]), labels


def _distinguish_titles(panels):
    """Disambiguate repeated headings only when shared suffixes distinguish all of them."""
    by_title = {}
    for panel in panels:
        by_title.setdefault(panel['title'], []).append(panel)
    for title, matches in by_title.items():
        if len(matches) < 2:
            continue
        parts = [short_labels(p['labels'].values(), suffix=True) for p in matches]
        suffixes = {suffix for suffix, _ in parts}
        if '' in suffixes or len(suffixes) != len(matches):
            continue
        for panel, (suffix, labels) in zip(matches, parts):
            panel['title'] = f'{title} — {suffix}'
            panel['labels'] = {group: labels[label] for group, label in panel['labels'].items()}


def plot_panels(data):
    """Use existing comparison blocks, including empty groups, without splitting test families."""
    if data.get('layout_panels'):
        context, _ = short_labels(data['groups'])
        panels = []
        for index, item in enumerate(data['layout_panels'], 1):
            prefix, labels = short_labels(item['groups'])
            heading = prefix[len(context):].strip() if context and prefix.startswith(context) else prefix
            panels.append({'id': f'Block_{index:02d}', 'block': item['block'], 'groups': item['groups'],
                           'title': heading or f'Block {index}', 'labels': labels, 'context': context,
                           'layout_row': item['row'], 'layout_column': item['column'],
                           'layout_end_column': item['end_column']})
            if 'blocks' in item:
                panels[-1]['blocks'] = item['blocks']
        _distinguish_titles(panels)
        return panels
    blocks = {color: list(groups) for color, groups in data.get('blocks', {}).items()}
    if not blocks:
        colors = {}
        for row in data['design']:
            colors.setdefault(row['Group'], set()).add(row.get('Color', ''))
        # Descriptive reports may lack colors; ambiguous fills must not duplicate observations.
        if all(len(colors.get(group, set())) == 1 for group in data['groups']):
            for group in data['groups']:
                color = next(iter(colors[group]))
                blocks.setdefault(color, []).append(group)
    assigned = {group for groups in blocks.values() for group in groups}
    remaining = [group for group in data['groups'] if group not in assigned]
    if remaining:
        blocks.setdefault('', []).extend(remaining)
    context, _ = short_labels(data['groups'])
    panels = []
    positions = {group: index for index, group in enumerate(data['groups'])}
    ordered_blocks = sorted(blocks.items(), key=lambda item: min(positions[g] for g in item[1]))
    for index, (color, members) in enumerate(ordered_blocks, 1):
        groups = [group for group in data['groups'] if group in members]
        prefix, labels = short_labels(groups)
        heading = prefix
        if context and prefix.startswith(context):
            heading = prefix[len(context):].strip()
        panels.append({'id': f'Block_{index:02d}', 'block': color, 'groups': groups,
                       'title': heading or f'Block {index}', 'labels': labels, 'context': context})
    # Keep any cross-panel comparison visible if an externally prepared design is incomplete.
    membership = {group: p['id'] for p in panels for group in p['groups']}
    if any(membership.get(row['Control']) != membership.get(row['Treatment'])
           for row in data.get('statistics', [])):
        prefix, labels = short_labels(data['groups'])
        return [{'id': 'Block_01', 'block': '', 'groups': data['groups'], 'title': 'All conditions',
                 'labels': labels, 'context': prefix}]
    return panels


def prepare_plot_style(data, min_nuclei=None):
    """Called before filtering by the report; also usable by standalone plot callers."""
    style = palette.build_style(plot_panels(data), data['design'], data.get('blocks', {}),
                                data.get('calibration_images_before_filter', data['images']),
                                data.get('min_nuclei', 0) if min_nuclei is None else min_nuclei)
    style['Particle_size_px2'] = data.get('particle_size')
    style['Condition_order_source'] = data.get('group_order_source', 'plate_grid')
    style['Condition_order'] = data['groups']
    style['Group_order'] = data.get('group_order', [])
    return style


def draw_distribution(ax, values, position, observation, style=None):
    """Retain the original quartiles and densities, using the condition's fill."""
    if not values:
        return
    style = style or palette.condition_styles(['condition'])[0]
    fill, median = style['Condition_color'], style['Median_color']
    variable = max(values) > min(values)
    if observation == 'nucleus' and len(values) >= 5 and variable:
        violin = ax.violinplot([values], positions=[position], widths=0.8, points=200,
                              bw_method='scott', showextrema=False)
        for body in violin['bodies']:
            body.set_facecolor(fill)
            body.set_edgecolor(palette.INK)
            body.set_alpha(1)
            body.set_zorder(1)
    if len(values) >= 2 and (variable or observation == 'image'):
        ax.boxplot([values], positions=[position], widths=0.16 if observation == 'nucleus' else 0.5,
                   showfliers=False, patch_artist=True,
                   boxprops={'facecolor': fill, 'edgecolor': median if observation == 'nucleus' else palette.INK, 'zorder': 3},
                   whiskerprops={'color': palette.INK}, capprops={'color': palette.INK},
                   medianprops={'color': median, 'linewidth': 1.6, 'zorder': 4}, manage_ticks=False)
        if observation == 'nucleus':
            # The full observed range remains visible without drawing outlier dots.
            ax.vlines(position, min(values), max(values), color=palette.INK, linewidth=0.7, zorder=2)
    elif observation == 'nucleus':
        ax.hlines(values[0], position - 0.15, position + 0.15, color=palette.INK, linewidth=5)
        ax.hlines(values[0], position - 0.15, position + 0.15, color=fill, linewidth=3)


def draw_image_points(ax, records):
    for marker in dict.fromkeys(row['Marker'] for row in records):
        selected = [row for row in records if row['Marker'] == marker]
        ax.scatter([row['X_position'] for row in selected], [row['Value'] for row in selected],
                   marker=marker, s=70 if marker.startswith('$') else 36,
                   facecolors=[row['Point_facecolor'] for row in selected],
                   edgecolors=[row['Point_edgecolor'] for row in selected], linewidths=0.9, zorder=5)


def plot_note(data, name, observation, comparisons):
    if name in data.get('plot_notes', {}):
        return data['plot_notes'][name]
    if name == 'Nuclei_count_all':
        return ('Diagnostic count overview before image-count filtering; all validated images, including zero counts. '
                'One grey point = one image; shape = technical well within the condition. '
                f'Red edge: non-border nuclei < {data["min_nuclei"]}; equality is retained. '
                'No statistical comparisons on this overview. The analytical tables, tests and other plots use retained images only. '
                'Conditions, well shapes, image offsets and Y limits match Nuclei_count. '
                'Box: median and IQR; whiskers: 1.5 IQR. A low count is not proof of poor image quality.')
    description = ('One point = one image; all image points shown.' if observation == 'image' else
                   'Violin: all usable nuclei, no individual dots; equal maximum widths; Scott smoothing. '
                   'Density stays within the observed range. Fewer than 5 nuclei: box/range; constant or single value: line.')
    effective = 'well' if data['stats_unit'] == 'well' else observation
    inference = ('Statistics disabled.' if data['stats_unit'] is None else
                 f'Test unit: {effective}. Two-sided Welch; p adjusted by Holm across '
                 + ('nucleus count and all morphology metrics per color block.' if data.get('report_kind') == 'nuclei'
                    else 'all metrics and selected markers per color block.'))
    image_filter = data.get('image_exclusion_rule', 'Image count filtering disabled.')
    note = (description + ' Border nuclei excluded. ' + image_filter + ' '
            'Linear Y; shared limits across panels of this metric. '
            'Box: median and IQR; whiskers: 1.5 IQR. Fill = condition; grey image points use well shapes. '
            'Labels: usable observations, contributing images and wells. ' + inference)
    if data['stats_unit'] == 'well':
        note += ' Well values: mean of image means (count: mean nuclei per image).'
    elif data['stats_unit'] == 'nucleus':
        note += ' Nucleus/image tests are exploratory; within-well dependence is not modeled.'
    if any(row['P_Holm'] is None for row in comparisons):
        note += ' Not tested: see Statistics for the reason.'
    if name.startswith('Morphology_'):
        note += ' Shown because at least one morphology comparison has Holm-adjusted p < 0.05.'
    return note


def render_figure(data, spec, panels, points, comparisons, limits, high, span, note, path, plot_format='pdf'):
    """Keep the existing overview and panels, applying the same style to PNG and vector PDF."""
    with plt.rc_context({'font.family': plot_font(), 'font.size': FONT_SIZES['axis'], 'pdf.fonttype': 42,
                         'figure.facecolor': palette.BACKGROUND, 'axes.facecolor': palette.BACKGROUND,
                         'text.color': palette.INK, 'axes.labelcolor': palette.INK}):
        return _render_figure(data, spec, panels, points, comparisons, limits, high, span, path, plot_format)


def short_plot_note(data, observation, field=None, name=None):
    if name in data.get('plot_captions', {}):
        return data['plot_captions'][name]
    population = 'Non-border nuclei.' if observation == 'nucleus' else 'One point = one image; non-border nuclei counted.'
    threshold = data.get('min_nuclei', 0)
    filtering = f' Image filter (--min-nuclei): ≥{threshold} non-border nuclei/image.' if threshold else ' No image-count filter.'
    if name == 'Nuclei_count_all':
        filtering = f' Before filtering; red edge: <{threshold} non-border nuclei/image (--min-nuclei).'
        inference = ' Diagnostic only; no tests.'
    elif data['stats_unit'] is None:
        inference = ' Descriptive only.'
    else:
        unit = 'well' if data['stats_unit'] == 'well' else observation
        inference = f' Welch + Holm; test unit: {unit}. Symbols and methods: report tables.'
    cohort = ''
    if field in spatial.PHYSICAL_FIELDS or field in spatial.PHYSICAL_FIELDS.values():
        label = 'Calibrated' if field in spatial.PHYSICAL_FIELDS.values() else 'Uncalibrated'
        images = sum(row['Metric'] == field and row['Value'] is not None for row in data.get('image_values', []))
        cohort = f' {label} images only; {images} contributing images in this metric.'
    encoding = ' Fill = condition.'
    if observation == 'image':
        encoding += ' Grey point = image; shape = well within condition.'
    area = data.get('particle_size')
    area_note = f' Minimum nucleus area (-p): {area:g} px².' if area is not None else ''
    return population + filtering + ' Box: median and IQR.' + inference + cohort + encoding + area_note


def draw_row_dividers(ax, panel):
    """Mark continued layout rows without using image counts or label text."""
    position = 0
    row = None
    for block in panel.get('blocks', []):
        if position and row != block['row']:
            ax.axvline(position + .5, color='#CBD5E1', linewidth=1, zorder=0)
        position += len(block['groups'])
        row = block['row']


def panel_grid(panels):
    """Respect the drawn panel positions; blank Excel columns are gutters."""
    if not all('layout_row' in p for p in panels):
        columns = min(2, len(panels))
        return (math.ceil(len(panels) / columns), columns,
                [(i // columns, i % columns, i % columns + 1) for i in range(len(panels))], [1] * columns)
    row_order = sorted({p['layout_row'] for p in panels})
    left = min(p['layout_column'] for p in panels)
    right = max(p['layout_end_column'] for p in panels)
    positions = [(row_order.index(p['layout_row']), p['layout_column'] - left, p['layout_end_column'] - left + 1)
                 for p in panels]
    widths = [1 if any(p['layout_column'] <= c <= p['layout_end_column'] for p in panels) else .2
              for c in range(left, right + 1)]
    return len(row_order), len(widths), positions, widths


def assigned_group(data, field, group):
    marker = next((spec[1] for spec in report_specs(data) if spec[2] == field), '')
    eligible = data.get('eligible_wells', {}).get(marker)
    return eligible is None or any(row['Group'] == group and row['Well'] in eligible for row in data['design'])


def _render_figure(data, spec, panels, points, comparisons, limits, high, span, path, plot_format):
    name, field, title, ylabel, observation = spec
    rows, columns, positions, widths = panel_grid(panels)
    panel_width = max(7.2, 1.85 * max(len(p['groups']) for p in panels))
    width = sum(widths) * panel_width / min(sum(widths[a:b]) for _, a, b in positions)
    caption = wrap_label(short_plot_note(data, observation, field, name), (width - 0.6) * 72, FONT_SIZES['note'])
    subtitle = panels[0]['context']
    heading = wrap_label(title, (width - 0.6) * 72, FONT_SIZES['title'], 'bold')
    subtitle = wrap_label(subtitle, (width - 0.6) * 72, FONT_SIZES['panel'])
    wrapped = {}
    label_widths = {}
    for panel in panels:
        # Reserve room for Y ticks and margins before assigning each condition its width.
        label_widths[panel['id']] = (panel_width - 1.3) * 72 / (len(panel['groups']) + 0.2) * 0.9
        wrapped[panel['id']] = {group: wrap_label(label, label_widths[panel['id']], FONT_SIZES['axis'])
                                for group, label in panel['labels'].items()}
    label_lines = max(label.count('\n') + 1 for labels in wrapped.values() for label in labels.values())
    levels = palette.bracket_height(panels, comparisons)
    title_height = 0.36 * (heading.count('\n') + 1) + (0.28 * (subtitle.count('\n') + 1) if subtitle else 0)
    caption_height = 0.21 * (caption.count('\n') + 1) + 0.25
    plot_height = rows * (3.7 + 0.26 * label_lines + 0.3 * levels + 0.70)
    fig = plt.figure(figsize=(width, title_height + plot_height + caption_height + 0.5),
                     layout='constrained')
    try:
        outer = fig.add_gridspec(3, 1, height_ratios=[title_height, plot_height, caption_height])
        header = fig.add_subplot(outer[0])
        header.set_axis_off()
        header.text(0.5, 1, heading, ha='center', va='top', fontsize=FONT_SIZES['title'],
                    fontweight='bold', transform=header.transAxes)
        if subtitle:
            header.text(0.5, 0, subtitle, ha='center', va='bottom', fontsize=FONT_SIZES['panel'], transform=header.transAxes)
        grid = outer[1].subgridspec(rows, columns, width_ratios=widths)
        if len(panels) > 1:
            fig.supylabel(ylabel, fontsize=FONT_SIZES['axis'])
        for index, panel in enumerate(panels):
            grid_row, start, end = positions[index]
            ax = fig.add_subplot(grid[grid_row, start:end])
            ax.set_label(panel['id'])
            draw_row_dividers(ax, panel)
            styles = {row['Group']: row for row in data['plot_style']['conditions'] if row['Panel'] == panel['id']}
            labels = []
            panel_lines = max(label.count('\n') + 1 for label in wrapped[panel['id']].values())
            for position, group in enumerate(panel['groups'], 1):
                records = [row for row in points if row['Group'] == group]
                values = [row['Value'] for row in records]
                draw_distribution(ax, values, position, observation, styles[group])
                if observation == 'image':
                    draw_image_points(ax, records)
                unit = 'nuclei' if observation == 'nucleus' else 'images'
                wells = len({row['Well'] for row in records})
                labels.append(wrapped[panel['id']][group])
                images = len({row['Mask_name'] for row in records})
                sample = (f'n={len(values):,} nuclei\n{images} images · {wells} wells' if observation == 'nucleus' else
                          f'n={len(values):,} images · {wells} wells')
                if not assigned_group(data, field, group):
                    sample = 'Not assigned'
                sample_font = FontProperties(family=plot_font(), size=FONT_SIZES['sample'])
                if observation == 'image' and TextPath((0, 0), sample, prop=sample_font).get_extents().width > label_widths[panel['id']]:
                    sample = f'n={len(values):,} {unit}\n{wells} wells'
                text = ax.annotate(sample, (position, 0), xycoords=ax.get_xaxis_transform(),
                                   xytext=(0, -(12 + panel_lines * FONT_SIZES['axis'] * 1.2)),
                                   textcoords='offset points', ha='center', va='top',
                                   fontsize=FONT_SIZES['sample'], annotation_clip=False)
                text.set_gid('sample_size')
            for level, row in palette.panel_brackets(panel, comparisons):
                left, right = sorted(panel['groups'].index(g) + 1 for g in (row['Control'], row['Treatment']))
                bottom = high + span * (0.09 + level * 0.11)
                top = bottom + span * 0.025
                ax.plot([left, left, right, right], [bottom, top, top, bottom], color='#4b6371', linewidth=0.8)
                text = ax.text((left + right) / 2, top + span * 0.008, p_label(row), ha='center', va='bottom',
                               fontsize=FONT_SIZES['axis'], fontweight='bold')
                text.set_gid('significance')
            ax.set_ylim(*limits)
            ax.set_xlim(0.4, len(panel['groups']) + 0.6)
            ax.set_xticks(range(1, len(panel['groups']) + 1), labels, fontsize=FONT_SIZES['axis'])
            ax.tick_params(axis='x', pad=6)
            ax.tick_params(axis='y', labelsize=FONT_SIZES['axis'])
            ax.ticklabel_format(axis='y', style='sci', scilimits=(-4, 5), useMathText=True)
            ax.yaxis.get_offset_text().set_fontsize(FONT_SIZES['sample'])
            letter = panel_letter(int(panel['id'].removeprefix('Block_')))
            panel_title = wrap_label(f'{letter}  {panel["title"]}', (panel_width - 1.3) * 72,
                                     FONT_SIZES['panel'], 'bold')
            ax.set_title(panel_title, fontsize=FONT_SIZES['panel'], fontweight='bold', pad=12)
            if len(panels) == 1:
                ax.set_ylabel(ylabel, fontsize=FONT_SIZES['axis'])
            ax.spines[['top', 'right']].set_visible(False)
            ax.grid(axis='y', alpha=0.2)
            ax.set_axisbelow(True)
            if not any(row['Group'] in panel['groups'] for row in points):
                ax.text(0.5, 0.5, 'No usable measurements', transform=ax.transAxes, ha='center')
        footer = fig.add_subplot(outer[2])
        footer.set_axis_off()
        footer.text(0, 1, caption, fontsize=FONT_SIZES['note'], va='top', transform=footer.transAxes)
        footer.text(0, 0, 'Run: ' + data['run_id'], fontsize=FONT_SIZES['note'], va='bottom', transform=footer.transAxes)
        if plot_format in ('png', 'both'):
            fig.savefig(path.with_suffix('.png'), dpi=PNG_DPI)
        if plot_format in ('pdf', 'both'):
            fig.savefig(path.with_suffix('.pdf'))
        if plot_format == 'pdf':
            # Excel embeds raster previews; PDF-only runs need no PNG files on disk.
            with BytesIO() as preview:
                fig.savefig(preview, format='png', dpi=PNG_DPI)
                return preview.getvalue()
    finally:
        plt.close(fig)


def render_plots(data, folder, progress=None, plot_format='pdf'):
    if plot_format not in ('pdf', 'png', 'both'):
        raise ValueError('plot_format must be pdf, png, or both')
    folder.mkdir(exist_ok=True)
    data['plot_format'] = plot_format
    data['plot_previews'] = {}
    data['plot_style'] = data.get('plot_style') or prepare_plot_style(data)
    data['plot_data'] = plot_rows(data)
    panels = data['plot_style']['panels']
    styles = {(row['Panel'], row['Group']): row for row in data['plot_style']['conditions']}
    data['plot_labels'] = [dict(zip(LABEL_COLUMNS[:6], (p['id'], block['block'], p['context'], p['title'], group, p['labels'][group])))
                           | {key: styles[p['id'], group][key] for key in palette.CONDITION_COLUMNS}
                           for p in panels for block in p.get('blocks', [p]) for group in block['groups']]
    plots = []
    specs = plot_specs(data)
    if progress:
        progress.phase('Plots', len(specs))
    for spec in specs:
        name, field, _, _, observation = spec
        points = [row for row in data['plot_data'] if row['Plot'] == name]
        metric_comparisons = [row for row in data['statistics'] if row['Metric'] == field]
        comparisons = [] if name == 'Nuclei_count_all' else metric_comparisons
        # Count overviews share limits, including extremes excluded from analysis.
        values = [row['Value'] for row in data['plot_data'] if row['Metric'] == field]
        low, high = (min(values), max(values)) if values else (0, 1)
        # Annotation spacing must also cover a zero-based axis when observations are nearly constant.
        span = max(high - low, high - min(0, low), abs(high) * 0.15) or 1
        levels = palette.bracket_height(panels, metric_comparisons)
        limits = min(0, low - span * 0.05), high + span * (0.2 + levels * 0.11)
        note = plot_note(data, name, observation, comparisons)
        path = folder / (name + ('.pdf' if plot_format == 'pdf' else '.png'))
        preview = render_figure(data, spec, panels, points, comparisons, limits, high, span, note, path, plot_format)
        if preview is not None:
            data['plot_previews'][name] = preview
        groups = {group for p in panels for group in p['groups']}
        count = sum(row['Group'] in groups for row in points)
        plots.append({'Plot': name, 'Metric': field, 'Observation': observation, 'Points': count,
                      'View': 'overview', 'Panels': ', '.join(p['id'] for p in panels),
                      'Population': 'before_filter' if name == 'Nuclei_count_all' else 'retained',
                      'Y_min': limits[0], 'Y_max': limits[1],
                      'Rendered_points': count if observation == 'image' else 0,
                      'File': str(path.relative_to(folder.parent)),
                      'PNG_file': str(path.with_suffix('.png').relative_to(folder.parent)) if plot_format != 'pdf' else '',
                      'PDF_file': str(path.with_suffix('.pdf').relative_to(folder.parent)) if plot_format != 'png' else '',
                      'Caption': note, 'Display_caption': short_plot_note(data, observation, field, name),
                      'Font': plot_font(), 'PNG_DPI': PNG_DPI if plot_format != 'pdf' else None})
        if progress:
            progress.advance(name)
    data['plots'] = plots
    return data
