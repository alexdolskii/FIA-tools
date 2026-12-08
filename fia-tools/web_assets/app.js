/* Offline FIA explorer. Source measurements remain immutable. */
'use strict';
const $ = id => document.getElementById(id);
const state = {
  run: null,
  table: [],
  columns: [],
  page: 0,
  sort: null,
  direction: 1,
  chartPage: 0,
  load: 0,
  tableLoad: 0
};
const C = window.FIA_DATA.catalog;
const svgNS = 'http://www.w3.org/2000/svg';

function el(tag, text, cls) {
  const n = document.createElement(tag);
  if (text !== undefined) n.textContent = text;
  if (cls) n.className = cls;
  return n;
}

function button(text, fn, cls) {
  const b = el('button', text, cls);
  b.type = 'button';
  b.onclick = fn;
  return b;
}

function clear(id) {
  const n = typeof id === 'string' ? $(id) : id;
  n.replaceChildren();
  return n;
}

function message(text) {
  $('status').textContent = text;
}

function svg(tag, attrs, text) {
  const n = document.createElementNS(svgNS, tag);
  for (const [k, v] of Object.entries(attrs || {})) n.setAttribute(k, v);
  if (text !== undefined) n.textContent = text;
  return n;
}

function loadData(file, key) {
  if (Object.hasOwn(window.FIA_DATA, key)) return Promise.resolve(window.FIA_DATA[key]);
  return new Promise((resolve, reject) => {
    const script = el('script');
    script.dataset.fiaLoad = '1';
    script.src = file;
    script.onload = () => {
      if (Object.hasOwn(window.FIA_DATA, key)) resolve(window.FIA_DATA[key]);
      else reject(Error('Missing data: ' + key));
    };
    script.onerror = () => reject(Error('Could not load ' + file + '. Keep the entire report folder together.'));
    document.head.append(script);
  });
}

function download(blob, filename) {
  const a = el('a');
  const url = URL.createObjectURL(blob);
  a.href = url;
  a.download = filename;
  a.click();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}

function options(select, values) {
  select.replaceChildren();
  for (const [value, label] of values) {
    const o = el('option', label);
    o.value = value;
    select.append(o);
  }
}

function identity(row) {
  return row.Mask_name || row.Mask_file || row.Image_name || row['Image Key'] || row.Image_key || '';
}

function number(x) {
  return x !== '' && x != null && Number.isFinite(Number(x)) ? Number(x) : null;
}

function format(x) {
  const n = number(x);
  return n === null ? String(x ?? '') : n.toLocaleString('en-US', {
    maximumSignificantDigits: 6
  });
}

function recordDetails(parent, record) {
  const table = el('table');
  for (const [k, v] of Object.entries(record)) {
    if (k.startsWith('_')) continue;
    const tr = el('tr');
    tr.append(el('th', k), el('td', typeof v === 'object' ? JSON.stringify(v) : String(v ?? '')));
    table.append(tr);
  }
  parent.append(table);
}

function imageRecord(row) {
  const run = state.run;
  const exact = run.images[identity(row)];
  if (exact) return exact;
  const choices = Object.values(run.images).filter(x => row.Image_name && x.image === row.Image_name);
  return choices.length === 1 ? choices[0] : null;
}

function assetFor(file) {
  return file && file.asset ? C.assets[file.asset] : null;
}

function firstPreview(image) {
  for (const file of image.files) {
    const a = assetFor(file);
    if (a?.preview && /projection|SUM32/i.test(file.label)) return a;
  }
  for (const file of image.files) {
    const a = assetFor(file);
    if (a?.preview) return a;
  }
  return null;
}
async function chooseRun(id) {
  const token = ++state.load;
  message('Loading run…');
  try {
    const entry = C.runs.find(r => r.id === id);
    const run = await loadData(entry.file, id);
    if (token !== state.load) return;
    state.run = run;
    state.wellStyles = new Map((run.documents['plot_style.json']?.wells || []).map(w => [w.Group + '|' + w.Well, w.Marker]));
    state.chartPage = 0;
    $('run-select').value = id;
    clear('selection');
    clear('run-heading').append(el('h3', run.name), el('p', run.kind + ' · ' + run.status));
    for (const warning of run.warnings.slice(0, 12)) $('run-heading').append(el('p', warning, 'warning'));
    if (run.warnings.length > 12) $('run-heading').append(el('p', `${run.warnings.length} warnings; see Methods & provenance.`));
    drawPlate();
    drawQC();
    options($('plot-select'), run.plots.map((p, i) => [i, `${p.plot} · ${p.observation}`]));
    drawCharts();
    drawGalleries();
    options($('table-select'), Object.keys(run.tables).map(t => [t, `${t} (${run.tables[t].count.toLocaleString()} rows)`]));
    await chooseTable(['Images', 'Nuclei_Images', 'Nuclear_Intensity_Images'].find(t => run.tables[t]) || $('table-select').value);
    drawMethods();
    message('Ready · ' + C.status);
  } catch (e) {
    message(e.message);
  }
}

function drawQC() {
  const target = clear('quality'),
    run = state.run;
  const all = Object.values(run.images),
    included = all.filter(x => !x.excluded),
    excluded = all.filter(x => x.excluded);
  const values = [
    ['Unique image records', all.length],
    ['Recorded retained/measured images', included.length],
    ['Recorded exclusions/failures', excluded.length],
    ['Wells in retained records', new Set(included.map(x => x.well).filter(Boolean)).size]
  ];
  recordDetails(target, Object.fromEntries(values));
  target.append(el('p', 'Counts describe this run only. Missing staining, processing failure and report-filter exclusions are distinct; see the original filter/exclusion tables. Unknown historical exclusions cannot be reconstructed.', 'muted'));
  target.append(el('p', 'Statistics unit: ' + (run.metadata.Requested_statistics_unit || run.metadata.Statistics_unit || 'not recorded') + ' · Min nuclei: ' + (run.metadata.Min_nuclei ?? 'not a report filter')));
  for (const title of ['Image_Filter_Summary', 'Excluded_Images', 'Processing_Exclusions', 'Failed_Images'])
    if (run.tables[title]) target.append(button(title + ' (' + run.tables[title].count + ')', async () => {
      await chooseTable(title);
      $('tables').scrollIntoView();
    }, 'secondary'));
}

function drawPlate() {
  const target = clear('plate-view');
  const wells = state.run.design.Wells;
  if (!wells) {
    target.append(el('p', 'No plate snapshot available for this run.'));
    return;
  }
  const table = el('table', undefined, 'plate');
  const header = el('tr');
  header.append(el('th', ''));
  for (let c = 1; c <= 12; c++) header.append(el('th', String(c)));
  table.append(header);
  for (const r of 'ABCDEFGH') {
    const tr = el('tr');
    tr.append(el('th', r));
    for (let c = 1; c <= 12; c++) {
      const well = r + String(c).padStart(2, '0'),
        w = wells[well],
        td = el('td');
      if (w) {
        const b = button(well + ' ' + w.condition, async () => {
          await findImages(well);
        });
        b.title = (w.channels || []).map((ch, i) => `C${i+1}: ${ch?ch.method+': '+ch.name:'Absent'}`).join('\n');
        if (w.control) b.className = 'control';
        if (/^[0-9A-F]{6}$/i.test(w.block || '')) b.style.background = '#' + w.block;
        td.append(b);
      }
      tr.append(td);
    }
    table.append(tr);
  }
  target.append(table, el('p', 'Hover over a well for channel assignments. Bold borders identify recorded controls.', 'muted'));
}
async function findImages(well) {
  const title = ['Images', 'Nuclei_Images', 'Nuclear_Intensity_Images', 'all_results_with_coloc_universal'].find(t => state.run.tables[t]) || Object.keys(state.run.tables)[0];
  if (!title) return;
  await chooseTable(title);
  $('filter-column').value = state.columns.includes('Well') ? 'Well' : '';
  $('filter-value').value = well;
  renderTable();
  $('tables').scrollIntoView();
}

function markerPath(symbol, x, y, size = 4) {
  const polygon = points => 'M' + points.map(([a, b]) => `${x+a*size},${y+b*size}`).join('L') + 'Z';
  const regular = (n, offset = -Math.PI / 2) => polygon(Array.from({
    length: n
  }, (_, i) => [Math.cos(offset + i * 2 * Math.PI / n), Math.sin(offset + i * 2 * Math.PI / n)]));
  switch (symbol) {
    case 's':
      return polygon([
        [-1, -1],
        [1, -1],
        [1, 1],
        [-1, 1]
      ]);
    case '^':
      return polygon([
        [0, -1.2],
        [1.2, 1],
        [-1.2, 1]
      ]);
    case 'v':
      return polygon([
        [0, 1.2],
        [1.2, -1],
        [-1.2, -1]
      ]);
    case '<':
      return polygon([
        [-1.2, 0],
        [1, 1.2],
        [1, -1.2]
      ]);
    case '>':
      return polygon([
        [1.2, 0],
        [-1, 1.2],
        [-1, -1.2]
      ]);
    case 'D':
      return polygon([
        [0, -1.3],
        [1.1, 0],
        [0, 1.3],
        [-1.1, 0]
      ]);
    case 'P':
      return polygon([
        [-.35, -1],
        [.35, -1],
        [.35, -.35],
        [1, -.35],
        [1, .35],
        [.35, .35],
        [.35, 1],
        [-.35, 1],
        [-.35, .35],
        [-1, .35],
        [-1, -.35],
        [-.35, -.35]
      ]);
    case 'X':
      return polygon([
        [-1, -.6],
        [-.6, -1],
        [0, -.4],
        [.6, -1],
        [1, -.6],
        [.4, 0],
        [1, .6],
        [.6, 1],
        [0, .4],
        [-.6, 1],
        [-1, .6],
        [-.4, 0]
      ]);
    case 'h':
      return regular(6);
    case 'p':
      return regular(5);
    case '*':
      return polygon(Array.from({
        length: 10
      }, (_, i) => {
        const a = -Math.PI / 2 + i * Math.PI / 5,
          r = i % 2 ? .45 : 1.2;
        return [r * Math.cos(a), r * Math.sin(a)];
      }));
    default:
      return null;
  }
}

function drawCharts() {
  const container = clear('charts');
  clear('plot-pages');
  const run = state.run;
  const plot = run.plots[Number($('plot-select').value)];
  if (!plot) {
    container.append(el('p', 'No saved plot data for this run. Existing measurements and masks are available below; no new Foci graphs or statistics are generated.'));
    $('plot-caption').textContent = '';
    return;
  }
  $('plot-caption').textContent = plot.info.Caption || plot.info.Display_caption || plot.metric;
  container.className = 'dynamic plots';
  const layout = plot.panels.every(p => p.layout_row != null);
  if (layout) {
    const cols = [...new Set(plot.panels.flatMap(p => [Number(p.layout_column), Number(p.layout_end_column) + 1]))].sort((a, b) => a - b);
    container.style.gridTemplateColumns = `repeat(${cols.length-1},minmax(0,1fr))`;
  } else container.style.gridTemplateColumns = '1fr';
  const explore = $('explore').checked;
  let total = 0;
  for (const p of plot.panels)
    for (const g of p.conditions) total += g.indices.length;
  const pageSize = 2000,
    pages = Math.max(1, Math.ceil(total / pageSize));
  state.chartPage = Math.min(state.chartPage, pages - 1);
  let observationIndex = 0;
  for (const panel of plot.panels) {
    const section = el('div', undefined, 'chart');
    if (layout) {
      const cols = [...new Set(plot.panels.flatMap(p => [Number(p.layout_column), Number(p.layout_end_column) + 1]))].sort((a, b) => a - b);
      const rs = [...new Set(plot.panels.map(p => Number(p.layout_row)))].sort((a, b) => a - b);
      section.style.gridColumn = `${cols.indexOf(Number(panel.layout_column))+1}/${cols.indexOf(Number(panel.layout_end_column)+1)+1}`;
      section.style.gridRow = String(rs.indexOf(Number(panel.layout_row)) + 1);
    }
    section.append(el('h3', panel.title || panel.id));
    const width = Math.max(640, panel.conditions.length * 140),
      height = 510,
      top = 45,
      bottom = 365,
      left = 75,
      right = width - 25;
    const values = panel.conditions.filter(c => c.shape.n).flatMap(c => [c.shape.low, c.shape.high]);
    let low = number(plot.info.Y_min) ?? Math.min(0, ...values),
      high = number(plot.info.Y_max) ?? Math.max(1, ...values);
    if (high <= low) high = low + 1;
    const y = v => bottom - (v - low) / (high - low) * (bottom - top),
      step = (right - left) / Math.max(1, panel.conditions.length),
      x = i => left + step * (i + .5);
    const chart = svg('svg', {
      viewBox: `0 0 ${width} ${height}`,
      role: 'img',
      'aria-label': plot.plot + ' ' + panel.title
    });
    chart.append(svg('rect', {
      width,
      height,
      fill: 'white'
    }));
    for (let k = 0; k <= 5; k++) {
      const v = low + (high - low) * k / 5,
        yy = y(v);
      chart.append(svg('line', {
        x1: left,
        y1: yy,
        x2: right,
        y2: yy,
        stroke: '#e5e9e7'
      }), svg('text', {
        x: left - 8,
        y: yy + 4,
        'text-anchor': 'end',
        'font-size': 12
      }, format(v)));
    }
    chart.append(svg('text', {
      x: 15,
      y: 25,
      'font-size': 12
    }, plot.metric));
    let position = 0, previousRow;
    for (const block of panel.blocks || []) {
      if (position && previousRow !== block.row) {
        const divider = x(position - 0.5);
        chart.append(svg('line', {
          x1: divider, x2: divider, y1: top, y2: bottom, stroke: '#CBD5E1'
        }));
      }
      position += block.groups.length;
      previousRow = block.row;
    }
    panel.conditions.forEach((group, gi) => {
      const center = x(gi),
        s = group.shape;
      const boxwidth = step * (plot.observation === 'image' ? .5 : .16);
      if (s.density) {
        const poly = [...s.density.map(([dx, v]) => [center + dx * step, y(v)]), ...s.density.slice().reverse().map(([dx, v]) => [center - dx * step, y(v)])];
        chart.append(svg('polygon', {
          points: poly.map(p => p.join(',')).join(' '),
          fill: group.color,
          stroke: '#111314'
        }));
      }
      if (s.n) {
        if (plot.observation !== 'image') chart.append(svg('line', {
          x1: center,
          x2: center,
          y1: y(s.low),
          y2: y(s.high),
          stroke: '#111314',
          'stroke-width': .7
        }));
        if (s.box) {
          chart.append(svg('line', {
            x1: center,
            x2: center,
            y1: y(s.whislo),
            y2: y(s.whishi),
            stroke: '#111314'
          }));
          for (const q of [s.whislo, s.whishi]) chart.append(svg('line', {
            x1: center - boxwidth / 4,
            x2: center + boxwidth / 4,
            y1: y(q),
            y2: y(q),
            stroke: '#111314'
          }));
          chart.append(svg('rect', {
            x: center - boxwidth / 2,
            y: y(s.q3),
            width: boxwidth,
            height: Math.max(.1, y(s.q1) - y(s.q3)),
            fill: group.color,
            stroke: plot.observation === 'image' ? '#111314' : group.median
          }), svg('line', {
            x1: center - boxwidth / 2,
            x2: center + boxwidth / 2,
            y1: y(s.med),
            y2: y(s.med),
            stroke: group.median,
            'stroke-width': 2
          }));
        } else if (plot.observation !== 'image') chart.append(svg('line', {
          x1: center - step * .15,
          x2: center + step * .15,
          y1: y(s.med),
          y2: y(s.med),
          stroke: group.color,
          'stroke-width': 4
        }));
      }
      for (const index of group.indices) {
        const row = run.plot_data[index],
          ordinal = observationIndex++;
        if (plot.observation !== 'image' && (!explore || Math.floor(ordinal / pageSize) !== state.chartPage)) continue;
        const offset = number(row.X_offset) ?? (((index * 2654435761 >>> 0) / 4294967295) - .5) * .34;
        const xx = center + offset * step,
          yy = y(Number(row.Value)),
          symbol = row.Marker || state.wellStyles.get(row.Group + '|' + row.Well) || 'o';
        let point;
        if (symbol.startsWith('$')) point = svg('text', {
          x: xx,
          y: yy + 4,
          'text-anchor': 'middle',
          'font-size': 11,
          fill: row.Point_edgecolor || '#111314'
        }, symbol.replaceAll('$', ''));
        else {
          const path = markerPath(symbol, xx, yy);
          point = path ? svg('path', {
            d: path
          }) : svg('circle', {
            cx: xx,
            cy: yy,
            r: 3.8
          });
          point.setAttribute('fill', row.Point_facecolor || '#D0D0D0');
          point.setAttribute('stroke', row.Point_edgecolor || '#111314');
        }
        point.classList.add('observation');
        point.setAttribute('tabindex', '0');
        point.setAttribute('data-index', index);
        point.append(svg('title', {}, `${row.Group} | ${row.Well} | ${row.Image_name} | ${row.Nucleus_ID||row.Object_ID||''}\n${row.Metric}: ${row.Value}`));
        point.onclick = () => selectObservation(row);
        point.onkeydown = e => {
          if (e.key === 'Enter') selectObservation(row);
        };
        chart.append(point);
      }
      const words = group.label.match(/.{1,19}(?:\s|$)|.{1,19}/g) || [group.label];
      words.slice(0, 4).forEach((text, j) => chart.append(svg('text', {
        x: center,
        y: bottom + 22 + j * 14,
        'text-anchor': 'middle',
        'font-size': 12
      }, text.trim())));
      chart.append(svg('text', {
        x: center,
        y: bottom + 90,
        'text-anchor': 'middle',
        'font-size': 11
      }, `n=${s.n} ${plot.observation==='nucleus'?'nuclei':plot.observation+'s'}`), svg('text', {
        x: center,
        y: bottom + 106,
        'text-anchor': 'middle',
        'font-size': 11
      }, `${group.images} images · ${group.wells} wells`));
    });
    panel.comparisons.forEach((comparison, i) => {
      const a = panel.conditions.findIndex(c => c.group === comparison.Control),
        b = panel.conditions.findIndex(c => c.group === comparison.Treatment);
      if (a < 0 || b < 0) return;
      const dataHigh = Math.max(0, ...values),
        dataLow = Math.min(0, ...values),
        span = dataHigh - dataLow || 1;
      const level = panel.bracket_levels?.[i] ?? i;
      const yy = y(dataHigh + span * (.085 + level * .12)),
        p = number(comparison.P_Holm);
      const label = comparison.Status !== 'TESTED' || p === null ? 'Not tested' : p < .0001 ? '****' : p < .001 ? '***' : p < .01 ? '**' : p < .05 ? '*' : 'ns';
      const bracket = svg('path', {
        d: `M${x(a)},${yy+5}V${yy}H${x(b)}V${yy+5}`,
        stroke: '#52645d',
        fill: 'none'
      });
      bracket.append(svg('title', {}, JSON.stringify(comparison)));
      chart.append(bracket, svg('text', {
        x: (x(a) + x(b)) / 2,
        y: yy - 3,
        'text-anchor': 'middle',
        'font-size': 12
      }, label));
    });
    chart.append(svg('title', {}, panel.conditions.map(c => c.group).join(' | ')));
    section.append(chart);
    const original = run.downloads.filter(d => d.name === plot.plot + '.pdf' || d.name === plot.plot + '.png');
    for (const d of original) {
      const a = el('a', 'Original ' + d.name);
      a.href = d.file;
      a.download = '';
      section.append(a);
    }
    const zoom = button('Zoom +', () => {
      chart.style.width = (parseFloat(chart.style.width) || 100) * 1.25 + '%';
    }, 'secondary');
    section.append(zoom, button('Reset zoom', () => {
      chart.style.width = '100%';
    }, 'secondary'));
    container.append(section);
  }
  if (plot.observation !== 'image' && explore) {
    const target = $('plot-pages');
    target.append(el('p', `Observation display page ${state.chartPage+1}/${pages}; up to ${pageSize} points per page. All ${total.toLocaleString()} observations contribute to distributions; all remain searchable in tables.`));
    const prev = button('Previous points', () => {
      state.chartPage--;
      drawCharts();
    });
    prev.disabled = state.chartPage === 0;
    const next = button('Next points', () => {
      state.chartPage++;
      drawCharts();
    });
    next.disabled = state.chartPage === pages - 1;
    target.append(prev, next);
  }
  container.append(el('p', 'Saved statistical results apply to the original report population. Point selection and table search do not change tests.', 'stats-note'));
}

function drawGalleries() {
  const target = clear('galleries');
  for (const gallery of state.run.galleries) {
    const details = el('details'),
      summary = el('summary', `${gallery.status} · ${gallery.group||'Unassigned'} · ${gallery.plot} (${gallery.images.length}/${gallery.total} images)`);
    details.append(summary);
    const grid = el('div', undefined, 'gallery-grid');
    for (const key of gallery.images) {
      const image = state.run.images[key];
      if (!image) continue;
      const b = button(image.image, () => selectObservation(image.metadata), 'example'),
        preview = firstPreview(image);
      if (preview) {
        const img = el('img');
        img.src = preview.preview;
        img.loading = 'lazy';
        img.alt = image.image;
        b.prepend(img);
      }
      grid.append(b);
    }
    details.append(grid);
    target.append(details);
  }
}
async function chooseTable(title) {
  if (!title || !state.run.tables[title]) {
    state.tableLoad++;
    state.table = [];
    state.columns = [];
    state.page = 0;
    state.sort = null;
    options($('filter-column'), [
      ['', 'All columns']
    ]);
    $('download-csv').removeAttribute('href');
    renderTable();
    return;
  }
  const token = ++state.tableLoad,
    run = state.run;
  message('Loading table…');
  $('table-select').value = title;
  const table = run.tables[title];
  const data = [];
  try {
    for (const chunk of table.chunks) {
      const values = await loadData(chunk.file, chunk.key);
      data.push(...values);
    }
    if (token !== state.tableLoad || state.run !== run) return;
    state.table = data;
    state.columns = table.columns;
    state.page = 0;
    state.sort = null;
    options($('filter-column'), [
      ['', 'All columns'], ...table.columns.map(x => [x, x])
    ]);
    $('download-csv').href = table.csv;
    $('search').value = '';
    $('filter-value').value = '';
    renderTable();
    message('Ready');
  } catch (e) {
    message(e.message);
  }
}

function renderTable() {
  const term = $('search').value.toLocaleLowerCase(),
    column = state.columns.indexOf($('filter-column').value),
    specific = $('filter-value').value.toLocaleLowerCase();
  let filtered = state.table.filter(r => (!term || r.some(v => String(v).toLocaleLowerCase().includes(term))) && (!specific || (column < 0 ? r.some(v => String(v).toLocaleLowerCase().includes(specific)) : String(r[column]).toLocaleLowerCase().includes(specific))));
  if (state.sort !== null) {
    const c = state.sort;
    filtered = filtered.slice().sort((a, b) => {
      const x = number(a[c]),
        y = number(b[c]);
      return state.direction * (x !== null && y !== null ? x - y : String(a[c]).localeCompare(String(b[c])));
    });
  }
  const pages = Math.max(1, Math.ceil(filtered.length / 100));
  state.page = Math.max(0, Math.min(state.page, pages - 1));
  $('table-count').textContent = `${filtered.length.toLocaleString()} of ${state.table.length.toLocaleString()} rows · page ${state.page+1}/${pages}. Click a row to inspect its source. Source CSV retains full precision.`;
  const controls = clear('table-pages');
  const prev = button('Previous', () => {
    state.page--;
    renderTable();
  });
  prev.disabled = state.page === 0;
  const next = button('Next', () => {
    state.page++;
    renderTable();
  });
  next.disabled = state.page === pages - 1;
  controls.append(prev, next);
  const table = el('table'),
    head = el('tr');
  state.columns.forEach((c, i) => {
    const th = el('th', c);
    th.onclick = () => {
      state.direction = state.sort === i ? -state.direction : 1;
      state.sort = i;
      renderTable();
    };
    head.append(th);
  });
  table.append(head);
  for (const row of filtered.slice(state.page * 100, (state.page + 1) * 100)) {
    const tr = el('tr');
    tr.dataset.select = '1';
    for (const value of row) tr.append(el('td', String(value ?? '')));
    tr.onclick = () => selectObservation(Object.fromEntries(state.columns.map((c, i) => [c, row[i]])));
    table.append(tr);
  }
  clear('table-view').append(table);
}
async function selectObservation(row) {
  const target = clear('selection');
  target.append(el('h3', row.Image_name || row['Image Key'] || row.Well || 'Table record'));
  const image = imageRecord(row);
  if (!image) {
    if (row.Well) {
      target.append(el('p', 'This record represents a well or aggregate. Choose one of its contributing images.'));
      for (const value of Object.values(state.run.images).filter(x => x.well === row.Well && !x.excluded)) target.append(button(value.image, () => selectObservation(value.metadata), 'secondary'));
    } else target.append(el('p', 'No unambiguous image association is available. The source record is preserved.', 'warning'));
    recordDetails(target, row);
    return;
  }
  target.append(el('p', `${image.group} · ${image.well} · ${image.excluded?'EXCLUDED':'Recorded observation'}`));
  for (const warning of image.warnings) target.append(el('p', warning, 'warning'));
  const files = image.files.filter(f => assetFor(f)?.preview);
  if (files.length) {
    const select = el('select');
    options(select, files.map((f, i) => [i, f.label]));
    target.append(el('label', 'Saved projection / mask / IDs'), select);
    const check = el('input');
    check.type = 'checkbox';
    const label = el('label', ' Show mask boundaries');
    label.prepend(check);
    target.append(label);
    const zoom = el('input');
    zoom.type = 'range';
    zoom.min = 100;
    zoom.max = 400;
    zoom.value = 100;
    zoom.setAttribute('aria-label', 'Image zoom');
    target.append(zoom);
    const scroll = el('div', undefined, 'viewer-scroll'),
      layer = el('div', undefined, 'viewer-layer'),
      picture = el('img'),
      overlay = svg('svg');
    layer.append(picture, overlay);
    scroll.append(layer);
    target.append(scroll);
    const range = el('p', undefined, 'muted');
    target.append(range);
    let drawToken = 0;
    async function draw() {
      const token = ++drawToken,
        selected = files[Number(select.value)],
        asset = assetFor(selected);
      picture.src = asset.preview;
      picture.alt = selected.label;
      overlay.replaceChildren();
      overlay.setAttribute('viewBox', `0 0 ${asset.width} ${asset.height}`);
      range.textContent = `${asset.width} × ${asset.height} · source ${asset.dtype}` + (asset.display_range ? ` · linear display [${asset.display_range.join(', ')}]` : ' · display labels/mask');
      const object = row.Object_ID,
        nucleus = row.Nucleus_ID;
      const ids = files.find(f => object ? /Object IDs/.test(f.label) : /Nucleus IDs/.test(f.label));
      const idAsset = assetFor(ids);
      if (idAsset?.contours && idAsset.width === asset.width && idAsset.height === asset.height) {
        const contours = await loadData(idAsset.contours, 'contour:' + idAsset.id);
        if (token !== drawToken) return;
        for (const [key, paths] of Object.entries(contours)) {
          const active = String(object || nucleus || '') === key;
          if (!check.checked && !active) continue;
          for (const line of paths) overlay.append(svg('polyline', {
            points: line.map(p => p.join(',')).join(' '),
            fill: 'none',
            stroke: active ? '#F37420' : '#6FB5A8',
            'stroke-width': active ? 2.5 : 1,
            'vector-effect': 'non-scaling-stroke'
          }));
        }
      } else if (object || nucleus) {
        range.textContent += ' · exact boundary unavailable; use the numbered image/ID map';
      }
    }
    select.onchange = () => draw().catch(e => message(e.message));
    check.onchange = select.onchange;
    zoom.oninput = () => {
      layer.style.width = zoom.value + '%';
    };
    const projection = files.findIndex(f => /projection|SUM32/.test(f.label));
    if (projection >= 0) select.value = String(projection);
    await draw();
  } else target.append(el('p', 'Preview unavailable; inspect the recorded paths below.', 'warning'));
  const sources = el('details');
  sources.append(el('summary', 'Source files and paths'));
  for (const file of [{
      label: 'Original source',
      source: image.source
    }, ...image.files]) {
    sources.append(el('strong', file.label), el('p', file.source || 'Unavailable', 'file-path'));
    if (file.source) sources.append(button('Copy path', async () => {
      try {
        await navigator.clipboard.writeText(file.source);
        message('Path copied');
      } catch (e) {
        message('Select and copy the displayed path.');
      }
    }, 'secondary'));
    const a = assetFor(file);
    if (a?.error) sources.append(el('p', a.error, 'warning'));
  }
  target.append(sources);
  const details = el('details');
  details.open = true;
  details.append(el('summary', 'Selected measurements'));
  recordDetails(details, row);
  target.append(details);
}

function drawMethods() {
  const target = clear('details');
  const metadata = el('details');
  metadata.open = true;
  metadata.append(el('summary', 'Recorded parameters'));
  recordDetails(metadata, state.run.metadata);
  target.append(metadata);
  const warnings = el('details');
  warnings.append(el('summary', `Warnings (${state.run.warnings.length})`));
  for (const w of state.run.warnings) warnings.append(el('p', w, 'warning'));
  target.append(warnings);
  const files = el('details');
  files.append(el('summary', 'Original graphs, workbooks and metadata'));
  for (const item of state.run.downloads) {
    const a = el('a', item.name);
    a.href = item.file;
    a.download = '';
    files.append(a, el('br'));
  }
  target.append(files);
}

function saveAnnotation() {
  const annotation = {
    text: $('annotation').value,
    updated: new Date().toISOString()
  };
  const copy = document.documentElement.cloneNode(true);
  copy.querySelector('#annotation-data').textContent = JSON.stringify(annotation).replace(/</g, '\\u003c').replace(/&/g, '\\u0026');
  copy.querySelectorAll('[data-fia-load]').forEach(n => n.remove());
  copy.querySelectorAll('.dynamic').forEach(n => n.replaceChildren());
  copy.querySelectorAll('select').forEach(n => n.replaceChildren());
  copy.querySelector('#annotation').textContent = '';
  copy.querySelector('#status').textContent = '';
  const html = '<!doctype html>\n' + copy.outerHTML;
  download(new Blob([html], {
    type: 'text/html;charset=utf-8'
  }), 'index_annotated_' + new Date().toISOString().replace(/[:.]/g, '-') + '.html');
  $('note-status').textContent = 'Export requested. Save the HTML beside index.html to retain resource links.';
}

function start() {
  if (!C) {
    message('Catalog missing. Keep the full report folder together.');
    return;
  }
  $('title').textContent = C.experiment;
  document.title = C.experiment + ' — FIA report';
  const cards = el('div', undefined, 'cards');
  for (const [value, label] of [
      [C.unique_wells, 'unique observed wells'],
      [C.unique_images, 'resolved source images'],
      [C.runs.length, 'saved runs']
    ]) {
    const card = el('div', undefined, 'card');
    card.append(el('strong', String(value)), el('span', label));
    cards.append(card);
  }
  clear('summary').append(cards, el('p', `Generated ${C.created} · FIA web report ${C.version} · ${C.status}`), el('p', C.root, 'file-path'));
  if (C.warnings.length) {
    const warnings = el('details');
    warnings.append(el('summary', `${C.warnings.length} build/source warnings (see manifest for full list)`));
    for (const w of C.warnings.slice(0, 50)) warnings.append(el('p', w, 'warning'));
    $('summary').append(warnings);
  }
  const notes = JSON.parse($('annotation-data').textContent);
  $('annotation').value = notes.text || '';
  $('note-status').textContent = notes.updated ? 'Saved revision: ' + notes.updated : '';
  $('annotation').oninput = () => {
    $('note-status').textContent = 'Unsaved changes';
  };
  $('save-note').onclick = saveAnnotation;
  options($('run-select'), C.runs.map(r => [r.id, `${r.kind} · ${r.name}`]));
  for (const r of C.runs) {
    const b = button(`${r.kind} · ${r.name}`, () => chooseRun(r.id), 'secondary run-item');
    $('run-list').append(b);
  }
  $('run-select').onchange = () => chooseRun($('run-select').value);
  $('plot-select').onchange = () => {
    state.chartPage = 0;
    drawCharts();
  };
  $('explore').onchange = drawCharts;
  $('table-select').onchange = () => chooseTable($('table-select').value);
  for (const id of ['search', 'filter-value']) $(id).oninput = () => {
    state.page = 0;
    renderTable();
  };
  $('filter-column').onchange = renderTable;
  $('clear-filter').onclick = () => {
    $('search').value = '';
    $('filter-value').value = '';
    renderTable();
  };
  const first = C.runs.find(r => r.plots) || C.runs[0];
  if (first) chooseRun(first.id);
}
start();
