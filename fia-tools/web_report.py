"""Build one portable, offline web report per experiment from existing FIA outputs."""

import csv
import json
import logging
import platform
import shutil
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from uuid import uuid4

import numpy as np
import tifffile
from skimage.measure import find_contours

from web_report_data import (VERSION, REPORT_PREFIX, Assets, digest, discover, identity,
                             load_run, name, numeric, read_json, resolve_image, rows, uid, write_js)
from web_report_plots import charts

ASSET_DIR = Path(__file__).with_name('web_assets')
PAGE_SIZE = 5000


def now():
    return datetime.now(timezone.utc).isoformat()


def progress(done, total, phase):
    print(f'\r{phase} | {done}/{total} ({100 * done / max(1, total):.1f}%)', end='', flush=True)
    if done == total:
        print()


def table_images(run):
    """Recover image metadata even for excluded observations from archived inputs."""
    candidates = []
    priority = ('Images_before_filter', 'Nuclei_Images', 'Nuclear_Intensity_Images', 'Images',
                'FIA_Marker_Intensity_Images', 'Excluded_Images', 'Processing_Exclusions', 'Failed_Images')
    for title in priority:
        for row in rows(run, title):
            candidates.append((row, title))
    # Nucleus tables contain ID-map paths not repeated in per-image summaries.
    for title in ('Nuclei', 'Nuclei_Morphology', 'Nuclear_Intensity', 'FIA_Marker_Intensity_Nuclei',
                  'all_results_with_coloc_universal'):
        seen = set()
        for row in rows(run, title):
            key = identity(row)
            if key not in seen:
                shared = {k: v for k, v in row.items() if k in ('Dataset_path', 'Image Key', 'Image_key', 'Image_name', 'Mask_name', 'Mask_file', 'Source_file', 'Well', 'Group', 'Run_ID', 'Nuclei_run_ID', 'Label_map', 'ID_map', 'Numbered_image', 'Marker_image') or k.endswith('_Intensity_run_ID')}
                candidates.append((shared, title))
                seen.add(key)
    merged = {}
    for row, title in candidates:
        key = identity(row)
        if not key:
            continue
        value = merged.setdefault(key, {})
        value.update({k: v for k, v in row.items() if v not in ('', None)})
        value['_excluded'] = value.get('_excluded', False) or title in ('Excluded_Images', 'Processing_Exclusions', 'Failed_Images') or str(row.get('Status', '')).lower() in ('failed', 'error', 'excluded')
        value['_exclusion_table'] = title if title in ('Excluded_Images', 'Processing_Exclusions', 'Failed_Images') else value.get('_exclusion_table', '')
    return merged


def add_archived_links(run, records, all_runs):
    """Use the source run named in provenance, never the newest available run."""
    meta = run['metadata']
    source_names = {name(meta.get(k)) for k in ('Collection', 'Nuclei_run', 'Report_source', 'Nuclei_run_ID')}
    for table in rows(run, 'Source_Files'):
        source_names.add(name(str(table.get('Source', '')).replace('\\', '/').rsplit('/', 1)[0]))
    for other in all_runs:
        if other['name'] not in source_names or other is run:
            continue
        for key, archived in table_images(other).items():
            if key in records:
                records[key] = {**archived, **{k: v for k, v in records[key].items() if v not in ('', None)}}


def export_table(table, key, folder, output):
    table_dir = folder / uid(key)
    table_dir.mkdir()
    chunks = []
    # Columnar rows reduce repeated long field names while retaining every source value.
    for start in range(0, len(table['rows']), PAGE_SIZE):
        file = table_dir / f'{start // PAGE_SIZE}.js'
        chunk_key = f'{key}:{start // PAGE_SIZE}'
        values = [[r.get(c, '') for c in table['columns']] for r in table['rows'][start:start + PAGE_SIZE]]
        write_js(file, chunk_key, values)
        chunks.append({'key': chunk_key, 'file': file.relative_to(output).as_posix()})
    target = table_dir / table['path'].name
    if digest(table['path']) != table['sha256']:
        raise ValueError('Source changed after reading: ' + str(table['path']))
    shutil.copy2(table['path'], target)
    return {'columns': table['columns'], 'count': len(table['rows']), 'chunks': chunks,
            'csv': target.relative_to(output).as_posix()}


def export_contours(assets, output, logger):
    """Trace existing ID boundaries for display only; never relabel or measure."""
    from scipy.ndimage import find_objects
    folder = output / 'assets' / 'contours'
    folder.mkdir()
    for item in assets.items.values():
        if not item['categorical'] or item['status'] != 'AVAILABLE':
            continue
        try:
            a = assets.array(item)
            if a.ndim != 2 or not np.issubdtype(a.dtype, np.integer) or a.min() < 0:
                raise ValueError('ID map must be a nonnegative 2D integer array')
            # Compact temporary indices bound memory; exported keys remain original IDs.
            ids, inverse = np.unique(a, return_inverse=True)
            compact = (inverse.reshape(a.shape) + 1).astype(np.int32)
            compact[a == 0] = 0
            contours = {}
            for temporary_id, slices in enumerate(find_objects(compact), 1):
                object_id = int(ids[temporary_id - 1])
                if slices is None:
                    continue
                y, x = slices
                binary = np.pad(a[y, x] == object_id, 1)
                paths = find_contours(binary, .5)
                contours[str(object_id)] = [[[round(float(px + x.start - 1), 2), round(float(py + y.start - 1), 2)]
                                            for py, px in line] for line in paths]
            file = folder / (item['id'] + '.js')
            write_js(file, 'contour:' + item['id'], contours)
            item['contours'] = file.relative_to(output).as_posix()
        except Exception as error:
            logger.exception('CONTOUR_UNAVAILABLE | %s', item['source'])
            item['contour_warning'] = str(error)
            assets.failures.append(f'{item["source"]}: contour unavailable: {error}')


def archive_files(run, folder, output, source_manifest):
    links = []
    files = [p for p in run['path'].iterdir() if p.is_file() and p.suffix.lower() in ('.json', '.xlsx')]
    plots = run['path'] / 'Plots'
    if plots.is_dir():
        files += [p for p in plots.iterdir() if p.is_file() and p.suffix.lower() in ('.pdf', '.png', '.svg')]
    archive = folder / 'downloads'
    archive.mkdir()
    for file in sorted(files):
        expected = run.get('document_hashes', {}).get(file.name)
        if expected and digest(file) != expected:
            raise ValueError('Metadata changed after reading: ' + str(file))
        target = archive / (uid(file.relative_to(run['path'])) + '_' + file.name)
        shutil.copy2(file, target)
        source_manifest.append({'Source': str(file), 'SHA256': digest(file), 'Archived_copy': target.relative_to(output).as_posix()})
        links.append({'name': file.name, 'file': target.relative_to(output).as_posix()})
    return links


def galleries(run, records, seed):
    """Stable random ranking of distinct images; examples never select analysis data."""
    populations = {}
    plot_rows = rows(run, 'Plot_Data')
    if plot_rows:
        for row in plot_rows:
            if row.get('Plot') == 'Nuclei_count_all' or str(row.get('Used_for_analysis', '')).lower() == 'false':
                continue
            key = identity(row)
            populations.setdefault((row.get('Plot', ''), row.get('Group', ''), 'Included'), set()).add(key)
    else:
        for key, row in records.items():
            if not row.get('_excluded'):
                populations.setdefault(('Measurements (no report filter)', row.get('Group', ''), 'Measured'), set()).add(key)
    for key, row in records.items():
        if row.get('_excluded'):
            populations.setdefault(('Excluded observations', row.get('Group', ''), 'Excluded'), set()).add(key)
    return [{'plot': plot, 'group': group, 'status': status,
             'images': sorted(keys, key=lambda k: uid(f'{seed}|{run["id"]}|{plot}|{group}|{k}'))[:5], 'total': len(keys)}
            for (plot, group, status), keys in populations.items()]


def build(root, seed=0, preview=True):
    root = Path(root).expanduser().resolve()
    assay = root / 'fia_assay'
    if not assay.is_dir():
        raise ValueError(f'No fia_assay directory: {root}')
    output = assay / (REPORT_PREFIX + datetime.now().strftime('%Y%m%d_%H%M%S') + '_' + uuid4().hex[:8])
    output.mkdir()
    log = output / 'web_report.log'
    logger = logging.getLogger('fia.web.' + output.name)
    logger.setLevel(logging.INFO)
    handler = logging.FileHandler(log, encoding='utf-8')
    handler.setFormatter(logging.Formatter('%(asctime)s | %(levelname)s | %(message)s'))
    logger.addHandler(handler)
    logger.propagate = False
    started = time.monotonic()
    manifest = {'Schema_version': 1, 'Version': VERSION, 'Run_ID': output.name, 'Started_UTC': now(),
                'Status': 'RUNNING', 'Source': str(root), 'Seed': seed, 'Python': sys.version,
                'Platform': platform.platform(), 'Sources': [], 'Warnings': [], 'Output': str(output),
                'Policy': 'Read saved outputs only. No measurements, segmentation, exclusions or statistical tests are changed.'}
    (output / 'web_report_manifest.json').write_text(json.dumps(manifest, indent=2), encoding='utf-8')
    logger.info('START | %s', manifest)
    try:
        found = discover(root)
        if not found:
            raise ValueError('No saved FIA results found')
        all_runs = []
        for i, path in enumerate(found, 1):
            all_runs.append(load_run(path, logger))
            logger.info('RUN_DISCOVERED | %s', path)
            progress(i, len(found), 'Reading runs')
        shutil.copytree(ASSET_DIR, output / 'assets', dirs_exist_ok=True)
        folder = output / 'data'
        folder.mkdir()
        assets = Assets(root, output, logger)
        payloads, catalog, unique_images, unique_wells = [], [], set(), set()
        for index, run in enumerate(all_runs, 1):
            record_map = table_images(run)
            add_archived_links(run, record_map, all_runs)
            design = run['documents'].get('plate_design.json', {})
            for row in record_map.values():
                well = design.get('Wells', {}).get(row.get('Well', ''), {})
                row.setdefault('Group', well.get('condition', ''))
            images = {key: {**resolve_image(run, row, assets, all_runs), 'metadata': row,
                            'excluded': row.get('_excluded', False)} for key, row in record_map.items()}
            for value in images.values():
                if value['source']:
                    unique_images.add(name(value['source']))
                if value['well']:
                    unique_wells.add(value['well'])
            run_folder = folder / run['id']
            run_folder.mkdir()
            tables = {}
            for title, table in run['tables'].items():
                tables[title] = export_table(table, run['id'] + ':' + title, run_folder, output)
                manifest['Sources'].append({'Source': str(table['path']), 'SHA256': digest(table['path']), 'Archived_copy': tables[title]['csv']})
            warnings = list(run['warnings'])
            if run['status'] not in ('SUCCESS', 'COMPLETE', 'COMPLETED', 'SUCCESS_WITH_MISSING_INTENSITY'):
                warnings.append('Source status: ' + run['status'] + '. Available records are shown; missing data are not zeros.')
            for key, value in images.items():
                warnings.extend(f'{key}: {w}' for w in value['warnings'])
            # Invalid plot rows are disclosed, never silently omitted from the source table.
            invalid = sum(numeric(r.get('Value')) is None for r in rows(run, 'Plot_Data'))
            if invalid:
                warnings.append(f'{invalid} Plot_Data rows have missing/non-finite values; retained in the table, not drawn.')
            try:
                plot_models = charts(run)
            except Exception as error:
                logger.exception('INTERACTIVE_PLOTS_UNAVAILABLE | %s', run['name'])
                warnings.append('Interactive plot data could not be interpreted; original tables/graphs retained: ' + str(error))
                plot_models = []
            payload = {'id': run['id'], 'name': run['name'], 'kind': run['kind'], 'status': run['status'],
                       'metadata': run['metadata'], 'design': design, 'documents': run['documents'],
                       'images': images, 'tables': tables, 'warnings': warnings,
                       'plots': plot_models, 'plot_data': rows(run, 'Plot_Data'),
                       'galleries': galleries(run, record_map, seed),
                       'downloads': archive_files(run, run_folder, output, manifest['Sources'])}
            payloads.append(payload)
            catalog.append({'id': run['id'], 'name': run['name'], 'kind': run['kind'], 'status': run['status'],
                            'file': (run_folder / 'run.js').relative_to(output).as_posix(),
                            'images': len(images), 'plots': len(payload['plots']), 'warnings': len(warnings)})
            progress(index, len(all_runs), 'Preparing report')
        asset_data = assets.build(progress) if preview else {}
        if preview:
            export_contours(assets, output, logger)
            asset_data = {k: {field: value for field, value in a.items() if field not in ('path', 'categorical', 'binary')}
                          for k, a in assets.items.items()}
        for payload in payloads:
            write_js(folder / payload['id'] / 'run.js', payload['id'], payload)
        warnings = [f'{p["name"]}: {w}' for p in payloads for w in p['warnings']]
        warnings.extend(assets.failures)
        manifest['Warnings'] = warnings
        # Verify copied inputs did not change while the report was assembled.
        for item in manifest['Sources']:
            if digest(item['Source']) != item['SHA256'] or digest(output / item['Archived_copy']) != item['SHA256']:
                raise ValueError('Input changed during report assembly: ' + item['Source'])
        manifest.update(Status='COMPLETE_WITH_WARNINGS' if warnings else 'COMPLETE', Finished_UTC=now(),
                        Elapsed_seconds=round(time.monotonic() - started, 3), Runs=len(catalog),
                        Preview_images=len(asset_data), Unique_source_images=len(unique_images),
                        Unique_wells=len(unique_wells), Display_ranges=assets.ranges)
        summary = {'version': VERSION, 'id': output.name, 'experiment': root.name, 'created': now(),
                   'root': str(root), 'runs': catalog, 'assets': asset_data, 'warnings': warnings,
                   'unique_images': len(unique_images), 'unique_wells': len(unique_wells),
                   'status': manifest['Status']}
        write_js(folder / 'catalog.js', 'catalog', summary)
        shutil.copy2(output / 'assets' / 'index.html', output / 'index.html')
        (output / 'assets' / 'index.html').unlink()
        logger.info('FINISHED | status=%s | elapsed=%.3fs | runs=%s', manifest['Status'], time.monotonic() - started, len(catalog))
        print(f'Web report: {output / "index.html"}\nStatus: {manifest["Status"]}. Log: {log}')
        return output
    except BaseException as error:
        manifest.update(Status='CANCELLED' if isinstance(error, KeyboardInterrupt) else 'FAILED',
                        Error=str(error), Finished_UTC=now(), Elapsed_seconds=time.monotonic() - started)
        logger.exception('BUILD_FAILED')
        raise
    finally:
        (output / 'web_report_manifest.json').write_text(json.dumps(manifest, indent=2, ensure_ascii=False), encoding='utf-8')
        logger.removeHandler(handler)
        handler.close()


def main(argv=None):
    from cli_arguments import parse_arguments
    args = parse_arguments('fia_web_report', argv)
    try:
        data = read_json(args.input)
    except (OSError, ValueError) as error:
        print(f'Cannot read input JSON: {error}', file=sys.stderr)
        return 2
    paths = data.get('paths_to_files') if isinstance(data, dict) else None
    if not isinstance(paths, list) or not paths or any(not isinstance(p, str) or not p.strip() for p in paths):
        print('Expected a nonempty paths_to_files list of experiment folders.', file=sys.stderr)
        return 2
    print('Include ALL retained runs. Remove unwanted results beforehand; retain dependencies of wanted runs.')
    failed = 0
    for root in dict.fromkeys(paths):
        try:
            build(root, seed=args.seed)
        except KeyboardInterrupt:
            return 130
        except Exception as error:
            failed += 1
            print(f'Web report failed: {root}: {error}', file=sys.stderr)
    return 1 if failed else 0


if __name__ == '__main__':
    raise SystemExit(main())
