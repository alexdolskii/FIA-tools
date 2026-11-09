"""Read-only adapters and display assets for the offline FIA report, schema 1."""

import csv
import hashlib
import json
import math
import re
from pathlib import Path

import numpy as np
from PIL import Image
import tifffile

VERSION = '1.0.0'
REPORT_PREFIX = 'FIA_Web_Report_'
MANIFESTS = ('report_status.json', 'field_signal_run.json', 'intensity_run.json',
             'foci_quantification_run.json', 'nuclei_run.json', 'foci_run.json',
             'stardist_run.json', 'collection_manifest.json', 'channel_preparation.json', 'preparation_run.json', 'preparation.json')


def digest(path):
    result = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            result.update(block)
    return result.hexdigest()


def uid(value):
    return hashlib.sha256(str(value).encode('utf-8')).hexdigest()[:20]


def name(value):
    return str(value or '').replace('\\', '/').rstrip('/').rsplit('/', 1)[-1]


def numeric(value):
    try:
        number = float(value)
        return number if math.isfinite(number) else None
    except (ValueError, TypeError):
        return None


def read_json(path):
    return json.loads(Path(path).read_text(encoding='utf-8-sig'))


def read_csv(path):
    # Source strings, including decimal precision and missing values, stay intact.
    csv.field_size_limit(100_000_000)
    with Path(path).open(encoding='utf-8-sig', newline='') as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames or len(set(reader.fieldnames)) != len(reader.fieldnames):
            raise ValueError(f'Missing or duplicate CSV headers: {path}')
        rows = list(reader)
        if any(None in row for row in rows):
            raise ValueError(f'CSV row has more fields than headers: {path}')
        return reader.fieldnames, rows


def write_js(path, key, value):
    payload = json.dumps(value, ensure_ascii=True, allow_nan=False, separators=(',', ':'))
    Path(path).write_text(f'window.FIA_DATA[{json.dumps(key)}]={payload};\n', encoding='utf-8')


def discover(root):
    """Inspect known run levels only; never re-ingest archived inputs or web exports."""
    assay = Path(root) / 'fia_assay'
    if not assay.is_dir():
        raise ValueError(f'No fia_assay directory: {root}')
    candidates = []
    for item in sorted(assay.iterdir()):
        if not item.is_dir() or item.is_symlink() or item.name.startswith(('.', REPORT_PREFIX, 'logs')):
            continue
        if item.name in ('foci_analysis', 'Foci_Masks', 'markers'):
            candidates.extend(p for p in sorted(item.iterdir()) if p.is_dir() and not p.is_symlink())
        else:
            candidates.append(item)
    return [p for p in candidates if any(p.glob('*.csv')) or any(p.glob('*.json'))]


class Resolver:
    """Resolve only within this experiment; preserve foreign paths for provenance."""

    def __init__(self, root):
        self.root = Path(root).resolve()
        self.assay = self.root / 'fia_assay'

    def resolve(self, value, base=None):
        if not value:
            return None
        text = str(value).replace('\\', '/')
        parts = text.split('/')
        candidates = []
        path = Path(text)
        if path.is_absolute():
            candidates.append(path)
        elif not re.match(r'^[A-Za-z]:/', text):
            candidates.append((base or self.root) / path)
        if 'fia_assay' in parts:
            at = parts.index('fia_assay')
            candidates.append(self.root.joinpath(*parts[at:]))
        elif path.suffix.lower() in ('.nd2', '.tif', '.tiff'):
            # Raw files are flat; relocation uses the exact original basename only.
            candidates.append(self.root / name(text))
        found = set()
        for candidate in candidates:
            resolved = candidate.resolve()
            if resolved.is_relative_to(self.root) and resolved.is_file():
                found.add(resolved)
        return next(iter(found)) if len(found) == 1 else None

    def run(self, value):
        if not value or name(value) in ('', '.', '..'):
            return None
        base = self.assay / name(value)
        return base if base.is_dir() else None


def identity(row):
    return row.get('Mask_name') or row.get('Mask_file') or row.get('Image_name') or row.get('Image Key') or row.get('Image_key') or ''


def source_stem(row):
    for field in ('Source_file', 'Image_name', 'Mask_name'):
        stem = Path(name(row.get(field))).stem
        if stem:
            for suffix in ('_nuclei_projection_StarDist_processed_processed',
                           '_nuclei_projection_StarDist_processed', '_nuclei_projection'):
                if stem.endswith(suffix):
                    return stem[:-len(suffix)]
            return stem
    return ''


def image_key(value):
    """Mirror Foci's explicit well/point key without allowing ambiguous matches."""
    value = name(value)
    for pattern, replacement in [(r'_nuclei_projection_StarDist_processed_processed', ''),
                                 (r'^processed_', ''), (r'_foci_projection', ''),
                                 (r'\.tif$', ''), (r'\.nd2', '')]:
        value = re.sub(pattern, replacement, value)
    return value


def run_kind(path):
    n = path.name
    if n.startswith('FIA_Nuclei_Report_'):
        return 'Nuclei report'
    if n.startswith('FIA_Marker_Intensity_Report_'):
        return 'Nuclear intensity report'
    if n.startswith(('FIA_Field_Signal_Report_', 'FIA_pFAK_Report_')):
        return 'Field signal report'
    if (path / 'foci_quantification_run.json').exists() or path.parent.name == 'foci_analysis':
        return 'Foci measurements'
    if (path / 'field_signal_run.json').exists():
        return 'Field signal measurements'
    if (path / 'intensity_run.json').exists():
        return 'Nuclear intensity measurements'
    if (path / 'nuclei_run.json').exists():
        return 'Nuclei masks and morphology'
    return 'Supporting results'


def load_run(path, logger):
    tables, documents, errors, hashes = {}, {}, [], {}
    for file in sorted(path.glob('*.csv')):
        try:
            checksum = digest(file)
            columns, rows = read_csv(file)
            if digest(file) != checksum:
                raise ValueError('Table changed while being read')
            tables[file.stem] = {'columns': columns, 'rows': rows, 'path': file, 'sha256': checksum}
        except Exception as error:
            logger.exception('TABLE_READ_FAILED | %s', file)
            errors.append(f'{file.name}: {error}')
    for file in sorted(path.glob('*.json')):
        try:
            checksum = digest(file)
            documents[file.name] = read_json(file)
            if digest(file) != checksum:
                raise ValueError('Metadata changed while being read')
            hashes[file.name] = checksum
        except Exception as error:
            logger.exception('METADATA_READ_FAILED | %s', file)
            errors.append(f'{file.name}: {error}')
    metadata = {}
    bulky = {'Sources', 'Files', 'sources', 'masks', 'Input_masks', 'Foci_masks', 'Source_fingerprints', 'Image_artifact_SHA256', 'Table_SHA256'}
    for filename in reversed(MANIFESTS):
        value = documents.get(filename)
        if isinstance(value, dict):
            metadata.update({k: v for k, v in value.items() if k not in bulky})
    for table, contents in tables.items():
        if 'Run_Info' in table:
            metadata.update({r.get('Parameter', ''): r.get('Value', '') for r in contents['rows']})
    status = 'UNVERIFIED'
    for filename in MANIFESTS:
        value = documents.get(filename, {})
        if isinstance(value, dict) and ('Status' in value or 'status' in value):
            status = str(value.get('Status', value.get('status'))).upper()
            break
    return {'path': path, 'id': uid(path.name + '/' + path.parent.name), 'name': path.name,
            'kind': run_kind(path), 'tables': tables, 'documents': documents,
            'metadata': metadata, 'status': status, 'warnings': errors, 'document_hashes': hashes}


def rows(run, table):
    return run['tables'].get(table, {}).get('rows', [])


class Assets:
    def __init__(self, root, output, logger):
        self.resolver = Resolver(root)
        self.output = output
        self.logger = logger
        self.items = {}
        self.ranges = {}
        self.failures = []

    def add(self, value, base, label, cohort, categorical=False, binary=False, expected=None):
        path = self.resolver.resolve(value, base)
        if not path:
            return {'label': label, 'source': str(value or ''), 'status': 'UNAVAILABLE'}
        if expected and digest(path) != expected:
            return {'label': label, 'source': str(path), 'status': 'UNAVAILABLE',
                    'error': 'Checksum differs from the recorded analysis artifact'}
        key = uid(f'{path}|{cohort}|{categorical}|{binary}')
        if key not in self.items:
            self.items[key] = {'id': key, 'path': path, 'label': label, 'source': str(path),
                               'cohort': cohort, 'categorical': categorical, 'binary': binary,
                               'status': 'PENDING'}
        return {'label': label, 'asset': key, 'source': str(path)}

    def array(self, item):
        p = item['path']
        a = tifffile.imread(p) if p.suffix.lower() in ('.tif', '.tiff') else np.asarray(Image.open(p))
        if a.ndim not in (2, 3) or (a.ndim == 3 and a.shape[-1] not in (3, 4)):
            raise ValueError(f'Expected a saved 2D projection or RGB preview; got {a.shape}')
        return a

    def build(self, progress):
        folder = self.output / 'assets' / 'images'
        folder.mkdir(parents=True)
        # One common linear range per run/marker/projection/Z/dtype, across conditions.
        for item in self.items.values():
            try:
                a = self.array(item)
                item.update(dtype=str(a.dtype), width=a.shape[1], height=a.shape[0], sha256=digest(item['path']))
                key = item['cohort'] + '|' + str(a.dtype)
                item['range_key'] = key
                if a.ndim == 2 and not item['categorical'] and not item['binary']:
                    finite = a[np.isfinite(a)]
                    if finite.size:
                        lo, hi = float(finite.min()), float(finite.max())
                        old = self.ranges.get(key, (lo, hi))
                        self.ranges[key] = (min(old[0], lo), max(old[1], hi))
                    else:
                        raise ValueError('No finite pixels')
                item['status'] = 'READY'
            except Exception as error:
                item['status'] = 'UNAVAILABLE'
                item['error'] = str(error)
                self.failures.append(f'{item["source"]}: {error}')
                self.logger.exception('PREVIEW_READ_FAILED | %s', item['source'])
        for i, item in enumerate(self.items.values(), 1):
            if item['status'] != 'READY':
                continue
            try:
                if digest(item['path']) != item['sha256']:
                    raise ValueError('Source changed during preview generation')
                a = self.array(item)
                if a.ndim == 3:
                    if a.dtype != np.uint8:
                        raise ValueError('RGB preview must be uint8; no unrecorded color conversion')
                    image = Image.fromarray(a)
                elif item['categorical']:
                    # Display colors only. Numeric IDs remain in source TIFF and tables.
                    ids = a.astype(np.uint64)
                    rgb = np.stack(((ids * 73) % 205 + 50, (ids * 151) % 205 + 50,
                                    (ids * 199) % 205 + 50), axis=-1).astype(np.uint8)
                    rgb[ids == 0] = 0
                    image = Image.fromarray(rgb)
                elif item['binary']:
                    image = Image.fromarray(np.where(a != 0, 255, 0).astype(np.uint8))
                else:
                    lo, hi = self.ranges[item['range_key']]
                    item['display_range'] = [lo, hi]
                    v = np.nan_to_num(a.astype(float), nan=lo, posinf=hi, neginf=lo)
                    scaled = np.zeros(a.shape, np.uint8) if hi == lo else np.clip((v-lo)/(hi-lo)*255, 0, 255).astype(np.uint8)
                    image = Image.fromarray(scaled)
                target = folder / (item['id'] + '.png')
                image.save(target)
                item['preview'] = str(target.relative_to(self.output)).replace('\\', '/')
                item['status'] = 'AVAILABLE'
                self.logger.info('PREVIEW_SAVED | %s | shape=%sx%s | dtype=%s | display_range=%s',
                                 target, item['width'], item['height'], item['dtype'], item.get('display_range'))
            except Exception as error:
                item['status'] = 'UNAVAILABLE'
                item['error'] = str(error)
                self.failures.append(f'{item["source"]}: {error}')
                self.logger.exception('PREVIEW_SAVE_FAILED | %s', item['source'])
            progress(i, len(self.items), 'Previews')
        return {key: {k: v for k, v in value.items() if k not in ('path', 'categorical', 'binary')}
                for key, value in self.items.items()}


def resolve_image(run, row, assets, all_runs):
    """Use run-qualified provenance; an unresolved association stays unavailable."""
    resolver, path = assets.resolver, run['path']
    meta = run['metadata']
    found = []
    warnings = []
    image = row.get('Image_name') or row.get('Image Key') or row.get('Image_key') or row.get('Mask_name', '')
    stem = source_stem(row)
    source = row.get('Source_file', '')
    if not source and stem:
        candidates = [p for p in resolver.root.iterdir() if p.is_file() and p.suffix.lower() in ('.nd2', '.tif', '.tiff') and p.stem == stem]
        if len(candidates) == 1:
            source = str(candidates[0])
    namespace = row.get('Nuclei_run_ID') or row.get('Run_ID') or meta.get('Nuclei_run_ID') or meta.get('Nuclei_run')
    nuc_run = resolver.run(namespace) if run['kind'] != 'Foci measurements' else None
    if run['kind'] == 'Nuclei masks and morphology':
        nuc_run = path
    cohort = run['id'] + '|' + str(row.get('Z_planes', ''))

    def add(value, base, label, category=False, binary=False, group='', expected=None):
        if value:
            found.append(assets.add(value, base, label, cohort + '|' + (group or label), category, binary, expected))

    # Paths in Field signal exports are relative to the measurement run.
    field_base = resolver.run(meta.get('Report_source')) if run['kind'] == 'Field signal report' else path
    field_manifest = {}
    if field_base:
        field_manifest = next((r['documents'].get('field_signal_run.json', {}) for r in all_runs if r['path'] == field_base), {})
    for column, label, category, binary in [('SUM32_file', 'Signal SUM32', False, False),
                                           ('Mask_file', 'Signal mask', False, True),
                                           ('Objects_file', 'Object IDs', True, False),
                                           ('Nuclei_IDs_file', 'Nucleus IDs', True, False)]:
        if 'Field signal' in run['kind']:
            value = row.get(column)
            expected = field_manifest.get('Image_artifact_SHA256', {}).get(value)
            add(value, field_base or path, label, category, binary, expected=expected)
    add(row.get('Marker_image'), path, 'Marker projection')
    add(row.get('Numbered_image'), path if row.get('Marker_image') else (nuc_run or path), 'Numbered nuclei')
    add(row.get('Label_map') or row.get('ID_map'), nuc_run or path, 'Nucleus IDs', True)
    mask = row.get('Mask_name') or name(row.get('Mask_file'))
    if not mask and row.get('Image_name'):
        mask = stem + '_nuclei_projection_StarDist_processed_processed.tif'
    if nuc_run:
        add(mask, nuc_run, 'Nuclear mask', binary=True)
        if not row.get('Label_map'):
            add(f'Morphology_QC/{Path(mask).stem}_ids.tif', nuc_run, 'Nucleus IDs', True)
        projection = resolver.assay / 'Nuclei' / (stem + '_nuclei_projection.tif')
        nuclei_record = next((r for r in all_runs if r['path'] == nuc_run), {})
        star_name = name(nuclei_record.get('documents', {}).get('nuclei_run.json', {}).get('stardist_folder'))
        star_record = next((r for r in all_runs if r['name'] == star_name), {})
        expected = star_record.get('documents', {}).get('stardist_run.json', {}).get('sources', {}).get(projection.name)
        add(str(projection), path, 'Nuclei projection', expected=expected)
    if 'Nuclear intensity' in run['kind'] and run['kind'].endswith('report'):
        for key, value in row.items():
            if not key.endswith('_Intensity_run_ID') or not value:
                continue
            marker = key[:-len('_Intensity_run_ID')]
            target = next((r for r in all_runs if r['path'].name == name(value)), None)
            if target:
                candidates = [r for r in rows(target, 'Nuclear_Intensity_Images')
                              if name(r.get('Mask_file')) == mask and r.get('Image_name') == row.get('Image_name')]
                if len(candidates) == 1:
                    measurement = candidates[0]
                    add(measurement.get('Marker_image'), target['path'], marker + ' projection')
                    add(measurement.get('Numbered_image'), target['path'], marker + ' numbered nuclei')
                else:
                    warnings.append(f'{marker}: image link is missing or ambiguous')
            else:
                warnings.append(f'Measurement run unavailable: {value}')
    if run['kind'] == 'Foci measurements':
        state = run['documents'].get('foci_quantification_run.json', {})
        key = row.get('Image Key') or row.get('Image_key')
        masks = [p for p in state.get('Input_masks', {}) if image_key(p) == key]
        if len(masks) == 1:
            add(masks[0], path, 'Foci nuclear mask', binary=True, expected=state['Input_masks'][masks[0]])
            raw_stem = source_stem({'Mask_name': name(masks[0])})
            candidates = [p for p in resolver.root.iterdir() if p.is_file() and p.stem == raw_stem]
            source = str(candidates[0]) if len(candidates) == 1 else source
            add(str(resolver.assay / 'Nuclei' / (raw_stem + '_nuclei_projection.tif')), path, 'Nuclei projection')
        add(f'{key}_labeled_nuclei.png', path, 'Foci numbered nuclei')
        for mask_path in state.get('Foci_masks', {}):
            if image_key(mask_path) == key:
                marker_run = resolver.resolve(mask_path, path)
                label = name(str(Path(mask_path).parent))
                add(mask_path, path, label + ' mask', binary=True, expected=state['Foci_masks'][mask_path])
                if marker_run:
                    fmeta = next((r['documents'].get('foci_run.json', {}) for r in all_runs if r['path'] == marker_run.parent), {})
                    # Prepared projections are linked only by their recorded source folder.
                    prepared = str(resolver.assay / 'markers' / fmeta['Marker_ID']) if fmeta.get('Marker_ID') else None
                    if prepared:
                        filename = name(mask_path).removeprefix('processed_')
                        add(str(Path(prepared) / filename), path, label + ' projection',
                            expected=fmeta.get('Inputs', {}).get(filename))
        for intersection in rows(run, 'Requested_Intersections'):
            if intersection.get('Image_key') == key:
                add(intersection.get('Mask'), path, 'Intersection ' + intersection.get('Original_channels', ''), binary=True)
    for file in found:
        if file.get('status') == 'UNAVAILABLE':
            warnings.append(file['label'] + ': ' + file.get('error', 'file is missing or ambiguous') + ' | ' + file.get('source', ''))
    if not found:
        warnings.append('No unambiguous saved projection/mask links are available for this observation')
    return {'image': image, 'source': source, 'source_available': bool(resolver.resolve(source)),
            'well': row.get('Well', ''), 'group': row.get('Group', ''), 'files': found, 'warnings': warnings}
