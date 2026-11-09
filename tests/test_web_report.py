"""Offline report regressions: identity, unchanged sources, populations and display."""

import csv
import json
import logging
from pathlib import Path

import numpy as np
import pytest
import tifffile
from PIL import Image

import web_report as report
from web_report_data import Assets, Resolver, discover, image_key, load_run, resolve_image, uid, read_csv
from web_report_plots import distribution


def csv_file(path, records, columns=None):
    path.parent.mkdir(parents=True, exist_ok=True)
    columns = columns or list(dict.fromkeys(k for r in records for k in r))
    with path.open('w', newline='', encoding='utf-8') as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        writer.writerows(records)


def js_value(path):
    return json.loads(path.read_text().split('=', 1)[1].rstrip(';\n'))


def experiment(tmp_path):
    root = tmp_path / 'experiment'
    assay = root / 'fia_assay'
    run = assay / 'Final_Nuclei_Mask_20261109_100000'
    run.mkdir(parents=True)
    (run / 'nuclei_run.json').write_text(json.dumps({'status': 'complete'}))
    nuclei, images = [], []
    for index in range(1, 8):
        stem = f'test_WellB02_PointB02_{index:04d}'
        mask = stem + '_nuclei_projection_StarDist_processed_processed.tif'
        raw = root / (stem + '.tif')
        array = np.arange(100, dtype=np.uint16).reshape(10, 10) * index
        tifffile.imwrite(raw, array)
        ids = np.zeros((10, 10), np.uint16)
        ids[2:5, 2:5] = 1
        tifffile.imwrite(run / mask, (ids > 0).astype(np.uint8) * 255)
        (run / 'Morphology_QC').mkdir(exist_ok=True)
        tifffile.imwrite(run / 'Morphology_QC' / (Path(mask).stem + '_ids.tif'), ids)
        (assay / 'Nuclei').mkdir(exist_ok=True)
        tifffile.imwrite(assay / 'Nuclei' / (stem + '_nuclei_projection.tif'), array)
        common = dict(Image_name=raw.name, Source_file=str(raw), Mask_name=mask, Well='B02', Group='Control',
                      Nuclei_run_ID=run.name, Non_border_nuclei_count=1)
        images.append(common)
        nuclei.append(dict(common, Nucleus_ID=1, Area_px2=9, Label_map=f'Morphology_QC/{Path(mask).stem}_ids.tif'))
    csv_file(run / 'Nuclei_Images.csv', images)
    csv_file(run / 'Nuclei_Morphology.csv', nuclei)
    result = assay / 'FIA_Nuclei_Report_20261109_110000'
    result.mkdir()
    (result / 'report_status.json').write_text(json.dumps({'Status': 'SUCCESS'}))
    csv_file(result / 'Images.csv', images[:6])
    csv_file(result / 'Nuclei.csv', nuclei[:6])
    csv_file(result / 'Excluded_Images.csv', [dict(images[6], Reason='Below threshold')])
    csv_file(result / 'Run_Info.csv', [{'Parameter': 'Nuclei_run', 'Value': str(run)},
                                    {'Parameter': 'Min_nuclei', 'Value': 2}])
    points = [dict(Plot='Morphology_Area_px2', Metric='Area_px2', Observation='nucleus', Group='Control', Well='B02',
                   Image_name=r['Image_name'], Mask_name=r['Mask_name'], Nucleus_ID=1, Value=9) for r in images[:6]]
    csv_file(result / 'Plot_Data.csv', points)
    csv_file(result / 'Plot_Labels.csv', [dict(Panel='Block_01', Group='Control', Display_label='Control', Condition_color='#B5B1D8', Median_color='#111314')])
    return root, run, result


def test_complete_export_keeps_sources_and_all_observations(tmp_path):
    root, run, result = experiment(tmp_path)
    before = {p: p.read_bytes() for p in root.rglob('*') if p.is_file()}
    output = report.build(root)
    assert all(p.read_bytes() == data for p, data in before.items())
    assert (output / 'index.html').is_file()
    catalog = js_value(output / 'data/catalog.js')
    assert catalog['unique_images'] == 7 and catalog['unique_wells'] == 1
    source = next(r for r in catalog['runs'] if r['name'] == result.name)
    payload = js_value(output / source['file'])
    assert len(payload['plot_data']) == 6
    assert payload['tables']['Nuclei']['count'] == 6
    assert len(payload['galleries'][0]['images']) == 5
    assert payload['galleries'][-1]['status'] == 'Excluded'
    assert len(payload['galleries'][-1]['images']) == 1
    first = payload['images'][next(iter(payload['images']))]
    assert any(f.get('asset') for f in first['files'])
    assert any(a.get('contours') for a in catalog['assets'].values())
    assert source['id'] in [r['id'] for r in catalog['runs']]
    assert discover(root) == [p for p in discover(root) if not p.name.startswith('FIA_Web_Report_')]
    output2 = report.build(root, preview=False)
    assert output2 != output
    assert js_value(output2 / 'data/catalog.js')['runs'][0]['name'] == catalog['runs'][0]['name']


def test_run_identity_and_archived_duplicates(tmp_path):
    root, _, run = experiment(tmp_path)
    duplicate = root / 'fia_assay/FIA_Nuclei_Report_20261109_120000'
    import shutil
    shutil.copytree(run, duplicate)
    (run / 'Inputs' / 'FIA_Nuclei_Report_ignored').mkdir(parents=True)
    csv_file(run / 'Inputs/FIA_Nuclei_Report_ignored/Plot_Data.csv', [{'Value': 4}])
    output = report.build(root, preview=False)
    catalog = js_value(output / 'data/catalog.js')
    assert len(catalog['runs']) == 3
    assert len({r['id'] for r in catalog['runs']}) == 3
    assert catalog['unique_images'] == 7


def test_common_display_range_preserves_uint16_sources(tmp_path):
    root = tmp_path / 'raw'; root.mkdir()
    output = tmp_path / 'out'; output.mkdir()
    for n, high in [('a', 100), ('b', 200)]:
        tifffile.imwrite(root / (n+'.tif'), np.array([[0, high]], np.uint16))
    assets = Assets(root, output, logging.getLogger('test'))
    a = assets.add('a.tif', root, 'Signal', 'shared')['asset']
    b = assets.add('b.tif', root, 'Signal', 'shared')['asset']
    data = assets.build(lambda *args: None)
    assert data[a]['display_range'] == data[b]['display_range'] == [0, 200]
    assert np.asarray(Image.open(output / data[a]['preview']))[0, 1] == 127
    assert np.asarray(Image.open(output / data[b]['preview']))[0, 1] == 255
    assert tifffile.imread(root/'a.tif').dtype == np.uint16


def test_path_relocation_and_no_external_file_access(tmp_path):
    root, run, _ = experiment(tmp_path)
    resolver = Resolver(root)
    mask = next(run.glob('*.tif'))
    moved = 'D:\\old\\plate\\fia_assay\\' + run.name + '\\' + mask.name
    assert resolver.resolve(moved) == mask
    outside = tmp_path / 'private.tif'; outside.write_bytes(b'outside')
    assert resolver.resolve(outside) is None
    assert resolver.resolve('../../private.tif', root) is None


def test_matplotlib_density_and_box_geometry():
    from matplotlib import cbook, mlab
    values = [1, 2, 3, 5, 7, 9, 40]
    actual = distribution(values, 'nucleus')
    expected = cbook.boxplot_stats(values, whis=1.5)[0]
    for key in ('q1','q3','med','whislo','whishi'):
        assert actual[key] == expected[key]
    density = cbook.violin_stats(values, lambda x, y: mlab.GaussianKDE(x, 'scott')(y), points=200)[0]
    assert np.allclose(np.array(actual['density'])[:, 0], density['vals']/density['vals'].max()*.4)
    assert 'density' not in distribution(values, 'image')
    assert not distribution([3], 'nucleus')['box']
    assert distribution([], 'nucleus') == {'n': 0}


def test_foci_key_matches_current_quantifier():
    from foci_quantification import extract_image_key
    for filename in ['test_WellB02_PointB02_0001_nuclei_projection_StarDist_processed_processed.tif',
                     'processed_test_WellB02_PointB02_0001_foci_projection.tif']:
        assert image_key(filename) == extract_image_key(filename)


def test_failed_inputs_are_disclosed_without_fake_zero(tmp_path):
    root, _, result = experiment(tmp_path)
    (result/'report_status.json').write_text('{broken')
    csv_file(result/'Bad.csv', [], ['X', 'X'])
    output = report.build(root, preview=False)
    catalog = js_value(output/'data/catalog.js')
    assert catalog['status'] == 'COMPLETE_WITH_WARNINGS'
    assert any('Bad.csv' in w for w in catalog['warnings'])
    manifest = json.loads((output/'web_report_manifest.json').read_text())
    assert manifest['Warnings']
    assert (output/'web_report.log').stat().st_size > 0


def test_cli_only_accepts_lowercase_i_and_no_reanalysis_options():
    from cli_arguments import parse_arguments
    assert parse_arguments('fia_web_report', ['-i','input.json']).seed == 0
    with pytest.raises(SystemExit):
        parse_arguments('fia_web_report', ['-I','input.json'])
    with pytest.raises(SystemExit):
        parse_arguments('fia_web_report', ['-i','input.json','--min-nuclei','20'])


def test_current_nuclear_report_exports_link_to_exact_measurement_run(tmp_path, monkeypatch):
    from test_marker_intensity_report import collection
    from marker_intensity_report import create_report
    import marker_report_plots
    monkeypatch.setattr(marker_report_plots, 'PNG_DPI', 50)
    source = collection(tmp_path)
    ok, final = create_report(source, source.parent.parent, min_nuclei=0)
    assert ok
    output = report.build(source.parent.parent, preview=False)
    catalog = js_value(output/'data/catalog.js')
    entry = next(r for r in catalog['runs'] if r['name'] == final.name)
    payload = js_value(output/entry['file'])
    assert payload['plots'][0]['observation'] == 'nucleus'
    assert len(payload['plot_data']) == 2
    assert all(str(r['Nucleus_ID']) in ('2','5') for r in payload['plot_data'])
    assert payload['tables']['Statistics']['count'] == len(read_csv(final/'Statistics.csv')[1])
    assert any(f['name'].endswith('.pdf') for f in payload['downloads'])
    # Source fixtures intentionally do not write previews. Missing files stay explicit.
    assert any('unavailable' in w.lower() or 'missing' in w.lower() for w in payload['warnings'])


def test_current_field_report_keeps_object_and_image_populations_separate(tmp_path, monkeypatch):
    import test_pfak
    import pfak_report
    import marker_report_plots
    import pfak_plots
    monkeypatch.setattr(marker_report_plots, 'PNG_DPI', 50)
    monkeypatch.setattr(pfak_plots, 'PNG_DPI', 50)
    source, nuclei, raw, _ = test_pfak.pfak_run.__wrapped__(tmp_path)
    ok, final = pfak_report.create_report(source, raw.parent)
    assert ok
    output = report.build(raw.parent)
    catalog = js_value(output/'data/catalog.js')
    entry = next(r for r in catalog['runs'] if r['name'] == final.name)
    payload = js_value(output/entry['file'])
    assert {p['observation'] for p in payload['plots']} == {'image','object'}
    assert all(not panel['comparisons'] for p in payload['plots'] if p['observation']=='object' for panel in p['panels'])
    assert any(f['label']=='Signal SUM32' and f.get('asset') in catalog['assets']
               for image in payload['images'].values() for f in image['files'])
    assert payload['tables']['Objects']['count'] > 0


def test_changed_mask_is_not_presented_as_original_analysis(tmp_path):
    root=tmp_path/'raw';root.mkdir();output=tmp_path/'out';output.mkdir()
    tifffile.imwrite(root/'mask.tif', np.ones((4,4),np.uint8))
    assets=Assets(root,output,logging.getLogger('test'))
    assert assets.add('mask.tif',root,'Mask','group',expected='0'*64)['status']=='UNAVAILABLE'
    assert not assets.items


def test_empty_saved_plot_retains_condition_positions(tmp_path):
    from web_report_plots import charts
    root, run, result = experiment(tmp_path)
    csv_file(result/'Plot_Data.csv', [], ['Plot','Metric','Observation','Group','Value'])
    csv_file(result/'Plot_Info.csv', [dict(Plot='Area', Metric='Area_px2', Observation='nucleus')])
    model = charts(load_run(result, logging.getLogger('test')))
    assert model[0]['panels'][0]['conditions'][0]['shape']['n'] == 0

def test_large_sparse_object_ids_keep_original_identity(tmp_path):
    root=tmp_path/'raw';root.mkdir();output=tmp_path/'out';output.mkdir()
    array=np.zeros((6,6),np.uint32);array[2:4,2:4]=10000000
    tifffile.imwrite(root/'ids.tif',array)
    assets=Assets(root,output,logging.getLogger('test'))
    assets.add('ids.tif',root,'Object IDs','group',categorical=True)
    assets.build(lambda *args:None)
    report.export_contours(assets,output,logging.getLogger('test'))
    item=next(iter(assets.items.values()))
    assert set(js_value(output/item['contours'])) == {'10000000'}


def test_foci_tables_resolve_explicit_masks_and_intersections(tmp_path):
    from web_report_data import digest
    root,nuclei,_=experiment(tmp_path)
    mask=next(nuclei.glob('*.tif'))
    key=image_key(mask.name)
    run=root/'fia_assay'/'foci_analysis'/'run_001';run.mkdir(parents=True)
    marker=root/'fia_assay'/'Foci_Masks'/'Foci_Marker_001';marker.mkdir(parents=True)
    signal=marker/('processed_'+key+'_foci_projection.tif')
    tifffile.imwrite(signal,np.ones((10,10),np.uint8))
    intersection=run/'intersection.tif';tifffile.imwrite(intersection,np.ones((10,10),np.uint8))
    (run/'foci_quantification_run.json').write_text(json.dumps({'Status':'COMPLETE','Input_masks':{str(mask):digest(mask)},'Foci_masks':{str(signal):digest(signal)}}))
    csv_file(run/'all_results_with_coloc_universal.csv',[{'Image Key':key,'Nucleus':7,'Well':'B02','Group':'Control','Foci_count':2}])
    csv_file(run/'Requested_Intersections.csv',[{'Image_key':key,'Well':'B02','Original_channels':'C2+C4','Mask':str(intersection)}])
    output=report.build(root)
    catalog=js_value(output/'data/catalog.js')
    entry=next(r for r in catalog['runs'] if r['name']==run.name)
    payload=js_value(output/entry['file'])
    assert not payload['plots']
    assert len(payload['images'])==1
    files=payload['images'][key]['files']
    assert any(f['label']=='Intersection C2+C4' and f.get('asset') for f in files)
    assert any(f['label']=='Foci nuclear mask' and f.get('asset') for f in files)
    assert not any(f['label']=='Nucleus IDs' for f in files)
