"""Optional Chromium checks for portable local-file reporting.

Install playwright and its Chromium browser to run this test. Production report
users do not need Playwright or a browser automation dependency.
"""
import json
from pathlib import Path

import pytest

from test_web_report import csv_file, experiment, js_value
import web_report
from web_report_data import read_csv


def test_local_report_navigation_large_table_and_annotation(tmp_path):
    playwright = pytest.importorskip('playwright.sync_api')
    with playwright.sync_playwright() as browser_api:
        if not Path(browser_api.chromium.executable_path).exists():
            pytest.skip('Optional Playwright Chromium is not installed')
        root, _, result = experiment(tmp_path)
        records = read_csv(result / 'Nuclei.csv')[1]
        observations = [dict(records[i % 6], Nucleus_ID=1, Value=9 + i % 3,
                             Plot='Morphology_Area_px2', Metric='Area_px2',
                             Observation='nucleus', Record=f'record-{i}') for i in range(6001)]
        csv_file(result / 'Plot_Data.csv', observations)
        csv_file(result / 'Nuclei.csv', observations)
        (root / 'fia_assay/Nuclei/preparation.json').write_text(json.dumps({'Status': 'COMPLETE'}))
        output = web_report.build(root)
        browser = browser_api.chromium.launch(headless=True, args=['--no-sandbox'])
        try:
            page = browser.new_page(viewport={'width': 1600, 'height': 1100}, accept_downloads=True)
            errors, external_requests = [], []
            page.on('pageerror', lambda error: errors.append(str(error)))
            page.on('request', lambda req: external_requests.append(req.url)
                    if req.url.startswith(('http:', 'https:')) else None)
            page.goto((output / 'index.html').as_uri())
            page.wait_for_selector('#charts svg')
            page.locator('#explore').check()
            assert page.locator('.observation').count() == 2000
            page.get_by_text('Next points', exact=True).click()
            assert page.locator('.observation').count() == 2000
            page.locator('.observation').last.click()
            page.locator('.observation').first.focus()
            page.locator('.observation').first.press('Enter')
            page.wait_for_selector('#selection img')
            assert page.locator('#selection polyline').count() == 1
            page.locator('#table-select').select_option('Nuclei')
            page.wait_for_function("document.querySelector('#table-count').textContent.startsWith('6,001')")
            page.locator('#search').fill('record-6000')
            assert page.locator('#table-count').inner_text().startswith('1 of 6,001')
            catalog = js_value(output / 'data/catalog.js')
            supporting = next(r for r in catalog['runs'] if r['name'] == 'Nuclei')
            page.locator('#run-select').select_option(supporting['id'])
            page.wait_for_function("document.querySelector('#table-count').textContent.startsWith('0 of 0')")
            report = next(r for r in catalog['runs'] if r['name'] == result.name)
            page.locator('#run-select').select_option(report['id'])
            page.wait_for_selector('#charts svg')
            note = 'General note <script>alert(1)</script> & αSMA'
            page.locator('#annotation').fill(note)
            with page.expect_download() as event:
                page.locator('#save-note').click()
            saved = output / 'index_annotated_test.html'
            event.value.save_as(saved)
            page.goto(saved.as_uri())
            page.wait_for_selector('#charts svg')
            assert page.locator('#annotation').input_value() == note
            assert not errors
            assert not external_requests
        finally:
            browser.close()
