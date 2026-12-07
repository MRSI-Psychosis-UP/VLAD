"""Coverage and accessible navigation in the self-contained guided report."""

import base64
from html.parser import HTMLParser
from pathlib import Path
import re
import unittest
from unittest.mock import patch

import nibabel as nib
import numpy as np

from tests import test_guided_report as fixtures
from vlad.workflow.report import generate_guided_report


class ReportDocument(HTMLParser):
    def __init__(self, document):
        super().__init__(convert_charrefs=True)
        self.ids = []
        self.tabs = []
        self.panels = []
        self.tables = []
        self.external_scripts = []
        self._table = None
        self._row = None
        self._cell = None
        self._tab = None
        self.feed(document)

    def handle_starttag(self, tag, attributes):
        attrs = dict(attributes)
        if 'id' in attrs:
            self.ids.append(attrs['id'])
        if attrs.get('role') == 'tab':
            self._tab = {**attrs, 'text': ''}
            self.tabs.append(self._tab)
        if attrs.get('role') == 'tabpanel':
            self.panels.append(attrs)
        if tag == 'script' and 'src' in attrs:
            self.external_scripts.append(attrs['src'])
        if tag == 'table':
            self._table = {'headers': [], 'rows': []}
        elif tag == 'tr' and self._table is not None:
            self._row = []
        elif tag in ('td', 'th') and self._row is not None:
            self._cell = {'kind': tag, 'parts': []}

    def handle_data(self, data):
        if self._tab is not None:
            self._tab['text'] += data
        if self._cell is not None:
            self._cell['parts'].append(data)

    def handle_endtag(self, tag):
        if tag in ('button', 'a'):
            self._tab = None
        if tag in ('td', 'th') and self._cell is not None:
            text = ''.join(self._cell['parts']).strip()
            self._row.append(text)
            if self._cell['kind'] == 'th':
                self._table['headers'].append(text)
            self._cell = None
        elif tag == 'tr' and self._row is not None:
            if self._row != self._table['headers']:
                self._table['rows'].append(self._row)
            self._row = None
        elif tag == 'table' and self._table is not None:
            self.tables.append(self._table)
            self._table = None

    def overview(self):
        table = next(table for table in self.tables if 'Significant voxels' in table['headers'])
        return [dict(zip(table['headers'], row)) for row in table['rows']]


def small_slice(image, values, significant, reference, output, title, cmap):
    """Avoid expensive anatomy drawing; plot behavior has separate tests."""
    Path(output).write_bytes(base64.b64decode(
        'iVBORw0KGgoAAAANSUhEUgAAAAEAAAABCAQAAAC1HAwCAAAAC0lEQVR42mP8/x8AAwMCAO+aT1sAAAAASUVORK5CYII='))
    Path(output).with_suffix('.svg').write_text('<svg xmlns="http://www.w3.org/2000/svg"/>')


class GuidedReportTabsTests(unittest.TestCase):
    setUp = fixtures.GuidedVisualReportTests.setUp

    def generate(self, summary=None):
        with patch('vlad.workflow.report._slice_figure', side_effect=small_slice):
            generate_guided_report(self.plan, self.output, self.summary if summary is None else summary)
        document = (self.output / 'report.html').read_text()
        return document, ReportDocument(document)

    def test_overview_coverage_uses_the_actual_tested_population_mask(self):
        _, parsed = self.generate()
        row = parsed.overview()[0]
        self.assertEqual(int(row['Significant voxels']), 9)
        self.assertEqual(int(row['Tested mask voxels']), 729)
        self.assertAlmostEqual(float(row['Coverage (%)'].rstrip('%')), 100. * 9 / 729, delta=.0051)

    def test_coverage_excludes_outside_mask_and_corrected_p_boundary(self):
        image = nib.load(self.stat)
        corrected = image.get_fdata(dtype=np.float32)
        corrected[8, 8, 8] = .999  # Significant p, but outside the tested mask.
        corrected[0, 0, 0] = .95   # Corrected p=.05 is excluded by strict p<.05.
        corrected[1, 0, 0] = np.nan
        nib.save(nib.Nifti1Image(corrected, image.affine), self.stat)
        population = np.zeros(image.shape, dtype=np.uint8)
        population[:5, :5, :5] = 1
        nib.save(nib.Nifti1Image(population, image.affine), self.output / 'NAA/population_mask.nii.gz')
        _, parsed = self.generate()
        row = parsed.overview()[0]
        self.assertEqual(int(row['Significant voxels']), 9)
        self.assertEqual(int(row['Tested mask voxels']), 125)
        self.assertAlmostEqual(float(row['Coverage (%)'].rstrip('%')), 7.2, places=2)

    def test_tabs_cover_each_result_with_safe_unique_accessible_associations(self):
        image = nib.load(self.stat)
        no_significance = self.stat.with_name('randomise_tfce_corrp_tstat2.nii.gz')
        nib.save(nib.Nifti1Image(np.zeros(image.shape), image.affine), no_significance)
        contrast = 'Age < 30 & "control" <script>bad()</script>'
        document, parsed = self.generate([
            *self.summary,
            {**self.summary[0], 'map': str(no_significance), 'contrast': contrast},
        ])
        self.assertEqual(len(parsed.tabs), 5)
        self.assertEqual(len(parsed.panels), 5)
        self.assertEqual(len(parsed.ids), len(set(parsed.ids)))
        self.assertTrue(all(re.fullmatch(r'[A-Za-z][A-Za-z0-9_-]*', name) for name in parsed.ids))
        panels = {panel['id']: panel for panel in parsed.panels}
        for tab in parsed.tabs:
            self.assertIn(tab['aria-controls'], panels)
            self.assertEqual(panels[tab['aria-controls']]['aria-labelledby'], tab['id'])
        active = [tab for tab in parsed.tabs if tab.get('aria-selected') == 'true']
        self.assertEqual(len(active), 1)
        self.assertEqual(active[0]['text'].strip(), 'Overview')
        self.assertEqual(active[0]['tabindex'], '0')
        self.assertTrue(all(tab.get('tabindex') == '-1' for tab in parsed.tabs if tab is not active[0]))
        self.assertTrue(any(contrast in tab['text'] for tab in parsed.tabs))
        self.assertNotIn('<script>bad()</script>', document)
        self.assertFalse(parsed.external_scripts)
        self.assertIn('<noscript>', document)
        self.assertIn('@media print', document)
        zero = parsed.overview()[1]
        self.assertEqual(int(zero['Significant voxels']), 0)
        self.assertEqual(float(zero['Coverage (%)'].rstrip('%')), 0.)

    def test_no_significance_still_has_a_result_tab_and_zero_coverage(self):
        image = nib.load(self.stat)
        nib.save(nib.Nifti1Image(np.zeros(image.shape), image.affine), self.stat)
        document, parsed = self.generate()
        self.assertEqual(len(parsed.tabs), 4)
        self.assertEqual(len(parsed.panels), 4)
        self.assertIn('No significant clusters', document)
        row = parsed.overview()[0]
        self.assertEqual(int(row['Tested mask voxels']), 729)
        self.assertEqual(int(row['Significant voxels']), 0)
        self.assertEqual(float(row['Coverage (%)'].rstrip('%')), 0.)


if __name__ == '__main__':
    unittest.main()
