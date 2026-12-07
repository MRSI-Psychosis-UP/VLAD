import json
from pathlib import Path
import unittest
from unittest.mock import patch

import nibabel as nib
import numpy as np

from tests import test_guided_report as fixture
from tests.test_guided_report_tabs import small_slice, ReportDocument
from vlad.workflow.multiplicity import adjust_test_pvalues
from vlad.workflow.report import generate_guided_report, _across_test_adjustments


class AdjustmentMathTests(unittest.TestCase):
    def test_known_adjustments_and_order(self):
        p = [.01, .04, .03, .2]
        for method, expected in [('none', p), ('bonferroni', [.04, .16, .12, .8]),
                                 ('holm', [.04, .09, .09, .2]),
                                 ('fdr_bh', [.04, .053333333333, .053333333333, .2])]:
            np.testing.assert_allclose(adjust_test_pvalues(p, method), expected)
        np.testing.assert_allclose(adjust_test_pvalues(p, 'fdr_by'),
                                   np.asarray([.04, .053333333333, .053333333333, .2]) * (1 + 1/2 + 1/3 + 1/4))
        for method in ['none', 'bonferroni', 'holm', 'fdr_bh', 'fdr_by']:
            np.testing.assert_array_equal(adjust_test_pvalues([0., 1.], method), [0., 1.])

    def test_invalid_inputs_and_identity(self):
        for p in [[np.nan], [-.1], [1.1], [[.1]]]:
            with self.assertRaises(ValueError):
                adjust_test_pvalues(p, 'holm')
        with self.assertRaises(ValueError):
            adjust_test_pvalues([.1], 'bad')
        self.assertEqual(len(adjust_test_pvalues([], 'holm')), 0)


class AcrossTestReportTests(unittest.TestCase):
    setUp = fixture.GuidedVisualReportTests.setUp

    def test_rejected_test_is_not_displayed_as_significant(self):
        image = nib.load(self.stat)
        # Each map passes the within-map threshold, but neither passes Bonferroni.
        values = np.zeros(image.shape)
        values[1, 1, 1] = .97
        nib.save(nib.Nifti1Image(values, image.affine), self.stat)
        second = self.stat.with_name('randomise_tfce_corrp_tstat2.nii.gz')
        nib.save(nib.Nifti1Image(values, image.affine), second)
        summary = [self.summary[0], {**self.summary[0], 'map': str(second), 'contrast': 'opposite'}]
        self.plan['randomise']['multiple_comparisons'] = 'bonferroni'
        with patch('vlad.workflow.report._slice_figure', side_effect=small_slice):
            manifest = generate_guided_report(self.plan, self.output, summary)
        rows = ReportDocument((self.output / 'report.html').read_text()).overview()
        self.assertEqual(manifest['significant_maps'], 0)
        for row in rows:
            self.assertEqual(row['Significant voxels'], '0')
            self.assertEqual(row['Within-map significant voxels'], '1')
            self.assertAlmostEqual(float(row['Adjusted test p']), .06)
            self.assertEqual(row['Tests in family'], '2')
        self.assertEqual(manifest['multiple_comparisons']['method'], 'bonferroni')

    def test_inference_families_separate_and_missing_tests_count(self):
        vox = self.stat.with_name('randomise_vox_corrp_tstat1.nii.gz')
        image = nib.load(self.stat)
        nib.save(image, vox)
        summary = [self.summary[0], {**self.summary[0], 'map': str(vox)},
                   {**self.summary[0], 'contrast': 'missing', 'map': str(self.stat.with_name('randomise_tfce_corrp_tstat2.nii.gz'))}]
        results = _across_test_adjustments(summary, self.output, 'holm')
        self.assertEqual([r['family_size'] for r in results], [2, 1, 2])
        self.assertEqual(results[-1]['global_p'], 1.)
        self.assertAlmostEqual(results[0]['adjusted_p'], results[1]['adjusted_p'] * 2)

    def test_regeneration_override_does_not_rewrite_saved_plan(self):
        from vlad.gui.report_regeneration import regenerate_saved_report
        (self.output / 'plan.json').write_text(json.dumps(self.plan))
        before = (self.output / 'plan.json').read_bytes()
        with patch('vlad.workflow.report._slice_figure', side_effect=small_slice):
            result = regenerate_saved_report(self.output, multiple_comparisons='holm')
        self.assertEqual(result['multiple_comparisons']['method'], 'holm')
        self.assertEqual((self.output / 'plan.json').read_bytes(), before)

    def test_colorbar_names_the_displayed_statistic(self):
        from unittest.mock import MagicMock
        from vlad.workflow.report import _slice_figure
        image = nib.load(self.stat)
        values = np.ones(image.shape)
        for cmap, label in [('Reds', 't-statistic'), ('viridis', 'F-statistic')]:
            display = MagicMock()
            with patch('vlad.workflow.report.plotting.plot_stat_map', return_value=display):
                _slice_figure(image, values, values.astype(bool), None, self.base / 'plot.png', 'Test', cmap)
            self.assertEqual(display._cbar.set_label.call_args.args[0], label)
            self.assertEqual(display.savefig.call_args.kwargs['bbox_inches'], 'tight')


class MultipleComparisonInterfaceTests(unittest.TestCase):
    def test_guided_selection_is_saved_and_regeneration_has_all_methods(self):
        from tests import test_workflow_guided as workflow_fixture
        with patch.dict('sys.modules', {'test_workflow_guided': workflow_fixture}):
            from tests import test_gui_wizard as gui
        # Reuse the established application fixture without exposing duplicate test classes.
        case = gui.GuidedInterfaceTests()
        case.setUp()
        self.addCleanup(case.doCleanups)
        app = case.app()
        case.load_data(app)
        case.page(app, 4)
        app.selectbox(key='wf_multiple_comparisons').set_value('holm').run()
        self.assertFalse(app.exception)
        self.assertEqual(app.session_state['guided_workflow']['randomise']['multiple_comparisons'], 'holm')
        app.selectbox(key='interface_mode').set_value('Regenerate report').run()
        self.assertFalse(app.exception)
        self.assertEqual(len(app.selectbox(key='regenerate_multiple_comparisons').options), 6)


if __name__ == '__main__':
    unittest.main()
