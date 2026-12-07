"""Numeric regression and raw-statistic rendering in guided result reports."""

from pathlib import Path
import tempfile
import unittest
from unittest.mock import Mock, patch

import matplotlib.pyplot as plt
import nibabel as nib
import numpy as np
from scipy import stats

from vlad.workflow.report import (_raw_statistic_map, _regional_figure,
                                  _significant_statistics, _slice_figure)


class GuidedReportPlotTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(prefix='vlad-guided-plots-')
        self.addCleanup(temporary.cleanup)
        self.base = Path(temporary.name)

    def test_numeric_plot_reports_ols_statistics_and_mean_confidence_band(self):
        # These five complete pairs have slope .8, intercept 1.4, SSE 3.6,
        # Sxx 10 and R² .64. Incomplete pairs must not affect the estimate.
        covariates = [{'Age': x} for x in [0., 1., 2., 3., 4., 999., None]]
        values = [1., 3., 2., 5., 4., np.nan, 1000.]
        figure, axes = plt.subplots()
        with patch('vlad.workflow.report.plt.subplots', return_value=(figure, axes)), \
                patch.object(axes, 'fill_between', wraps=axes.fill_between) as band:
            result = _regional_figure(values, covariates, {'Name': 'Age', 'Type': 'Numeric'}, {},
                                      self.base / 'regression.svg', 'Synthetic result')
        self.assertEqual(result['n'], 5)
        self.assertEqual(result['status'], 'estimated')
        self.assertAlmostEqual(result['slope'], .8)
        self.assertAlmostEqual(result['intercept'], 1.4)
        self.assertAlmostEqual(result['r_squared'], .64)
        expected_p = 2 * stats.t.sf(.8 / np.sqrt(1.2 / 10), 3)
        self.assertAlmostEqual(result['p'], expected_p)
        grid, lower, upper = band.call_args.args[:3]
        mean = 1.4 + .8 * grid
        margin = stats.t.ppf(.975, 3) * np.sqrt(1.2 * (.2 + (grid - 2.) ** 2 / 10))
        np.testing.assert_allclose(lower, mean - margin)
        np.testing.assert_allclose(upper, mean + margin)
        self.assertEqual(band.call_args.kwargs['label'], '95% CI for mean')
        annotations = '\n'.join(text.get_text() for text in axes.texts)
        self.assertIn('R² = 0.640', annotations)
        self.assertIn('two-sided', annotations)
        self.assertIn('n = 5', annotations)
        self.assertTrue((self.base / 'regression.svg').is_file())

    def test_z_scored_predictor_retains_fit_statistics_in_displayed_units(self):
        covariates = [{'Age': x} for x in range(5)]
        coding = {'Age': {'transform': 'z-score', 'subtracted_mean': 2.,
                          'standard_deviation': np.sqrt(2.)}}
        figure, axes = plt.subplots()
        with patch('vlad.workflow.report.plt.subplots', return_value=(figure, axes)):
            result = _regional_figure([1., 3., 2., 5., 4.], covariates,
                                      {'Name': 'Age', 'Type': 'Numeric'}, coding,
                                      self.base / 'z-regression.svg', 'Synthetic result')
        self.assertAlmostEqual(result['slope'], .8 * np.sqrt(2.))
        self.assertAlmostEqual(result['intercept'], 3.)
        self.assertAlmostEqual(result['r_squared'], .64)
        self.assertEqual(axes.get_xlabel(), 'Age (z-score)')

    def test_undefined_regressions_do_not_fabricate_statistics_or_bands(self):
        cases = [([1., 2.], [3., 4.], 'fewer than three finite pairs'),
                 ([2., 2., 2.], [1., 3., 4.], 'constant predictor'),
                 ([1., 2., 3.], [4., 4., 4.], 'constant outcome')]
        for number, (x, y, reason) in enumerate(cases):
            with self.subTest(reason=reason):
                figure, axes = plt.subplots()
                with patch('vlad.workflow.report.plt.subplots', return_value=(figure, axes)), \
                        patch.object(axes, 'fill_between', wraps=axes.fill_between) as band:
                    result = _regional_figure(y, [{'Age': value} for value in x],
                                              {'Name': 'Age', 'Type': 'Numeric'}, {},
                                              self.base / f'unavailable-{number}.svg', 'Synthetic result')
                self.assertEqual(result['status'], 'unavailable')
                self.assertEqual(result['reason'], reason)
                self.assertIsNone(result['r_squared'])
                self.assertIsNone(result['p'])
                band.assert_not_called()
                self.assertTrue(any('unavailable' in text.get_text() for text in axes.texts))

    def test_slice_colors_raw_statistics_and_masks_large_nonsignificant_values(self):
        values = np.full((3, 3, 3), 1000., dtype=np.float32)
        significant = np.zeros(values.shape, dtype=bool)
        significant[1, 1, 1:3] = True
        values[1, 1, 1:3] = [2.5, 6.]
        image = nib.Nifti1Image(values, np.eye(4))
        display = Mock()
        with patch('vlad.workflow.report.plotting.plot_stat_map', return_value=display) as plot:
            _slice_figure(image, values, significant, None, self.base / 'slices.png',
                          'Raw t-statistic at corrected p < 0.05', 'Reds')
        shown = plot.call_args.args[0].get_fdata()
        np.testing.assert_array_equal(shown[significant], [2.5, 6.])
        self.assertTrue(np.all(shown[~significant] == 0))
        self.assertEqual(plot.call_args.kwargs['threshold'], 0.)
        self.assertEqual(plot.call_args.kwargs['resampling_interpolation'], 'nearest')
        self.assertEqual(plot.call_args.kwargs['vmin'], 0.)
        self.assertEqual(plot.call_args.kwargs['vmax'], 6.)
        self.assertFalse(plot.call_args.kwargs['symmetric_cbar'])
        self.assertEqual(display.savefig.call_count, 2)
        plt.close('all')

    def test_negative_statistics_use_a_symmetric_diverging_scale(self):
        values = np.zeros((2, 2, 2), dtype=np.float32)
        values[0, 0, :2] = [-5., 2.]
        significant = values != 0
        with patch('vlad.workflow.report.plotting.plot_stat_map', return_value=Mock()) as plot:
            _slice_figure(nib.Nifti1Image(values, np.eye(4)), values, significant, None,
                          self.base / 'signed.png', 'Raw t-statistic', 'Reds')
        self.assertEqual(plot.call_args.kwargs['cmap'], 'RdBu_r')
        self.assertEqual(plot.call_args.kwargs['vmin'], -5.)
        self.assertEqual(plot.call_args.kwargs['vmax'], 5.)
        self.assertTrue(plot.call_args.kwargs['symmetric_cbar'])
        plt.close('all')

    def test_matching_raw_statistics_are_loaded_instead_of_tfce_values(self):
        for statistic, label in [('tstat3', 't'), ('fstat2', 'F')]:
            with self.subTest(statistic=statistic):
                corrected_path = self.base / f'randomise_tfce_corrp_{statistic}.nii.gz'
                expected = np.arange(8., dtype=np.float32).reshape(2, 2, 2)
                image = nib.Nifti1Image(np.full(expected.shape, .99, dtype=np.float32), np.eye(4))
                nib.save(image, corrected_path)
                nib.save(nib.Nifti1Image(expected, image.affine), self.base / f'randomise_{statistic}.nii')
                nib.save(nib.Nifti1Image(expected + 1000, image.affine),
                         self.base / f'randomise_tfce_{statistic}.nii.gz')
                actual, actual_label = _raw_statistic_map(corrected_path, image)
                np.testing.assert_array_equal(actual, expected)
                self.assertEqual(actual_label, label)
                significant = expected > 3
                np.testing.assert_array_equal(_significant_statistics(corrected_path, image, significant),
                                              expected[significant])

    def test_raw_statistic_grid_mismatch_is_rejected(self):
        corrected_path = self.base / 'randomise_tfce_corrp_tstat1.nii.gz'
        image = nib.Nifti1Image(np.ones((2, 2, 2), dtype=np.float32), np.eye(4))
        shifted = np.eye(4)
        shifted[0, 3] = 2.
        nib.save(nib.Nifti1Image(np.ones(image.shape, dtype=np.float32), shifted),
                 self.base / 'randomise_tstat1.nii.gz')
        with self.assertRaisesRegex(ValueError, 'different grids'):
            _raw_statistic_map(corrected_path, image)


if __name__ == '__main__':
    unittest.main()
