"""Significant coverage uses each result's actual tested population mask."""

from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import nibabel as nib
import numpy as np

from vlad.workflow.runner import _analyse_metabolite


class WorkflowCoverageTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(prefix='vlad-coverage-')
        self.addCleanup(temporary.cleanup)
        self.output = Path(temporary.name)
        self.directory = self.output / 'NAA'
        self.directory.mkdir()
        self.affine = np.diag([5., 5., 5., 1.])
        self.mask = np.zeros((3, 3, 3), dtype=np.uint8)
        self.mask.ravel()[:20] = 1
        nib.save(nib.Nifti1Image(self.mask, self.affine), self.directory / 'population_mask.nii.gz')
        self.plan = {
            'output_dir': str(self.output),
            'data': {'metabolites': ['NAA']},
            'model': {'contrast_labels': ['positive effect'], 'contrasts': [[0., 1.]]},
            'randomise': {'permutations': 500, 'tfce': True, 'nthread': 1},
        }

    def write_result(self, values, *, affine=None, statistic='tstat1'):
        path = self.directory / f'randomise_tfce_corrp_{statistic}.nii.gz'
        nib.save(nib.Nifti1Image(np.asarray(values, dtype=np.float64),
                               self.affine if affine is None else affine), path)
        return path

    def analyse(self):
        with patch('vlad.workflow.runner._run_randomise', return_value=500) as run:
            rows = _analyse_metabolite(self.plan, 'NAA', '/fake/randomise', {})
        run.assert_called_once()
        return rows

    def test_coverage_is_percentage_of_tested_mask_and_ignores_background(self):
        values = np.zeros(self.mask.shape)
        values.ravel()[:2] = (.99, .98)
        values.ravel()[20:] = 1.  # Background cannot inflate the numerator.
        self.write_result(values)
        result, = self.analyse()
        self.assertEqual(result['tested_mask_voxels'], 20)
        self.assertEqual(result['voxels_p_lt_0.05'], 2)
        self.assertEqual(result['coverage_percent_p_lt_0.05'], 10.)

    def test_strict_p_threshold_excludes_boundary_and_nonfinite_values(self):
        values = np.zeros(self.mask.shape)
        values.ravel()[:5] = (.95, np.nextafter(.95, 1.), np.nan, np.inf, -np.inf)
        self.write_result(values)
        result, = self.analyse()
        self.assertEqual(result['voxels_p_lt_0.05'], 1)
        self.assertEqual(result['coverage_percent_p_lt_0.05'], 5.)
        self.assertEqual(result['voxels_p_le_0.05'], 2)

    def test_no_significant_voxels_has_zero_coverage(self):
        self.write_result(np.full(self.mask.shape, .9))
        result, = self.analyse()
        self.assertEqual(result['tested_mask_voxels'], 20)
        self.assertEqual(result['voxels_p_lt_0.05'], 0)
        self.assertEqual(result['coverage_percent_p_lt_0.05'], 0.)

    def test_corrected_map_must_share_mask_shape_and_affine(self):
        shifted = self.affine.copy()
        shifted[0, 3] = 2.
        for shape, affine in [((4, 3, 3), self.affine), (self.mask.shape, shifted)]:
            with self.subTest(shape=shape, affine=affine):
                self.write_result(np.ones(shape), affine=affine)
                with self.assertRaisesRegex(ValueError, 'grid/affine'):
                    self.analyse()

    def test_f_test_uses_the_same_mask_coverage(self):
        self.plan['model'].update(ftests=[[1]], ftest_labels=['omnibus effect'])
        values = np.zeros(self.mask.shape)
        values.ravel()[:4] = .99
        self.write_result(values, statistic='fstat1')
        result, = self.analyse()
        self.assertEqual(result['contrast'], 'omnibus effect')
        self.assertEqual(result['voxels_p_lt_0.05'], 4)
        self.assertEqual(result['coverage_percent_p_lt_0.05'], 20.)

    def test_empty_or_nonbinary_mask_does_not_publish_coverage(self):
        self.write_result(np.ones(self.mask.shape))
        for values in (np.zeros(self.mask.shape), np.full(self.mask.shape, .5)):
            with self.subTest(mask_value=float(values.flat[0])):
                nib.save(nib.Nifti1Image(values, self.affine), self.directory / 'population_mask.nii.gz')
                with self.assertRaisesRegex(ValueError, 'nonempty, finite and binary'):
                    self.analyse()


if __name__ == '__main__':
    unittest.main()
