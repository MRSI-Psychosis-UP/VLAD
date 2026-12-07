"""Checks for the specified subject-specific spatial common gauge."""
import unittest

import numpy as np

from vlad.workflow.gauge import subject_gauge


class SubjectGaugeTests(unittest.TestCase):
    def setUp(self):
        self.mask = np.ones((2, 2, 1), dtype=bool)
        self.maps = np.array([[0., 1., 2., 3.],
                              [4., 1., 3., 2.],
                              [2., 8., 1., 4.]]).reshape(3, 2, 2, 1)

    def test_exact_subject_formula_includes_all_metabolites(self):
        original = self.maps.copy()
        values = self.maps.reshape(3, -1)
        means = values.mean(axis=1)
        stds = values.std(axis=1, ddof=0)
        expected_z = ((values - means[:, None]) / stds[:, None]).reshape(self.maps.shape)
        expected_gauge = expected_z.mean(axis=0)
        result = subject_gauge(self.maps, self.mask)
        np.testing.assert_allclose(result['mean'], means)
        np.testing.assert_allclose(result['std'], stds)
        np.testing.assert_allclose(result['z'], expected_z, atol=1e-15)
        np.testing.assert_allclose(result['gauge'], expected_gauge, atol=1e-15)
        np.testing.assert_allclose(result['corrected'], expected_z - expected_gauge, atol=1e-15)
        np.testing.assert_array_equal(self.maps, original)
        # A valid input value of zero is standardized normally, not erased.
        self.assertNotEqual(result['z'][0, 0, 0, 0], 0.)
        self.assertNotEqual(result['corrected'][0, 0, 0, 0], 0.)

    def test_spatial_and_cross_metabolite_invariants(self):
        result = subject_gauge(self.maps, self.mask)
        z = result['z'][:, self.mask]
        corrected = result['corrected'][:, self.mask]
        np.testing.assert_allclose(z.mean(axis=1), 0., atol=1e-15)
        np.testing.assert_allclose(z.std(axis=1, ddof=0), 1., atol=1e-15)
        np.testing.assert_allclose(corrected.mean(axis=0), 0., atol=1e-15)
        np.testing.assert_allclose(corrected.mean(axis=1), 0., atol=1e-15)

    def test_subjects_are_independent(self):
        before = subject_gauge(self.maps, self.mask)
        other_subject = self.maps.copy()
        other_subject[0] = other_subject[0, ::-1]
        other = subject_gauge(other_subject, self.mask)
        after = subject_gauge(self.maps, self.mask)
        self.assertFalse(np.allclose(before['gauge'], other['gauge']))
        for key in before:
            np.testing.assert_array_equal(before[key], after[key])

    def test_positive_scale_and_offset_do_not_change_subject_gauge(self):
        result = subject_gauge(self.maps, self.mask)
        transformed = (self.maps * np.array([1000., .02, 4.])[:, None, None, None]
                       + np.array([78., -2., 500.])[:, None, None, None])
        other = subject_gauge(transformed, self.mask)
        for key in ('z', 'gauge', 'corrected'):
            np.testing.assert_allclose(other[key], result[key], atol=1e-13)

    def test_background_does_not_contribute_to_spatial_statistics(self):
        mask = np.zeros((2, 3, 1), dtype=bool)
        mask[:, :2] = True
        maps = np.full((3, 2, 3, 1), np.nan)
        maps[:, :, :2] = self.maps
        result = subject_gauge(maps, mask)
        expected = subject_gauge(self.maps, self.mask)
        np.testing.assert_allclose(result['mean'], expected['mean'])
        np.testing.assert_allclose(result['std'], expected['std'])
        for key in ('z', 'corrected'):
            np.testing.assert_allclose(result[key][:, mask], expected[key][:, self.mask])
            np.testing.assert_array_equal(result[key][:, ~mask], 0.)
        np.testing.assert_array_equal(result['gauge'][~mask], 0.)
        np.testing.assert_allclose(result['gauge'][mask], expected['gauge'][self.mask])

    def test_identical_maps_have_zero_corrected_signal(self):
        maps = np.repeat(self.maps[:1], 2, axis=0)
        np.testing.assert_allclose(subject_gauge(maps, self.mask)['corrected'], 0., atol=1e-15)

    def test_invalid_maps_and_regions_are_rejected(self):
        with self.assertRaisesRegex(ValueError, 'at least two metabolite'):
            subject_gauge(self.maps[:1], self.mask)
        with self.assertRaisesRegex(ValueError, '3D'):
            subject_gauge(self.maps, self.mask[..., None])
        with self.assertRaisesRegex(ValueError, 'at least two voxels'):
            subject_gauge(self.maps, np.zeros_like(self.mask))
        invalid_mask = self.mask.astype(float)
        invalid_mask[0, 0, 0] = np.nan
        with self.assertRaisesRegex(ValueError, 'finite and binary'):
            subject_gauge(self.maps, invalid_mask)
        constant = self.maps.copy()
        constant[1] = 2.
        with self.assertRaisesRegex(ValueError, 'nonconstant'):
            subject_gauge(constant, self.mask)
        nonfinite = self.maps.copy()
        nonfinite[1, 0, 0, 0] = np.nan
        with self.assertRaisesRegex(ValueError, 'finite metabolite'):
            subject_gauge(nonfinite, self.mask)


if __name__ == '__main__':
    unittest.main()
