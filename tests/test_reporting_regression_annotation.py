"""Numeric regional plot annotations describe the displayed finite-pair OLS fit."""

from types import SimpleNamespace
import unittest
from unittest.mock import patch

import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
import numpy as np
import pandas as pd

from vlad.reporting.plots import randomise_figure


class RegressionAnnotationTests(unittest.TestCase):
    def plot(self, frame, *, grouped=False, statistics=None):
        data = SimpleNamespace(combined=frame, group_column='Group' if grouped else None,
                               group_levels=['F', 'M'] if grouped else [], main_variables=['Score'])
        region = SimpleNamespace(column='signal', metabolite='NAA', label='NAA regional signal')
        statistics = statistics or {'method': 'Pearson correlation (two-sided)', 'p': .12345}
        with patch('vlad.reporting.plots._svg', side_effect=lambda figure: figure):
            figure = randomise_figure(data, region, statistics)
        self.addCleanup(plt.close, figure)
        return figure.axes[0]

    def test_r_squared_uses_shown_complete_pairs_and_preserves_p_and_confidence_band(self):
        frame = pd.DataFrame({'Score': [0., 1., 2., 3., 4., np.nan, 100.],
                              'signal': [1.1, 1.7, 3.4, 3.8, 5.3, 99., np.nan]})
        x, y = frame.loc[:4, 'Score'].to_numpy(), frame.loc[:4, 'signal'].to_numpy()
        coefficients = np.linalg.lstsq(np.column_stack([np.ones(len(x)), x]), y, rcond=None)[0]
        residual = y - coefficients[0] - coefficients[1] * x
        expected = 1 - np.sum(residual ** 2) / np.sum((y - y.mean()) ** 2)
        ax = self.plot(frame, statistics={'method': 'Pearson correlation (two-sided)', 'p': .12345,
                                          'regression': {'r_squared': .01}})
        self.assertIn(f'R²={expected:.4g}', ax.get_title())
        self.assertIn('p=0.1235', ax.get_title())
        self.assertEqual(len(ax.lines), 1)
        self.assertTrue(any(isinstance(collection, PolyCollection) for collection in ax.collections))

    def test_constant_response_reports_unavailable_r_squared(self):
        ax = self.plot(pd.DataFrame({'Score': [0., 1., 2., 3.], 'signal': [5., 5., 5., 5.]}))
        self.assertIn('R² unavailable', ax.get_title())

    def test_group_boxplots_do_not_get_regression_statistics(self):
        frame = pd.DataFrame({'Group': ['F', 'F', 'M', 'M'], 'signal': [1., 2., 3., 5.]})
        ax = self.plot(frame, grouped=True, statistics={'method': 'Welch t-test', 'p': .02})
        self.assertIn('p=0.02', ax.get_title())
        self.assertNotIn('R²', ax.get_title())


if __name__ == '__main__':
    unittest.main()
