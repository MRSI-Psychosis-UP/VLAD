"""Adjust global test p-values across metabolites and contrasts."""
import numpy as np

METHODS = {
    'none': 'None', 'bonferroni': 'Bonferroni (FWER)', 'holm': 'Holm (FWER)',
    'fdr_bh': 'Benjamini–Hochberg (FDR)', 'fdr_by': 'Benjamini–Yekutieli (FDR)',
}


def adjust_test_pvalues(values, method='none'):
    if method not in METHODS:
        raise ValueError('Unknown across-test multiple-comparison method.')
    p = np.asarray(values, dtype=float)
    if p.ndim != 1 or not np.isfinite(p).all() or np.any((p < 0) | (p > 1)):
        raise ValueError('Test p-values must be a finite vector between zero and one.')
    if not len(p) or method == 'none':
        return p.copy()
    if method == 'bonferroni':
        return np.minimum(1., p * len(p))
    if method == 'holm':
        order = np.argsort(p, kind='stable')
        adjusted = np.empty_like(p)
        adjusted[order] = np.minimum(1., np.maximum.accumulate(p[order] * np.arange(len(p), 0, -1)))
        return adjusted
    order = np.argsort(p, kind='stable')
    scaled = p[order] * len(p) / np.arange(1, len(p) + 1)
    if method == 'fdr_by':
        scaled *= np.sum(1. / np.arange(1, len(p) + 1))
    adjusted = np.empty_like(p)
    adjusted[order] = np.minimum(1., np.minimum.accumulate(scaled[::-1])[::-1])
    return adjusted
