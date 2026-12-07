"""Gauge workflow checks for map aliases, common masks and map contrasts."""
import json

import nibabel as nib
import numpy as np

from test_workflow_guided import GuidedFixture
from vlad.gui.wizard import _mask_identity, compile_plan
from vlad.workflow.core import scan_signals
from vlad.workflow.runner import execute, randomise_command


class SubjectGaugeWorkflowTests(GuidedFixture):
    def gauge_plan(self, tokens, name, masks=None):
        state = self.state()
        state['data'] = {**self.data, 'metabolites': tokens}
        state['signals'] = scan_signals(state['data'], self.visits)
        mapping = {}
        for item in state['signals']['analytes']:
            values = np.ones((2, 2, 2), dtype=np.uint8)
            if masks and item['id'] in masks:
                values = masks[item['id']]
            path = self.base / f'{name}-{item["id"]}-mask.nii.gz'
            nib.save(nib.Nifti1Image(values, np.eye(4)), path)
            mapping[item['id']] = str(path)
        state['mask'] = {'mode': 'precomputed', 'coverage': 100., 'precomputed': mapping}
        state['mask_check'] = _mask_identity(state)
        return compile_plan(state, self.base / name)

    def test_raw_and_gauge_aliases_count_one_source_in_the_common_gauge(self):
        pair = self.gauge_plan(['z_NAA', 'z_CrPCr'], 'pair')
        aliases = self.gauge_plan(['NAA', 'z_NAA', 'z_CrPCr'], 'aliases')
        execute(pair, prepare_only=True)
        execute(aliases, prepare_only=True)
        metadata = json.loads((self.base / 'aliases/gauge_metadata.json').read_text())
        self.assertEqual(len(metadata['unique_gauge_inputs']), 2)
        np.testing.assert_array_equal(
            nib.load(self.base / 'aliases/gauge_term.nii.gz').get_fdata(),
            nib.load(self.base / 'pair/gauge_term.nii.gz').get_fdata())
        for met in ('z-NAA', 'z-CrPCr'):
            np.testing.assert_array_equal(
                nib.load(self.base / f'aliases/{met}/signals.nii.gz').get_fdata(),
                nib.load(self.base / f'pair/{met}/signals.nii.gz').get_fdata())

    def test_common_gauge_region_restricts_gauge_outputs_and_preserves_raw_analysis(self):
        naa = np.ones((2, 2, 2), dtype=np.uint8)
        cr = naa.copy()
        naa[0, 0, 0] = 0
        cr[1, 1, 1] = 0
        common = (naa & cr).astype(bool)
        plan = self.gauge_plan(['NAA', 'z_NAA', 'z_CrPCr'], 'intersection',
                               {'z-NAA': naa, 'z-CrPCr': cr})
        execute(plan, prepare_only=True)
        root = self.base / 'intersection'
        np.testing.assert_array_equal(nib.load(root / 'gauge_common_mask.nii.gz').get_fdata(), common)
        np.testing.assert_array_equal(nib.load(root / 'NAA/population_mask.nii.gz').get_fdata(), 1.)
        for met in ('z-NAA', 'z-CrPCr'):
            np.testing.assert_array_equal(nib.load(root / met / 'population_mask.nii.gz').get_fdata(), common)
            for image in ('gauge_z.nii.gz', 'signals.nii.gz'):
                data = nib.load(root / met / image).get_fdata()
                np.testing.assert_array_equal(data[~common], 0.)
        command = randomise_command(plan, 'NAA')
        self.assertEqual(command[command.index('-i') + 1], str(root / 'NAA/signals_raw.nii.gz'))
        raw = nib.load(root / 'NAA/signals_raw.nii.gz').get_fdata()
        for index, row in enumerate(plan['rows']):
            np.testing.assert_array_equal(raw[..., index], nib.load(row['images']['NAA']).get_fdata())
        corrected = np.stack([nib.load(root / met / 'signals.nii.gz').get_fdata()
                              for met in ('z-NAA', 'z-CrPCr')])
        np.testing.assert_allclose(corrected.mean(axis=0)[common], 0., atol=1e-7)

    def test_gauge_contrast_is_difference_of_corrected_maps_on_the_common_region(self):
        naa = np.ones((2, 2, 2), dtype=np.uint8)
        cr = naa.copy()
        contrast_mask = naa.copy()
        naa[0, 0, 0] = 0
        cr[1, 1, 1] = 0
        contrast_mask[0, 1, 0] = 0
        contrast_id = 'contrast-plus-NAA-minus-CrPCr'
        plan = self.gauge_plan(['z_NAA', 'z_CrPCr', 'zNAA-zCrPCr'], 'contrast',
                               {'z-NAA': naa, 'z-CrPCr': cr, contrast_id: contrast_mask})
        execute(plan, prepare_only=True)
        root = self.base / 'contrast'
        difference = (nib.load(root / 'z-NAA/signals.nii.gz').get_fdata()
                      - nib.load(root / 'z-CrPCr/signals.nii.gz').get_fdata())
        actual = nib.load(root / contrast_id / 'signals.nii.gz').get_fdata()
        np.testing.assert_allclose(actual, difference, rtol=1e-6, atol=1e-7)
        expected_mask = naa.astype(bool) & cr.astype(bool) & contrast_mask.astype(bool)
        np.testing.assert_array_equal(nib.load(root / contrast_id / 'population_mask.nii.gz').get_fdata(),
                                      expected_mask)
        command = randomise_command(plan, contrast_id)
        self.assertEqual(command[command.index('-i') + 1], str(root / contrast_id / 'signals.nii.gz'))
