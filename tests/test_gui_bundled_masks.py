"""Use fitted masks bundled with a signal derivative through the GUI."""
import json
import os
from pathlib import Path
import shutil
from unittest.mock import patch

import nibabel as nib
import numpy as np
import streamlit as st

import test_gui_wizard as wizard_tests
from test_workflow_guided import GuidedFixture


class BundledMaskInterfaceTests(GuidedFixture):
    app = wizard_tests.GuidedInterfaceTests.app
    healthy = wizard_tests.GuidedInterfaceTests.healthy
    click = wizard_tests.GuidedInterfaceTests.click
    page = wizard_tests.GuidedInterfaceTests.page
    load_data = wizard_tests.GuidedInterfaceTests.load_data

    def setUp(self):
        super().setUp()
        env = patch.dict(os.environ, {'VLAD_GUI_STATE_DIR': str(self.base / 'jobs'),
                                     'VLAD_HOME': str(wizard_tests.ROOT)})
        env.start()
        self.addCleanup(env.stop)
        for target in ('vlad.gui.wizard.available_cpu_threads',
                       'vlad.workflow.parallel.available_cpu_threads'):
            cpu_count = patch(target, return_value=8)
            cpu_count.start()
            self.addCleanup(cpu_count.stop)
        st.cache_resource.clear()
        self.addCleanup(st.cache_resource.clear)

    def common_mask(self, affine=None):
        path = self.inputs / 'analysis_mask.nii.gz'
        nib.save(nib.Nifti1Image(np.ones((2, 2, 2)), np.eye(4) if affine is None else affine), path)
        return path

    def gauge_data(self):
        app = self.app()
        self.load_data(app)
        app.text_input(key='wf_metabolites').set_value('z_NAA z_CrPCr').run()
        self.click(app, 'Load NIfTI paths')
        self.page(app, 1)
        return app

    def test_common_bundle_fills_and_validates_all_gauge_masks_only_after_click(self):
        mask = self.common_mask()
        app = self.gauge_data()
        self.assertEqual(app.radio(key='wf_mask_mode').value, 'Construct from quality maps')
        self.assertNotIn('mask_check', app.session_state['guided_workflow'])
        self.click(app, 'Use masks from signal folder')
        self.assertEqual(app.radio(key='wf_mask_mode').value, 'Precomputed mask per metabolite')
        for key in ('wf_mask_z-NAA', 'wf_mask_z-CrPCr'):
            self.assertEqual(app.text_input(key=key).value, str(mask))
        state = app.session_state['guided_workflow']
        self.assertEqual(state['mask']['mode'], 'precomputed')
        self.assertIn('mask_check', state)

    def test_per_metabolite_bundle_uses_source_masks_for_gauge_outputs(self):
        root = self.inputs / 'group/qmask'
        root.mkdir(parents=True)
        expected = {}
        for met in ('NAA', 'CrPCr'):
            path = root / f'space-mni_met-{met}_res-5_desc-qmask_mrsi.nii.gz'
            nib.save(nib.Nifti1Image(np.ones((2, 2, 2)), np.eye(4)), path)
            expected[f'z-{met}'] = str(path)
        app = self.gauge_data()
        self.click(app, 'Use masks from signal folder')
        for met, path in expected.items():
            self.assertEqual(app.text_input(key='wf_mask_' + met).value, path)
        self.assertEqual(app.session_state['guided_workflow']['mask']['precomputed'], expected)
        self.assertIn('mask_check', app.session_state['guided_workflow'])

    def test_existing_manual_choices_are_preserved_until_bundle_button_is_pressed(self):
        bundled = self.common_mask()
        manual = self.base / 'manual-mask.nii.gz'
        nib.save(nib.Nifti1Image(np.ones((2, 2, 2)), np.eye(4)), manual)
        app = self.gauge_data()
        app.radio(key='wf_mask_mode').set_value('Precomputed mask per metabolite').run()
        for key in ('wf_mask_z-NAA', 'wf_mask_z-CrPCr'):
            app.text_input(key=key).set_value(str(manual))
        app.run()
        self.click(app, 'Load masks')
        self.page(app, 0)
        self.page(app, 1)
        for key in ('wf_mask_z-NAA', 'wf_mask_z-CrPCr'):
            self.assertEqual(app.text_input(key=key).value, str(manual))
        self.click(app, 'Use masks from signal folder')
        for key in ('wf_mask_z-NAA', 'wf_mask_z-CrPCr'):
            self.assertEqual(app.text_input(key=key).value, str(bundled))

    def test_bundle_with_real_affine_mismatch_shows_error_without_validation(self):
        shifted = np.eye(4)
        shifted[0, 3] = 1.
        self.common_mask(shifted)
        app = self.gauge_data()
        next(button for button in app.button if button.label == 'Use masks from signal folder').click().run()
        self.assertFalse(app.exception)
        self.assertTrue(any('grid' in item.value.lower() or 'affine' in item.value.lower()
                            for item in app.error))
        self.assertNotIn('mask_check', app.session_state['guided_workflow'])

    def test_parent_folder_with_multiple_versions_warns_without_excluding_rows(self):
        parent = self.base / 'versions'
        first, second = parent / 'first', parent / 'second'
        first.mkdir(parents=True)
        second.mkdir()
        for path in self.inputs.glob('*_desc-signal_mrsi.nii.gz'):
            shutil.copyfile(path, first / path.name)
            shutil.copyfile(path, second / path.name.replace('_desc-signal_', '_desc-alternate_'))
        app = self.app()
        self.load_data(app)
        app.text_input(key='wf_images').set_value(str(parent))
        app.text_input(key='wf_desc').set_value('').run()
        self.click(app, 'Load NIfTI paths')
        rows = app.session_state['guided_workflow']['signals']['rows']
        self.assertTrue(all(not row['complete'] and not row['missing'] for row in rows))
        table = next(widget.value for widget in app.data_editor if 'Images found' in widget.value)
        self.assertEqual(table['Status'].tolist(), ['🟠 Check NIfTI'] * len(self.visits))
        self.assertFalse(table['Exclude'].any())
        self.assertTrue(any('multiple matching signal maps' in item.value for item in app.warning))
        self.assertTrue(any('8 observations · 8 included · 0 excluded' in item.value for item in app.caption))

        app.text_input(key='wf_desc').set_value('signal').run()
        self.click(app, 'Load NIfTI paths')
        self.assertTrue(all(row['complete'] for row in app.session_state['guided_workflow']['signals']['rows']))
        self.assertFalse(any('multiple matching signal maps' in item.value for item in app.warning))

        app.text_input(key='wf_images').set_value(str(first))
        app.text_input(key='wf_desc').set_value('').run()
        self.click(app, 'Load NIfTI paths')
        self.assertTrue(all(row['complete'] for row in app.session_state['guided_workflow']['signals']['rows']))
        table = next(widget.value for widget in app.data_editor if 'Images found' in widget.value)
        self.assertEqual(table['Status'].tolist(), ['🟢 Included'] * len(self.visits))

    def test_bundled_mask_choice_survives_navigation_and_replaces_generated_quality_command(self):
        mask = self.common_mask()
        app = self.gauge_data()
        self.click(app, 'Load quality paths')
        for step in (2, 3, 4, 5):
            self.page(app, step)
        app.text_input(key='wf_output').set_value(str(self.base / 'study'))
        app.text_input(key='wf_run_name').set_value('BundledMasks').run()
        self.click(app, 'Generate command')
        old_path = Path(app.session_state['guided_workflow']['generated_command']['plan_path'])
        old_bytes = old_path.read_bytes()
        self.assertEqual(json.loads(old_bytes)['mask']['mode'], 'quality')

        self.page(app, 1)
        self.assertNotIn('generated_command', app.session_state['guided_workflow'])
        self.click(app, 'Use masks from signal folder')
        for step in (2, 0, 1):
            self.page(app, step)
            self.assertEqual(app.session_state['guided_workflow']['mask']['mode'], 'precomputed')
        self.assertEqual(app.radio(key='wf_mask_mode').value, 'Precomputed mask per metabolite')
        for key in ('wf_mask_z-NAA', 'wf_mask_z-CrPCr'):
            self.assertEqual(app.text_input(key=key).value, str(mask))
        for step in (2, 3, 4, 5):
            self.page(app, step)
            self.assertEqual(app.session_state['guided_workflow']['mask']['mode'], 'precomputed')
        self.assertFalse(app.code)
        self.click(app, 'Generate command')
        new_path = Path(app.session_state['guided_workflow']['generated_command']['plan_path'])
        self.assertNotEqual(new_path, old_path)
        plan = json.loads(new_path.read_text())
        self.assertEqual(plan['mask']['mode'], 'precomputed')
        self.assertEqual(plan['mask']['precomputed'], {'z-NAA': str(mask), 'z-CrPCr': str(mask)})
        self.assertTrue(all(not row['quality'] for row in plan['rows']))
        self.assertFalse(any(any(f'_desc-{desc}_' in path for desc in ('snr', 'fwhm', 'crlb'))
                             for path in plan['sources']))
        self.assertEqual(old_path.read_bytes(), old_bytes)
        self.assertIn(str(new_path), app.code[0].value)
