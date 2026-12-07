"""Saved-run regeneration validates inputs and preserves statistical outputs."""
import hashlib
import json
from pathlib import Path
import unittest
from unittest.mock import patch

from tests import test_guided_report as fixture
from tests.test_guided_report_tabs import small_slice
from vlad.gui.report_regeneration import regenerate_saved_report, saved_report_session
from tests import test_gui_app as workspace


class SavedReportTests(unittest.TestCase):
    setUp = fixture.GuidedVisualReportTests.setUp

    def session(self):
        (self.output / 'plan.json').write_text(json.dumps(self.plan))
        data = {'status': 'succeeded', 'results': self.summary}
        (self.output / 'results.json').write_text(json.dumps(data))

    def test_regeneration_uses_selected_run_and_preserves_analysis(self):
        self.session()
        files = [self.stat, self.raw_stat, self.output / 'NAA/signals.nii.gz', self.output / 'plan.json', self.output / 'results.json']
        before = {str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
        (self.output / 'report.html').write_text('previous report')
        (self.output / 'report_assets').mkdir()
        (self.output / 'report_assets/old.txt').write_text('previous asset')
        with patch('vlad.workflow.report._slice_figure', side_effect=small_slice):
            result = regenerate_saved_report(self.output)
        self.assertIn('role="tab"', Path(result['report']).read_text())
        backup = Path(result['previous_report'])
        self.assertEqual((backup / 'report.html').read_text(), 'previous report')
        self.assertEqual((backup / 'report_assets/old.txt').read_text(), 'previous asset')
        self.assertEqual(before, {str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in files})

    def test_missing_or_prepared_results_are_rejected_before_writing(self):
        with self.assertRaisesRegex(ValueError, 'plan.json'):
            saved_report_session(self.output)
        self.session()
        (self.output / 'results.json').write_text(json.dumps({'status': 'prepared', 'results': []}))
        with self.assertRaisesRegex(ValueError, 'No completed'):
            regenerate_saved_report(self.output)
        self.assertFalse((self.output / '.report-history').exists())

    def test_relocated_results_are_resolved_inside_selected_folder(self):
        self.session()
        data = json.loads((self.output / 'results.json').read_text())
        data['results'][0]['map'] = '/old/machine/NAA/' + self.stat.name
        (self.output / 'results.json').write_text(json.dumps(data))
        root, plan, results = saved_report_session(self.output)
        self.assertEqual(root, self.output)
        self.assertEqual(plan['output_dir'], str(self.output))
        self.assertEqual(results[0]['map'], str(self.stat))

    def test_result_traversal_is_rejected(self):
        self.session()
        data = json.loads((self.output / 'results.json').read_text())
        data['results'][0]['analyte'] = '../../outside'
        (self.output / 'results.json').write_text(json.dumps(data))
        with self.assertRaisesRegex(ValueError, 'outside'):
            saved_report_session(self.output)


class ReportRegenerationInterfaceTests(unittest.TestCase):
    setUp = workspace.BrowserWorkspaceTests.setUp
    app = workspace.BrowserWorkspaceTests.app

    def test_third_interface_regenerates_once_and_delivers_html_to_new_tab_control(self):
        root = self.folder / 'completed'
        (root / 'NAA').mkdir(parents=True)
        (root / 'plan.json').write_text('{}')
        stat = root / 'NAA/randomise_tfce_corrp_tstat1.nii.gz'
        stat.touch()
        (root / 'results.json').write_text(json.dumps({'status': 'succeeded', 'results': [
            {'metabolite': 'NAA', 'map': str(stat)}]}))
        markup = '<!doctype html><html><body>Updated report</body></html>'
        (root / 'report.html').write_text(markup)
        def control(**args):
            if args['folder'] == str(root) and args['request_id'] is None:
                return {'folder': str(root), 'request_id': 'clicked-1'}
            return None
        with patch('vlad.gui.report_regeneration._report_control', side_effect=control) as component, \
             patch('vlad.gui.report_regeneration.regenerate_saved_report', return_value={'report': str(root / 'report.html')}) as regenerate:
            app = self.app()
            app.selectbox(key='interface_mode').set_value('Regenerate report').run()
            self.assertFalse(app.exception)
            app.text_input(key='regenerate_results_folder').set_value(str(root)).run()
            self.assertFalse(app.exception)
            self.assertFalse(app.error)
            regenerate.assert_called_once_with(str(root))
            self.assertEqual(component.call_args.kwargs['report_html'], markup)
            app.run()
            regenerate.assert_called_once()
            self.assertEqual(app.session_state['regenerated_report']['request_id'], 'clicked-1')


if __name__ == '__main__':
    unittest.main()
