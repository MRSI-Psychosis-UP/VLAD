"""Regenerate a completed guided run without changing inference outputs."""
from datetime import datetime
import json
from pathlib import Path
import shutil
import uuid

import streamlit as st
import streamlit.components.v1 as components

from vlad.gui.file_picker import path_input
from vlad.workflow.core import local_nifti_path
from vlad.workflow.report import generate_guided_report


def saved_report_session(folder):
    root = local_nifti_path(folder).resolve()
    if not root.is_dir():
        raise ValueError('Choose an existing completed results folder.')
    for name in ('plan.json', 'results.json'):
        if not (root / name).is_file():
            raise ValueError(f'The results folder needs {name}. Select the run folder, not its parent or a metabolite subfolder.')
    plan = json.loads((root / 'plan.json').read_text())
    metadata = json.loads((root / 'results.json').read_text())
    if not isinstance(plan, dict) or not isinstance(metadata, dict):
        raise ValueError('The saved plan and results metadata must be JSON objects.')
    results = metadata.get('results', [])
    if metadata.get('status') not in (None, 'succeeded') or not isinstance(results, list) or not results:
        raise ValueError('No completed statistical results are available in this folder. Preparation-only runs cannot be regenerated as results.')
    remapped, available = [], 0
    views = {item['id']: item.get('view', 'raw') for item in plan.get('data', {}).get('analytes', [])}
    legacy_raw = 'unprefixed metabolite and ratio analyses use raw stacks' in metadata.get('note', '')
    for result in results:
        if not isinstance(result, dict):
            raise ValueError('Each saved result must identify a statistical map.')
        local = root / result.get('analyte', result['metabolite']) / Path(result['map']).name
        if not local.resolve().is_relative_to(root):
            raise ValueError('A saved result path is outside the selected results folder.')
        record = {**result, 'map': str(local)}
        if legacy_raw and 'signal_stack' not in record and views.get(result.get('analyte', result['metabolite']), 'raw') == 'raw':
            record['signal_stack'] = 'signals_raw.nii.gz'
        remapped.append(record)
        available += local.is_file()
    if not available:
        raise ValueError('The saved statistical maps are missing from this results folder.')
    plan['output_dir'] = str(root)
    return root, plan, remapped


def regenerate_saved_report(folder, multiple_comparisons=None):
    root, plan, results = saved_report_session(folder)
    if multiple_comparisons is not None:
        from vlad.workflow.multiplicity import METHODS
        if multiple_comparisons not in METHODS:
            raise ValueError('Unknown across-test multiple-comparison method.')
        plan.setdefault('randomise', {})['multiple_comparisons'] = multiple_comparisons
    backup = None
    if (root / 'report.html').exists() or (root / 'report_assets').exists():
        backup = root / '.report-history' / (datetime.now().strftime('%Y%m%d-%H%M%S') + '-' + uuid.uuid4().hex[:8])
        backup.mkdir(parents=True)
        if (root / 'report.html').is_file():
            shutil.copy2(root / 'report.html', backup / 'report.html')
        if (root / 'report_assets').is_dir():
            shutil.copytree(root / 'report_assets', backup / 'report_assets')
    manifest = generate_guided_report(plan, root, results)
    return {**manifest, 'previous_report': str(backup) if backup else None}


_report_control = components.declare_component(
    'vlad_regenerate_report', path=str(Path(__file__).with_name('report_control')))


def render_report_regeneration():
    st.header('Regenerate report')
    st.caption('Select a completed guided-workflow results folder containing plan.json, results.json and the saved statistical maps. No permutations are rerun.')
    folder = path_input('Results folder', key='regenerate_results_folder', kind='directory')
    from vlad.workflow.multiplicity import METHODS
    choice = st.selectbox('Across metabolites and contrasts', ['saved', *METHODS],
                          format_func=lambda key: 'Use saved setting' if key == 'saved' else METHODS[key],
                          key='regenerate_multiple_comparisons',
                          help='Adjusts one global p-value per metabolite/contrast (the minimum spatially FWE-corrected p). '
                               'TFCE and voxelwise outputs form separate families. BH assumes independence or positive '
                               'dependence; BY allows arbitrary dependence.')
    ready = False
    if folder.strip():
        try:
            root, _, results = saved_report_session(folder)
            ready = True
            st.info(f'{len(results)} saved tests found in {root}')
        except (OSError, ValueError, KeyError, TypeError) as exc:
            st.error(str(exc))
    state = st.session_state.get('regenerated_report', {})
    current = state if state.get('folder') == folder and state.get('method', 'saved') == choice else {}
    event = _report_control(
        disabled=not ready, folder=folder, method=choice, report_html=current.get('html'),
        request_id=current.get('request_id'), error=current.get('error'),
        key='regenerate_report_control', default=None)
    if (ready and isinstance(event, dict) and event.get('folder') == folder
            and event.get('method', 'saved') == choice
            and event.get('request_id') != current.get('request_id')):
        request_id = event.get('request_id')
        if request_id:
            try:
                with st.spinner('Regenerating report from saved results…'):
                    manifest = (regenerate_saved_report(folder) if choice == 'saved'
                                else regenerate_saved_report(folder, multiple_comparisons=choice))
                path = Path(manifest['report'])
                st.session_state['regenerated_report'] = dict(
                    folder=folder, method=choice, request_id=request_id, html=path.read_text(), path=str(path))
            except (OSError, ValueError, KeyError, TypeError) as exc:
                st.session_state['regenerated_report'] = dict(folder=folder, method=choice, request_id=request_id, error=str(exc))
            st.rerun()
    if current.get('path'):
        st.success('Report regenerated. It opens in the new browser tab; use the open link if popups are blocked.')
        st.caption(current['path'])
        st.download_button('Download regenerated report', current['html'], file_name='report.html', mime='text/html')
    elif current.get('error'):
        st.error(current['error'])
