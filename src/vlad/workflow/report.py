"""Self-contained visual report for guided MRSI and DWI Randomise runs."""

from __future__ import annotations

import base64
import html
import io
import json
import os
from pathlib import Path
import re

import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt
import nibabel as nib
from nilearn import plotting
import numpy as np
import pandas as pd
from scipy import ndimage

from vlad.gui.templates import validate_reference_anatomy
from vlad.workflow.core import local_nifti_path, validate_output_location
from vlad.workflow.tissues import TISSUES, align_tissue_masks, report_tissue_inputs
from vlad.workflow.multiplicity import METHODS, adjust_test_pvalues


SIGNIFICANCE = .95  # FSL corrected-p maps contain 1-p; display strict p < .05.


def _escape(value):
    return html.escape(str(value), quote=True)


def _table(rows):
    if not rows:
        return '<p>No rows.</p>'
    columns = list(dict.fromkeys(key for row in rows for key in row))
    head = ''.join(f'<th>{_escape(name)}</th>' for name in columns)
    body = ''.join('<tr>' + ''.join(f'<td>{_escape(row.get(name, ""))}</td>' for name in columns) + '</tr>'
                   for row in rows)
    return f'<div class="table-scroll"><table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table></div>'


def _embedded(path, mime):
    encoded = base64.b64encode(Path(path).read_bytes()).decode('ascii')
    return f'<img src="data:{mime};base64,{encoded}" alt="{_escape(Path(path).stem)}">'


def _safe(value):
    return re.sub(r'[^A-Za-z0-9._-]+', '-', str(value)).strip('-') or 'result'


def _cached_reference(plan):
    if reference := plan.get('report_reference'):
        return validate_reference_anatomy(local_nifti_path(reference))
    custom = plan.get('data', {}).get('reference_anatomy')
    if custom and Path(custom).is_file():
        return Path(custom)
    space = str(plan.get('data', {}).get('space', '')).removeprefix('space-')
    if not space:
        return None
    roots = []
    if os.environ.get('TEMPLATEFLOW_HOME'):
        roots.append(Path(os.environ['TEMPLATEFLOW_HOME']).expanduser())
    try:
        from vlad.paths import project_root
        roots.append(project_root() / '.cache' / 'templateflow')
    except RuntimeError:
        pass
    roots.append(Path.home() / '.cache' / 'templateflow')
    candidates = []
    for root in dict.fromkeys(roots):
        folder = root / f'tpl-{space}'
        if folder.is_dir():
            candidates.extend(path for path in folder.rglob('*T1w.nii*')
                              if path.name.endswith(('.nii', '.nii.gz')) and path.stat().st_size)
    if not candidates:
        return None
    return sorted(set(candidates), key=lambda path: (
        'res-02' not in path.name, 'desc-brain' not in path.name, len(path.parts), str(path)
    ))[0]


def _cluster_rows(mask, corrected_map, affine, connectivity=26):
    structure = ndimage.generate_binary_structure(3, 1 if connectivity == 6 else 3)
    labels, count = ndimage.label(mask, structure=structure)
    rows = []
    for label in range(1, count + 1):
        indices = np.argwhere(labels == label)
        values = corrected_map[labels == label]
        peak_index = indices[int(np.argmax(values))]
        peak_xyz = nib.affines.apply_affine(affine, peak_index)
        rows.append({'Cluster': label, 'Voxels': len(indices),
                     'Peak corrected p': f'{1 - float(values.max()):.5g}',
                     'Peak x (mm)': f'{peak_xyz[0]:.2f}',
                     'Peak y (mm)': f'{peak_xyz[1]:.2f}',
                     'Peak z (mm)': f'{peak_xyz[2]:.2f}'})
    rows.sort(key=lambda row: row['Voxels'], reverse=True)
    return rows, labels


def _slice_figure(image, values, significant, reference, output, title, cmap):
    """Color raw statistics only inside the supplied significance mask."""
    visible = np.asarray(significant, dtype=bool) & np.isfinite(values)
    thresholded = np.where(visible, values, 0.).astype(np.float32)
    overlay = nib.as_closest_canonical(nib.Nifti1Image(thresholded, image.affine, image.header))
    shown = np.asarray(values)[visible]
    signed = bool(np.any(shown < 0))
    limit = float(np.max(np.abs(shown))) if shown.size else 0.
    limit = max(limit, np.finfo(np.float32).eps)
    figure = plt.figure(figsize=(15, 5.8))
    display = plotting.plot_stat_map(
        overlay, bg_img=str(reference) if reference else None,
        threshold=0., display_mode='mosaic', resampling_interpolation='nearest',
        cut_coords=tuple(min(8, size) for size in overlay.shape), figure=figure,
        cmap='RdBu_r' if signed else cmap, vmin=-limit if signed else 0., vmax=limit,
        symmetric_cbar=signed, colorbar=True, cbar_tick_format='%.2g',
        annotate=True, draw_cross=False, title=title,
    )
    statistic_label = 'F-statistic' if cmap == 'viridis' else 't-statistic'
    if getattr(display, '_cbar', None) is not None:
        ticks = display._cbar.ax.get_yticklabels()
        label_color = ticks[0].get_color() if isinstance(ticks, (list, tuple)) and ticks else 'white'
        display._cbar.set_label(statistic_label, color=label_color, fontsize=10, labelpad=8)
    display.savefig(output, dpi=140, bbox_inches='tight', pad_inches=.1)
    display.savefig(Path(output).with_suffix('.svg'), dpi=140, bbox_inches='tight', pad_inches=.1)
    display.close()


def _raw_statistic_map(corrected_path, image):
    """Load the matching untransformed t/F map, checking its actual grid."""
    corrected_path = Path(corrected_path)
    match = re.fullmatch(r'(.+)_(?:tfce|vox|clustere|clusterm)_corrp_([tf]stat\d+)\.nii(?:\.gz)?',
                         corrected_path.name)
    if not match:
        raise ValueError('The corrected map filename does not identify a matching raw statistic map.')
    base = f'{match[1]}_{match[2]}'
    statistic = 'F' if match[2].startswith('f') else 't'
    paths = [corrected_path.with_name(base + suffix) for suffix in ('.nii.gz', '.nii')]
    path = next((path for path in paths if path.is_file()), None)
    if path is None:
        raise ValueError(f'The raw {statistic}-statistic map {base}.nii.gz (or .nii) is missing.')
    stats = nib.load(path)
    if stats.shape != image.shape or not np.allclose(stats.affine, image.affine, atol=1e-4, rtol=0):
        raise ValueError(f'The raw {statistic}-statistic map and corrected p-value map use different grids.')
    return stats.get_fdata(dtype=np.float32), statistic


def _significant_statistics(corrected_path, image, significant):
    values, _ = _raw_statistic_map(corrected_path, image)
    return values[significant]


def _tissue_histogram(statistics, significant, tissues, output, *, statistic='t'):
    """Compare raw statistics on shared bins, normalized per tissue."""
    finite = np.isfinite(statistics)
    groups = {key: statistics[finite & mask[significant]] for key, mask in tissues.items()}
    counts = {key: len(values) for key, values in groups.items()}
    if any(counts.values()):
        edges = np.histogram_bin_edges(np.concatenate(list(groups.values())), bins=24)
        fig, ax = plt.subplots(figsize=(7.2, 4.8))
        for (key, values), color in zip(groups.items(), ('#087f8c', '#b94f15')):
            label = f'{TISSUES[key]} · {len(values):,} voxels'
            if len(values):
                bins, _ = np.histogram(values, bins=edges)
                ax.stairs(100. * bins / len(values), edges, linewidth=2, color=color, label=label)
            else:
                ax.plot([], [], color=color, label=label)
        ax.legend(frameon=False)
        ax.set_xlabel(f'Raw {statistic}-statistic')
        ax.set_ylabel('Voxels within tissue (%)')
        ax.spines[['top', 'right']].set_visible(False)
        fig.tight_layout()
        fig.savefig(output, format='svg', bbox_inches='tight', metadata={'Date': None})
        plt.close(fig)
    classified = (tissues['gm'] | tissues['wm'])[significant]
    return counts, int((~classified).sum()), int((classified & ~finite).sum())


def _regional_figure(values, covariates, role, coding, output, title):
    name = role['Name']
    raw = pd.Series([row.get(name) for row in covariates], name=name)
    values = np.asarray(values, dtype=float)
    regression = None
    fig, ax = plt.subplots(figsize=(7.2, 4.8))
    if role.get('Type') == 'Categorical':
        observed = raw.astype(str)
        levels = [str(value) for value in coding.get(name, {}).get('levels', [])]
        levels.extend(value for value in observed.dropna().unique() if value not in levels)
        groups = [values[observed.to_numpy() == level] for level in levels]
        groups = [group[np.isfinite(group)] for group in groups]
        positions = np.arange(len(levels))
        ax.boxplot(groups, positions=positions, widths=.5, showfliers=False,
                   medianprops={'color': '#087f8c', 'linewidth': 2})
        rng = np.random.default_rng(42)
        for position, group in zip(positions, groups):
            ax.scatter(position + rng.uniform(-.12, .12, len(group)), group,
                       alpha=.7, s=28, color='#28536b')
        ax.set_xticks(positions, levels)
        ax.set_xlabel(name)
    else:
        x = pd.to_numeric(raw, errors='coerce').to_numpy(dtype=float)
        encoding = coding.get(name, {})
        if encoding.get('transform') == 'z-score':
            x = (x - encoding['subtracted_mean']) / encoding['standard_deviation']
        valid = np.isfinite(x) & np.isfinite(values)
        ax.scatter(x[valid], values[valid], alpha=.72, s=30, color='#28536b')
        count = int(valid.sum())
        regression = {'method': 'Ordinary least squares with intercept', 'n': count,
                      'r_squared': None, 'p': None, 'slope': None, 'intercept': None,
                      'confidence_level': .95, 'p_alternative': 'two-sided'}
        reason = ('fewer than three finite pairs' if count < 3 else
                  'constant predictor' if np.ptp(x[valid]) == 0 else
                  'constant outcome' if np.ptp(values[valid]) == 0 else None)
        if reason is None:
            from scipy import stats

            observed_x, observed_y = x[valid], values[valid]
            fit = stats.linregress(observed_x, observed_y, alternative='two-sided')
            grid = np.linspace(observed_x.min(), observed_x.max(), 100)
            predicted = fit.intercept + fit.slope * grid
            residual = observed_y - (fit.intercept + fit.slope * observed_x)
            variance = np.sum(residual ** 2) / (count - 2)
            sxx = np.sum((observed_x - observed_x.mean()) ** 2)
            sem = np.sqrt(variance * (1. / count + (grid - observed_x.mean()) ** 2 / sxx))
            margin = stats.t.ppf(.975, count - 2) * sem
            ax.plot(grid, predicted, color='#d1495b', linewidth=2, label='OLS fit')
            ax.fill_between(grid, predicted - margin, predicted + margin,
                            color='#d1495b', alpha=.18, label='95% CI for mean')
            ax.legend(frameon=False, fontsize=8)
            regression.update(status='estimated', r_squared=float(fit.rvalue ** 2),
                              p=float(fit.pvalue), slope=float(fit.slope), intercept=float(fit.intercept))
            annotation = f'R² = {fit.rvalue ** 2:.3f}\np = {fit.pvalue:.3g} (two-sided)\nn = {count}'
        else:
            regression.update(status='unavailable', reason=reason)
            annotation = f'R² and p unavailable\n{reason}\nn = {count}'
        ax.text(.03, .97, annotation, transform=ax.transAxes, va='top', fontsize=9,
                bbox={'facecolor': 'white', 'edgecolor': 'none', 'alpha': .85})
        ax.set_xlabel(f'{name} (z-score)' if encoding.get('transform') == 'z-score' else name)
    ax.set_ylabel('Mean signal in significant voxels')
    ax.set_title(title + '\nDescriptive post-selection summary', fontsize=10)
    ax.spines[['top', 'right']].set_visible(False)
    fig.tight_layout()
    fig.savefig(output, format='svg', bbox_inches='tight', metadata={'Date': None})
    plt.close(fig)
    return regression


def _tested_role(plan):
    roles = [row for row in plan['model'].get('roles', [])
             if row.get('Include') and row.get('Regressor')]
    if len(roles) != 1:
        raise ValueError('The visual report needs exactly one tested regressor role.')
    return roles[0]


def _across_test_adjustments(summary, output, method):
    """One global-null p per map, adjusted within each inference family."""
    if method == 'none':
        return [None] * len(summary)
    groups, records, seen = {}, [], set()
    for result in summary:
        path = Path(result['map'])
        kind = next((name for name in ('tfce', 'vox', 'clustere', 'clusterm') if f'_{name}_' in path.name), 'corrected')
        analyte = result.get('analyte', result['metabolite'])
        key = (kind, analyte, result['contrast'])
        if key in seen:
            raise ValueError('Duplicate metabolite/contrast in the across-test correction family.')
        seen.add(key)
        p = 1.
        if path.is_file():
            image = nib.load(path)
            mask = nib.load(Path(output) / analyte / 'population_mask.nii.gz')
            if image.shape != mask.shape or not np.allclose(image.affine, mask.affine, atol=1e-4, rtol=0):
                raise ValueError('Corrected map and tested mask grids differ.')
            values = image.get_fdata()
            tested = mask.get_fdata() > 0
            valid = tested & np.isfinite(values)
            if np.any((values[valid] < 0) | (values[valid] > 1)):
                raise ValueError('Corrected 1-p values must lie between zero and one.')
            if valid.any():
                p = 1. - float(values[valid].max())
        records.append({'global_p': p, 'family': kind})
        groups.setdefault(kind, []).append(len(records) - 1)
    for indices in groups.values():
        adjusted = adjust_test_pvalues([records[i]['global_p'] for i in indices], method)
        for i, value in zip(indices, adjusted):
            records[i].update(adjusted_p=float(value), family_size=len(indices), rejected=bool(value < .05))
    return records


def generate_guided_report(plan, output, summary=None):
    """Generate a tabbed report and reproducible assets without rerunning inference."""
    output = Path(output)
    validate_output_location(plan, output)
    raw_before_stack_metadata = False
    if summary is None:
        results_path = output / 'results.json'
        if not results_path.is_file():
            raise ValueError(f'Results metadata was not found: {results_path}')
        metadata = json.loads(results_path.read_text())
        summary = metadata.get('results', [])
        raw_before_stack_metadata = 'unprefixed metabolite and ratio analyses use raw stacks' in metadata.get('note', '')
    assets = output / 'report_assets'
    validate_output_location(plan, assets)
    validate_output_location(plan, output / 'report.html')
    assets.mkdir(exist_ok=True)
    reference = _cached_reference(plan)
    selected_template = plan.get('tfce_slice_template')
    tfce_template = validate_reference_anatomy(local_nifti_path(selected_template)) if selected_template else reference
    tissue_paths, probabilities = report_tissue_inputs(plan)
    views = {item['id']: item.get('view', 'raw') for item in plan['data'].get('analytes', [])}
    tissue_grids = {}
    role = _tested_role(plan)
    covariates = plan['model'].get('covariates', [])
    subjects = plan['model'].get('subjects', [])
    if len(covariates) != len(subjects):
        raise ValueError('Report covariates and subject rows are not aligned.')
    result_panels, result_details = [], []
    significant_maps = 0
    generated_files, overview = [], []
    dwi = plan['data'].get('modality') == 'DWI'
    map_column = 'DWI series' if dwi else 'Metabolite'
    method = plan.get('randomise', {}).get('multiple_comparisons', 'none')
    if method not in METHODS:
        raise ValueError('Unknown across-test multiple-comparison method.')
    adjustments = _across_test_adjustments(summary, output, method)
    for row_number, result in enumerate(summary, 1):
        stat_path = Path(result['map'])
        metabolite = result['metabolite']
        analyte_id = result.get('analyte', metabolite)
        contrast = result['contrast']
        kind = 'tfce' if 'tfce' in stat_path.name else ('voxelwise' if 'vox' in stat_path.name else 'corrected')
        tab_label = f'{metabolite} · {contrast} · {kind.upper()}'
        heading = f'<h2>{_escape(metabolite)} · {_escape(contrast)}</h2>'
        if not stat_path.is_file():
            missing_row = {map_column: metabolite, 'Contrast': contrast, 'Corrected map': stat_path.name,
                           'Significant voxels': '—', 'Tested mask voxels': '—', 'Coverage (%)': '—',
                           'Status': 'Map unavailable'}
            adjustment = adjustments[row_number - 1]
            if adjustment:
                missing_row.update({'Global test p': 1., 'Adjusted test p': adjustment['adjusted_p'],
                                    'Across-test method': METHODS[method], 'Tests in family': adjustment['family_size'],
                                    'Test survives correction': 'No'})
            overview.append(missing_row)
            result_panels.append((tab_label, '<section>' + heading + '<p>Corrected map unavailable: '
                                  + _escape(stat_path) + '</p></section>'))
            continue
        image = nib.load(stat_path)
        corrected_map = image.get_fdata()
        population_image = nib.load(output / analyte_id / 'population_mask.nii.gz')
        population_values = population_image.get_fdata()
        if (len(image.shape) != 3 or corrected_map.shape != population_values.shape or
                not np.allclose(image.affine, population_image.affine, atol=1e-4, rtol=0)):
            raise ValueError(f'{metabolite}: corrected map and population mask grids differ.')
        if (not np.isfinite(population_values).all() or not np.isin(population_values, (0, 1)).all()
                or not population_values.any()):
            raise ValueError(f'{metabolite}: tested population mask must be nonempty, finite and binary.')
        population = population_values > 0
        tested_voxels = int(population.sum())
        significant = np.isfinite(corrected_map) & population & (corrected_map > SIGNIFICANCE)
        within_map_count = int(significant.sum())
        adjustment = adjustments[row_number - 1]
        voxel_count = int(significant.sum())
        correction_passed = not adjustment or adjustment['rejected']
        coverage = 100. * voxel_count / tested_voxels
        overview_row = {map_column: metabolite, 'Contrast': contrast, 'Corrected map': stat_path.name,
                        'Significant voxels': voxel_count, 'Tested mask voxels': tested_voxels, 'Coverage (%)': coverage,
                        'Status': 'Significant' if voxel_count else 'Not significant'}
        overview.append(overview_row)
        if adjustment:
            overview_row.update({'Within-map significant voxels': within_map_count,
                                 'Global test p': adjustment['global_p'], 'Adjusted test p': adjustment['adjusted_p'],
                                 'Across-test method': METHODS[method], 'Tests in family': adjustment['family_size'],
                                 'Test survives correction': 'Yes' if correction_passed else 'No'})
        details = dict(analyte=analyte_id, metabolite=metabolite, contrast=contrast, map=str(stat_path),
                       tested_mask_voxels=tested_voxels, voxels_p_lt_0_05=voxel_count,
                       coverage_percent=coverage)
        result_details.append(details)
        if adjustment:
            details['across_test_correction'] = adjustment
        counts_note = (f'<p class="meta">{_escape(kind)} corrected map · {voxel_count:,} significant voxels '
                       f'of {tested_voxels:,} tested mask voxels · {coverage:.2f}% coverage. '
                       'Threshold: corrected p &lt; 0.05.</p>')
        if adjustment:
            counts_note += (f'<p class="meta">Across-test {_escape(METHODS[method])}: '
                            f'global p={adjustment["global_p"]:.5g}, adjusted p={adjustment["adjusted_p"]:.5g}; '
                            f'{adjustment["family_size"]} tests in the {_escape(adjustment["family"])} family. '
                            f'{within_map_count} voxels pass within-map correction before this test-level decision.</p>')
            if not correction_passed:
                counts_note += ('<p class="warning"><strong>Across-test correction not passed.</strong> '
                                'The within-map corrected voxels and maps are still shown, as they would be without '
                                'across-test correction.</p>')
        significant_maps += bool(voxel_count)
        match = re.search(r'_corrp_([tf]stat\d+)\.nii', stat_path.name)
        statistic_id = match[1] if match else f'tstat{row_number}'
        statistic = 'F' if statistic_id.startswith('f') else 't'
        prefix = f'{row_number:03d}_{_safe(analyte_id if dwi else metabolite)}_{kind}_{statistic_id}'
        raw_statistics, raw_error = None, None
        try:
            raw_statistics, statistic = _raw_statistic_map(stat_path, image)
        except (OSError, ValueError, nib.filebasedimages.ImageFileError) as exc:
            raw_error = str(exc)
        if not raw_error:
            whole_brain_path = assets / f'{prefix}_whole-brain-statistic.png'
            _slice_figure(image, raw_statistics, population, tfce_template if kind == 'tfce' else reference,
                          whole_brain_path,
                          f'{metabolite} · {contrast} · unthresholded whole-brain {statistic}-statistic',
                          'Reds' if statistic == 't' else 'viridis')
            generated_files.extend([whole_brain_path.name, whole_brain_path.with_suffix('.svg').name])
            whole_brain_panel = ('<figure class="plot"><h3>Whole-brain unthresholded statistic map</h3>'
                                 f'{_embedded(whole_brain_path, "image/png")}<figcaption class="meta">'
                                 f'Raw {statistic}-statistics are shown throughout this map’s tested population mask, '
                                 'without a significance threshold.</figcaption></figure>')
        else:
            whole_brain_panel = f'<p class="warning">Whole-brain statistic map unavailable. {_escape(raw_error)}</p>'
        if not voxel_count:
            details['status'] = 'not significant'
            result_panels.append((tab_label, '<section>' + heading + counts_note +
                                  '<p class="result-status not-significant">No within-map significant voxels.</p>' +
                                  whole_brain_panel + '</section>'))
            continue
        details['status'] = 'significant' if correction_passed else 'significant_within_map_correction_only'
        tissue_panel = '' if dwi else '<p class="meta">GM/WM tissue maps are unavailable for this space.</p>'
        if tissue_paths:
            if raw_error:
                tissue_panel = f'<p class="meta">GM/WM histogram unavailable. {_escape(raw_error)}</p>'
            else:
                grid = (image.shape, image.affine.tobytes())
                if grid not in tissue_grids:
                    tissue_grids[grid] = align_tissue_masks(tissue_paths, image, probabilities=probabilities)
                histogram_path = assets / f'{prefix}_tissue-histogram.svg'
                counts, unclassified, nonfinite = _tissue_histogram(
                    raw_statistics[significant], significant, tissue_grids[grid], histogram_path, statistic=statistic)
                if any(counts.values()):
                    generated_files.append(histogram_path.name)
                    limits = f'Outside both masks: {unclassified:,}'
                    if nonfinite:
                        limits += f' · Nonfinite {statistic}-statistics: {nonfinite:,}'
                    tissue_panel = (f'<figure class="plot"><h3>GM/WM {statistic}-statistics in significant voxels</h3>'
                                    f'{_embedded(histogram_path, "image/svg+xml")}<figcaption class="meta">'
                                    f'GM: {counts["gm"]:,} voxels · WM: {counts["wm"]:,} voxels · {limits}.</figcaption></figure>')
                else:
                    tissue_panel = f'<p class="meta">No significant voxels have both an assigned tissue and a finite {statistic}-statistic.</p>'
        connectivity = plan.get('randomise', {}).get('tfce_c', 26)
        clusters, _ = _cluster_rows(significant, corrected_map, image.affine, connectivity)
        mask_path = assets / f'{prefix}_significant-mask.nii.gz'
        header = image.header.copy()
        header.set_data_dtype(np.uint8)
        nib.save(nib.Nifti1Image(significant.astype(np.uint8), image.affine, header), mask_path)
        if raw_error:
            slice_panel = f'<p class="warning">Statistic slices unavailable. {_escape(raw_error)}</p>'
            details['slice_status'] = raw_error
        else:
            slice_path = assets / f'{prefix}_slices.png'
            _slice_figure(image, raw_statistics, significant, tfce_template if kind == 'tfce' else reference,
                          slice_path, f'{metabolite} · {contrast} · raw {statistic}-statistic; {kind} corrected p < 0.05',
                          'Reds' if statistic == 't' else 'viridis')
            generated_files.extend([slice_path.name, slice_path.with_suffix('.svg').name])
            slice_panel = (_embedded(slice_path, 'image/png') +
                           f'<p class="meta">Colors show raw {statistic}-statistics only at voxels passing corrected p &lt; 0.05.</p>')
        stack_name = result.get('signal_stack', 'signals.nii.gz')
        if raw_before_stack_metadata and 'signal_stack' not in result and views.get(analyte_id, 'raw') == 'raw':
            stack_name = 'signals_raw.nii.gz'
        if stack_name not in {'signals.nii.gz', 'signals_raw.nii.gz'}:
            raise ValueError(f'{metabolite}: invalid signal stack name in results metadata.')
        signals_image = nib.load(output / analyte_id / stack_name, keep_file_open=True)
        if (len(signals_image.shape) != 4 or signals_image.shape[:3] != significant.shape or
                signals_image.shape[3] != len(subjects) or
                not np.allclose(image.affine, signals_image.affine, atol=1e-4, rtol=0)):
            raise ValueError(f'{metabolite}: 4D signal stack does not match the report rows/grid.')
        regional = [np.nanmean(np.asarray(signals_image.dataobj[..., index], dtype=np.float32)[significant])
                    for index in range(len(subjects))]
        extracted = pd.DataFrame({'subject_session': subjects,
                                  role['Name']: [item.get(role['Name']) for item in covariates], 'mean_signal': regional})
        values_path = assets / f'{prefix}_values.tsv'
        extracted.to_csv(values_path, sep='\t', index=False)
        plot_path = assets / f'{prefix}_boxplot.svg'
        regression = _regional_figure(regional, covariates, role, plan['model'].get('coding', {}),
                                      plot_path, f'{metabolite} · {contrast}')
        if regression is not None:
            details['descriptive_regression'] = regression
            regression_path = assets / f'{prefix}_regression.json'
            regression_path.write_text(json.dumps(regression, indent=2, allow_nan=False) + '\n')
            generated_files.append(regression_path.name)
        generated_files.extend([mask_path.name, values_path.name, plot_path.name])
        result_panels.append((tab_label,
            '<section>' + heading + counts_note +
            '<p class="result-status significant">Within-map significant'
            + (' · across-test correction passed' if correction_passed else ' · across-test correction not passed')
            + '</p>' +
            slice_panel + tissue_panel +
            f'<figure class="plot">{_embedded(plot_path, "image/svg+xml")}'
            '<figcaption class="meta">Each point is one included subject/session, averaged across the significant '
            'voxels for this result. Numeric plots show descriptive OLS R², a two-sided slope p-value, '
            'and a shaded 95% confidence interval for the fitted mean.</figcaption></figure>'
            '<p class="warning"><strong>Descriptive only:</strong> the regional values use voxels selected by this same '
            'Randomise result. The regression p-value is an unadjusted descriptive association, '
            'not an independent confirmatory test or the confound-adjusted Randomise p-value.</p>'
            '<h3>Significant clusters</h3>' + _table(clusters) + whole_brain_panel +
            f'<p class="meta">Assets: {_escape(mask_path.name)}, {_escape(values_path.name)}</p></section>'))
    contrasts = [{'Contrast': label, **dict(zip(plan['model'].get('columns', []), weights))}
                 for label, weights in zip(plan['model'].get('contrast_labels', []), plan['model'].get('contrasts', []))]
    standardized = [{'Variable': name, 'Mean': f'{encoding["subtracted_mean"]:.6g}',
                     'Standard deviation': f'{encoding["standard_deviation"]:.6g}'}
                    for name, encoding in plan['model'].get('coding', {}).items() if encoding.get('transform') == 'z-score']
    encoding_note = '<h3>Z-scored variables</h3>' + _table(standardized) if standardized else ''
    gauge = plan.get('randomise', {}).get('gauge_correction', False) or 'gauge' in views.values()
    map_kind = 'DWI scalar maps' if dwi else 'metabolites'
    gauge_note = '' if dwi else f' · additional VLAD gauge correction {"enabled" if gauge else "disabled"}'
    template_heading = 'TFCE slice template' if selected_template else 'Slice template'
    template_note = str(tfce_template) if tfce_template else 'Nilearn default anatomy'
    empty = ('' if significant_maps else '<p>No significant clusters were found in the available corrected maps.</p>')
    formatted_overview = [{**row, 'Coverage (%)': f'{row["Coverage (%)"]:.2f}'
                          if isinstance(row['Coverage (%)'], (int, float)) else row['Coverage (%)']} for row in overview]
    for row in formatted_overview:
        for field in ('Global test p', 'Adjusted test p'):
            if isinstance(row.get(field), (int, float)):
                row[field] = f'{row[field]:.5g}'
    guide_cards = []
    side_links = []
    for index, row in enumerate(overview, 1):
        status = row.get('Status', 'Map unavailable')
        css_status = {'Significant': 'significant', 'Not significant': 'not-significant'}.get(status, 'unavailable')
        title = f'{_escape(row.get(map_column, "Result"))} · {_escape(row.get("Contrast", ""))}'
        correction_badge = ''
        if status == 'Significant' and method != 'none':
            passed = row.get('Test survives correction') == 'Yes'
            correction_badge = (f'<small class="correction-badge {"passed" if passed else "failed"}">'
                                f'MC {"passed" if passed else "not passed"}</small>')
        correction_class = ' has-correction' if correction_badge else ''
        guide_cards.append(f'<a class="result-link {css_status}{correction_class}" href="#result-{index}">'
                           f'<strong>{title}</strong><span>{_escape(status)} · '
                           f'{_escape(row.get("Significant voxels", "—"))} significant voxels</span>'
                           f'{correction_badge}</a>')
        side_links.append(f'<a class="side-result-link {css_status}" href="#result-{index}">'
                          f'<span>{title}</span>{correction_badge}</a>')
    result_guide = '<nav class="result-guide" aria-label="Jump to a result">' + ''.join(guide_cards) + '</nav>'
    side_navigation = ('<aside class="side-navigation" aria-label="Sticky result navigation">'
                       '<a class="top-link" href="#report-top">↑ Back to top</a>'
                       '<nav class="side-result-list" aria-label="Results">' + ''.join(side_links) + '</nav></aside>')
    overview_panel = ('<section><h2>Results at a glance</h2>'
                      '<p class="meta">Green marks results with within-map significant voxels. The badge shows whether across-test correction passed; gray marks results with no within-map significant clusters.</p>'
                      + result_guide + '<h3>Corrected-map summary</h3>'
                      '<p class="meta">Coverage (%) = significant voxels / tested population-mask voxels × 100. '
                      'Counts use corrected p &lt; 0.05 within each tested mask.</p>' + _table(formatted_overview) + empty + '</section>')
    model_panel = (f'<section><h2>Model and contrasts</h2><p>{len(subjects)} observations · '
                   f'{len(plan["model"]["columns"])} model columns · '
                   f'{len(subjects) - len(plan["model"]["columns"])} residual degrees of freedom.</p>'
                   f'<p>Design columns: {_escape(", ".join(plan["model"]["columns"]))}</p>{_table(contrasts)}{encoding_note}</section>')
    interpretation_panel = ('<section><h2>Interpretation</h2><p>FSL corrected maps store 1-p. '
                            'Displayed significant voxels satisfy 1-p &gt; 0.95, or corrected p &lt; 0.05. '
                            f'Across metabolites and contrasts: {_escape(METHODS[method])}.</p>'
                            '<p>When selected, across-test adjustment uses one global test p-value per metabolite/contrast: '
                            'the minimum spatially FWE-corrected voxel p-value in its tested mask. '
                            'All saved tests, including missing maps assigned p=1, belong to the family; '
                            'TFCE and voxelwise inference are separate families. A failed across-test correction is '
                            'shown on the result and its map remains visible when within-map corrected voxels exist. '
                            'This controls test-level hypotheses, not joint voxelwise '
                            'error across all maps. BH assumes independence or positive dependence; BY allows '
                            'arbitrary dependence. Raw regression p-values are not used for this correction.</p>'
                            '<p>Slice colors show raw t- or F-statistics within that significance mask, not p-values '
                            'or TFCE-transformed statistics. Extracted regional plots are post-selection descriptive summaries. '
                            'Their shaded bands are 95% pointwise confidence intervals for the fitted mean, not prediction intervals.</p>'
                            '<p>The header describes the additional gauge step performed by this workflow; input maps may '
                            'already have been gauge-corrected during preprocessing.</p></section>')
    result_sections = ''.join(f'<div id="result-{index}" class="result-section">{content}</div>'
                              for index, (_, content) in enumerate(result_panels, 1))
    document_sections = (overview_panel + result_sections +
                         '<div id="model-and-contrasts">' + model_panel + '</div>' +
                         '<div id="interpretation">' + interpretation_panel + '</div>')
    document = f'''<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>VLAD visual report</title>
<style>
:root{{font-family:system-ui,sans-serif;color:#183448;background:#edf3f6;line-height:1.45}}
body{{max-width:1300px;margin:2rem auto;padding:0 1rem}}header,section{{background:white;padding:1.4rem 1.8rem;margin:1rem 0;border-radius:9px}}
header p{{overflow-wrap:anywhere}}h1{{font-size:1.8rem}}h2{{color:#087f8c}}.meta{{color:#526b78;font-size:.9rem}}
.plot{{max-width:720px;margin:1rem auto}}img{{width:100%;height:auto}}.table-scroll{{overflow:auto}}
table{{border-collapse:collapse;width:100%;font-size:.85rem}}th,td{{padding:.5rem;border-bottom:1px solid #d7e2e8;text-align:left}}
th{{background:#eef5f7}}.warning{{background:#fff4d6;padding:.8rem;border-left:4px solid #d99b22}}
.result-guide{{display:grid;grid-template-columns:repeat(auto-fit,minmax(230px,1fr));gap:.65rem;margin:1rem 0}}
.result-link{{display:flex;flex-direction:column;gap:.25rem;padding:.8rem 1rem;border-radius:7px;text-decoration:none;color:#183448;border:1px solid #cad7dd}}
.result-link span{{font-size:.85rem;color:#405966}}.result-link.significant,.result-status.significant{{background:#e5f5ec;border-color:#27824b;color:#145b32}}
.result-link.not-significant,.result-status.not-significant{{background:#f0f3f5;border-color:#aab8bf;color:#44555e}}
.result-link.unavailable{{background:#fff4d6;border-color:#d99b22}}.result-status{{display:inline-block;padding:.35rem .7rem;border:1px solid;border-radius:5px;font-weight:650}}
.result-link{{position:relative;padding-right:1rem}}.result-link.has-correction{{padding-bottom:2rem}}
.result-link .correction-badge{{position:absolute;top:auto;right:.45rem;bottom:.4rem;max-width:none;text-align:center}}
.correction-badge{{display:inline-block;padding:.12rem .35rem;border-radius:4px;font-size:.62rem;line-height:1.1;font-weight:700}}
.correction-badge.passed{{background:#d2f0df;color:#145b32}}.correction-badge.failed{{background:#ffe3c2;color:#874400}}
.report-layout{{display:grid;grid-template-columns:220px minmax(0,1fr);gap:1rem;align-items:start}}
.report-layout main{{min-width:0}}.side-navigation{{position:sticky;top:1rem;max-height:calc(100vh - 2rem);overflow:auto;background:white;padding:.7rem;border-radius:9px}}
.top-link{{display:block;padding:.65rem .7rem;margin-bottom:.5rem;border-radius:6px;background:#087f8c;color:white;text-decoration:none;font-weight:700}}
.side-result-list{{display:grid;gap:.35rem}}.side-result-link{{position:relative;display:flex;flex-direction:column;gap:.25rem;padding:.55rem .65rem;border:1px solid #cad7dd;border-radius:6px;color:#183448;text-decoration:none;font-size:.84rem}}
.side-result-link.significant{{background:#e5f5ec;border-color:#27824b;color:#145b32}}.side-result-link.not-significant{{background:#f0f3f5;color:#44555e}}
.side-result-link.unavailable{{background:#fff4d6;border-color:#d99b22}}.side-result-link .correction-badge{{position:static;align-self:flex-start}}
.result-section,#model-and-contrasts,#interpretation,#report-top{{scroll-margin-top:1rem}}a:focus-visible{{outline:3px solid #d99b22;outline-offset:3px}}
@media(max-width:900px){{.report-layout{{grid-template-columns:1fr}}.side-navigation{{top:0;max-height:12rem;z-index:5}}.side-result-list{{display:flex;overflow-x:auto}}.side-result-link{{flex:0 0 170px}}}}
@media print{{body{{max-width:none;margin:0;background:white}}section{{padding:.6rem 0;border-radius:0}}figure,img{{break-inside:avoid}}}}
</style></head><body><header id="report-top"><h1>VLAD Randomise visual report</h1><p>{_escape(output)}</p>
<p>{len(subjects)} observations · {len(plan['data']['metabolites'])} {map_kind} · {len(plan['model']['contrasts'])} contrasts{gauge_note}.</p>
<p class="meta">{template_heading}: {_escape(template_note)}</p></header>
<div class="report-layout">{side_navigation}<main>{document_sections}</main></div></body></html>'''
    (output / 'report.html').write_text(document, encoding='utf-8')
    pd.DataFrame(overview).to_csv(assets / 'overview.tsv', sep='\t', index=False)
    generated_files.append('overview.tsv')
    manifest = {'report': str(output / 'report.html'), 'assets': str(assets), 'significant_maps': significant_maps,
                'generated_files': generated_files, 'reference': str(reference) if reference else None,
                'tfce_slice_template': str(tfce_template) if selected_template else None,
                'tissue_masks': tissue_paths, 'tissue_source': ('TemplateFlow' if probabilities else 'custom') if tissue_paths else None,
                'significance': {'corrected_p_operator': '<', 'corrected_p': .05, 'fsl_one_minus_p_operator': '>', 'fsl_one_minus_p': SIGNIFICANCE},
                'slice_colors': 'raw t/F statistics inside the corrected significance mask',
                'multiple_comparisons': {'method': method, 'scope': 'global metabolite/contrast tests within inference family'},
                'navigation': 'color-coded overview cards and sticky side result links', 'results': result_details}
    (assets / 'manifest.json').write_text(json.dumps(manifest, indent=2, allow_nan=False) + '\n')
    return manifest
