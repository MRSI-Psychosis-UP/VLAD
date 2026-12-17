# Browser interface

Install VLAD with the usual single command, then open its Streamlit interface:

```bash
./install.sh
./vlad gui
```

The default address is `http://127.0.0.1:2342`. The server opens the browser
unless `--headless` or `--no-browser` is supplied. No virtual-environment
activation is needed. Use `./vlad gui --port 2343` when port 2342 is occupied.
Stop the browser server with Ctrl+C in its launch terminal.

## Guided MRSI and DWI workflow

The default interface follows six steps, with **Back** / **Next** controls and a
persistent workflow sidebar:

Use **Global settings** in the sidebar to save the main BIDS directory. VLAD
stores it locally and opens every file/folder Browse dialog at that directory,
including after a server restart. The guided workflow requires the covariate
TSV columns `participant_id` and `session_id`; `subject_id` is not used there.
The same panel selects the persistent Light or Dark theme and the local VLAD
GUI data folder. That folder contains preferences and background-job history.
When it changes, VLAD starts using the new folder and leaves the old one intact.

1. **Data** — choose **MRSI** or **DWI** and load `covars.tsv` containing
   `participant_id` and `session_id`. For MRSI, choose the image folder and `space-` / `met-`
   labels, with optional `desc-` and `res-` selectors. Once the image folder is
   set, **Scan folder** proposes the distinct `met-` labels found recursively in
   NIfTI filenames that also match the current `space-`, `desc-`, and optional
   `res-` selectors; the proposed list remains editable. The signal descriptor
   must match the filename's exact `desc-` value. If a scan finds maps with a
   different descriptor, it lists the available values; choose the matching one
   or clear the optional descriptor when the folder contains a single version.
   **Load NIfTI paths** only
   searches filenames; it does not open NIfTI headers or voxel arrays. Each
   subject/session gets a green **✅ Images found** mark only when every selected
   metabolite has exactly one match. Missing or ambiguous matches show **❌** and
   are listed in the matching details. Plain entries such as `Glu` always test
   the raw metabolite map. Ratios are calculated voxelwise from raw maps: use
   `Glu/GABA` for a pair, `Glu/(Glu+GABA+Gln)` for a summed denominator, or
   `(Glu+GABA)/Gln` for a summed numerator (do not put spaces inside an
   expression). `Glu/SUMOFMETABOLITES` remains available
   when the base maps are explicitly listed. A ratio can be entered alone; VLAD
   discovers its source maps. Nonfinite values and zero denominators are
   excluded, and a ratio's subject mask is the intersection of its components'
   quality masks.

   Gauge-corrected maps use a `g` prefix: `g_Glu` selects the gauge-corrected
   Glu map, and `gGlu-gGABA` tests the difference between corrected Glu and GABA
   maps. Include each component map too, as raw entries or `g` entries, for
   example `g_Glu g_GABA gGlu-gGABA`. The prefix activates gauge correction
   automatically. Plain `Glu` and ratios use raw values. Gauge correction
   requires at least two maps selected in the **Gauge inputs** popup beside
   the metabolite field. It always lists the nine base metabolites NAA, NAAG,
   Ins, GPCPCh, Glu, Gln, CrPCr, GABA and GSH, all selected by default. This
   gauge contributor list is independent of the maps analyzed;
   for example, NAAG can be analyzed while excluded from the gauge. Within each
   subject, VLAD spatially z-scores each analyzed map on its own finite,
   nonzero signal support and calculates the gauge from the popup's selected
   maps. Quality and anatomical masks do not enter this calculation. At each
   voxel it averages selected z maps with signal support there. Where only one map
   contributes, the gauge is zero so that map's z score is retained. No log
   transform or scaling back to signal units is applied. Quality and anatomical
   masks are applied afterward, and each tested analyte keeps its own mask.
   Existing `z_` inputs are accepted as aliases and reported with `g_` labels.
   Raw stacks, 4D `gauge_term.nii.gz` (one volume per subject),
   `gauge_contributor_count.nii.gz`, subject-specific means/SDs in
   `gauge_scaling.tsv`, and a JSON audit are retained alongside corrected inputs.
   For maps already gauge-corrected before harmonization, select unprefixed
   metabolite labels to analyze the supplied values directly.

   For DWI, choose a derivative folder such as `dwi-preprocessing/`, enter its
   exact shared space label, and optionally enter the filename resolution.
   Click **Scan DWI folder** and select one or more 3D scalar-map series.
   By default, VLAD groups filenames that differ only in their `run-` or
   `acq-` tags. Each entry corresponds to one model, metric, resolution and
   harmonization setting. For exact filename patterns, turn off **Combine run
   and acquisition variants**. Changing this setting refreshes the picker after
   a scan.
   The picker shows unique matches in the loaded TSV and the total visits in the
   folder. **Load NIfTI paths** checks the files and shows how many TSV visits
   have every selected series. VLAD automatically excludes visits with missing
   signal files or missing required quality maps and records the reason in
   `selection.tsv`. Reload paths after making the files available to restore
   eligible visits. Resolve ambiguous matches in Data. Four-dimensional
   diffusion acquisitions and subject-native group analyses are rejected.

   Use **+ Add filter** to stack categorical
   or numeric covariate rules; active filters combine with AND and can be removed
   individually. Selecting **Exclude** gives the row a red **🔴 Excluded** status.
   **Reset all filters** clears filters while retaining explicit row exclusions.
2. **Population mask** — supply a binary NIfTI for each metabolite, or construct
   masks from configurable quality metrics. Defaults are global `desc-snr` and
   `desc-fwhm`, plus metabolite-specific `desc-crlb`. Global files have no `met-`
   entity; change their scope if your derivatives contain per-metabolite metrics.
   **Load quality paths** adds the second per-visit checkmark. Quality paths must
   match signal space, resolution, run and acquisition. Defaults are CRLB `<20 pc`,
   FWHM `<0.1 Hz` and SNR `>10` (unitless). Units declare the stored file values;
   no Hz/ppm/fraction conversion is performed. For each metabolite and included
   subject, all criteria must pass. The population mask retains a voxel when
   at least the chosen percentage of the **final included subjects** passes.
   Supplied population masks are used directly, after binary/grid validation.
   If the selected signal folder contains `analysis_mask.nii.gz` or
   `group/qmask/`, **Use masks from signal folder** selects Precomputed masks,
   fills the paths for all outputs and checks their headers. It uses only that
   processing folder; it does not choose among multiple preprocessing branches.
   When a parent folder contains several versions of each signal map, choose
   one branch folder or set **Signal descriptor** to that branch's descriptor.
   Load the matching branch's `covars.tsv` to use its recorded cohort.
   **Load masks** compares the NIfTI shape and affine with an included signal
   image for each selected output. Filename `space-`, `res-`, and `met-` labels
   do not determine compatibility; a source-metabolite mask can also be used
   for its `z_` output when their grids match. VLAD rechecks every included
   image grid and the mask's binary values when the command runs.
   For DWI, **Common nonzero coverage** keeps voxels that are finite and nonzero
   in every included observation of a series. **White matter with common
   coverage** intersects that coverage with a white-matter mask. For Watson
   maps labelled `space-mni`, confirm FSL MNI152 / FMRIB58 and use the cached FSL
   mask or click **Download FSL WM mask**. For a named TemplateFlow space, VLAD
   can download its WM probability map and threshold it at 0.5. **Custom
   white-matter NIfTI** accepts 3D `.nii` and `.nii.gz` files in the same space.
   Browse for a file or paste its local path, including quoted paths and `file://` URLs.
   Select **Binary mask** for 0/1 values or **Probability map** to apply the
   same 0.5 cutoff. VLAD samples the WM mask onto each
   series grid with nearest-neighbour interpolation. Use **Precomputed mask per
   DWI series** when valid zero values should be included.
   For MRSI, choose an **Anatomical restriction** in Population mask to leave all voxels
   unrestricted, keep white matter, gray matter, cortical gray matter, subcortical
   nuclei, or white and gray matter while excluding the cerebellum. The bundled
   Harvard–Oxford masks use legacy MNI coordinates: confirm they are already registered
   to the selected signal space. Nearest-neighbour resampling only matches voxel grids;
   it does not register anatomy. A custom binary NIfTI can be used in the same way.
   This restriction is intersected with each metabolite's own quality or precomputed
   population mask.
   Under **Tissue masks for report histograms**, download TemplateFlow's GM and
   WM probability maps for the exact analysis space. VLAD reuses them from its
   local `.cache/templateflow` directory or `TEMPLATEFLOW_HOME`. A voxel is
   assigned to the more probable of GM and WM when its probability is at least
   0.5. To override the atlas, choose both non-overlapping binary NIfTIs
   already registered to the analysis space. VLAD samples the masks onto the
   analysis grid with nearest-neighbour interpolation.
3. **Model** — use the Include, Confound and Regressor checkboxes for every
   covariate, with explicit categorical reference levels. Choose one tested
   regressor and any confounds. Checking Confound automatically clears
   Regressor for that variable, and checking Regressor clears Confound, so a
   covariate can never have both roles.
   Tick **Z-score** on a numeric confound or regressor to subtract the mean and
   divide by the population standard deviation of the included observations.
   Standardization is recorded in the plan and leaves the source TSV intact.
   The exact matrix order is intercept, confounds, then regressor columns.
   Missing values and rank-deficient models require explicit correction or
   exclusion; model construction never silently drops rows.
4. **Contrasts** — inspect column positions and use suggested directions, type
   one weight vector per line (for example `0 0 0 1` and `0 0 0 -1`), or load
   a contrast file. Both suggested directions are selected by default; use
   **Contrasts to test** to retain either one or both. Mixed weights compare
   effects; multiple rows run separate directional tests. Suggested categorical labels state the actual comparison
   and reference, such as `Sex: M > F` and `Sex: M < F`; binary numeric coding
   similarly uses `Sex: 1 > 0`. Continuous variables use `slope > 0` and
   `slope < 0`. For a categorical regressor with three or more included groups,
   **Omnibus ANOVA** runs one F-test of equality across groups, adjusted for any
   selected confounds. VLAD writes `design.fts` and reports corrected F-statistic
   results. Changed model coding requires reviewing the contrasts.
5. **Randomise settings** — set permutations (5000 by default; 0 is exhaustive),
   parallel map tests (`npar`, 4 by default or the available CPU threads if fewer)
   and CPU workers per test (`nthread`, 1 by default), TFCE and its
   H/E/connectivity parameters, voxelwise/uncorrected outputs,
   variance smoothing, seed and optional exchangeability blocks. Repeated
   subjects require an explicitly specified block column or selecting one visit.
   Under **TFCE report slices**, choose an anatomical **TFCE slice template**
   from TemplateFlow and click **Load TFCE template**. For Watson maps registered
   to FMRIB58, choose `MNI152NLin6Asym_res-02_T1w`. The population mask defines
   the analysis voxels.
   VLAD prepares images sequentially, then runs at most `npar` map tests at once.
   The allocation `npar × nthread` must not exceed the available CPU threads,
   including CPU affinity and container limits. The settings page shows the
   allocation; command generation and execution reject an excessive allocation.
   Older saved plans using `nproc` are still accepted as `npar` with one worker
   per test.

   With `nthread=1`, each test uses `randomise`, and contrasts within a map run
   sequentially. Per-permutation console lines are reduced to compact progress
   bars. In an interactive terminal, Rich displays one live bar for every map,
   including queued maps. A bar spans all contrasts: with two contrasts,
   contrast 1 advances it from 0–50% and contrast 2 from 50–100%.

   With `nthread>1`, each test uses VLAD's locally compiled `vlad_randomise`
   with native C++ permutation threads. Permutation generation and result
   accumulation retain their serial order, preserving the same seed and
   permutation sequence. Small permutation spaces and exhaustive runs are
   supported. Progress remains visible as permutations complete.
   The first threaded run builds the executable against your installed FSL.
   See [native Randomise setup](native-randomise.md) for prerequisites and validation.
   Raw FSL `randomise` commands bypass this
   wrapper and therefore retain FSL's per-permutation output; the GUI does not
   present them as runnable alternatives.
6. **Command** — the study output folder defaults to the directory containing
   the loaded covariates TSV and remains editable. Choose a new run name, then
   click **Generate command**. Only then does VLAD create the study's `plans/`
   and `runs/` folders, save the immutable reviewed plan, and display the
   copyable command. It also recaps the included covariates and their roles,
   the total included sample, and sample counts for each categorical or binary
   regressor group. Continuous regressors show their total sample count. This
   page does not start or monitor the workflow and does not display logs or
   result tables; execute the generated command in a terminal. The workflow itself creates the self-contained HTML report,
   per-metabolite FSL outputs, 4D stacks, individual masks and population masks.

The headless equivalent is `./vlad workflow --plan /path/to/plan.json`; add
`--prepare-only` to build matrices, stacks and masks without running Randomise.
Override saved CPU settings with `--npar N --nthread N`. For example,
`--npar 2 --nthread 4` runs at most two map tests with four workers each and
requires at least eight available CPU threads. The run's `plan.json` records the
effective settings; the original saved plan is retained.
Use `--report-only` to regenerate the visual report for an existing completed
run without repeating permutations. Pass `--reference-anatomy /path/to/T1w.nii.gz`
with `--report-only` to use an anatomical template for the regenerated slices.
Add `--gm-mask /path/to/gm.nii.gz` and
`--wm-mask /path/to/wm.nii.gz` together to supply tissue masks for that report.
In the browser, choose **Interface → Regenerate report**, select the completed
run folder (containing `plan.json`, `results.json`, and the statistical maps),
then click **Regenerate report**. The previous HTML/assets are backed up under
`.report-history/`. A new browser tab opens during the click and displays the
updated report when generation finishes. If popups are blocked, use **Open
report in new tab**. No cohort registration or permutation rerun is needed.
The report opens on an overview tab and provides a separate tab for each
map/contrast/correction test, including tests without significant voxels.
Model/contrast details and interpretation have their own tabs. Navigation works
offline, supports arrow keys/Home/End, and prints all panels.
The overview includes the actual number of tested population-mask voxels and
`Coverage (%) = 100 × significant voxels / tested mask voxels`. Counts and
plots use strict corrected p < 0.05 (`1-p > 0.95`). The full-precision overview
is also exported as `report_assets/overview.tsv`.
**Across metabolites and contrasts** offers None (default), Bonferroni, Holm,
Benjamini–Hochberg FDR and Benjamini–Yekutieli FDR. Select it in Randomise settings
or override it when regenerating a saved report. Each metabolite/contrast has one
global-null p-value: the minimum spatially FWE-corrected p in its tested mask.
All tests are included, with TFCE and voxelwise output treated as separate
families. The overview shows global and adjusted p-values, family size and the
test decision. Significant voxel counts/coverage and clusters are gated by
adjusted test p < 0.05; within-map counts are retained for comparison.
This is correction of test-level global hypotheses, not joint voxelwise error
control across every map. BH assumes independence or positive dependence; BY
allows arbitrary dependence. These are not adjustments of descriptive regression
p-values. CLI: `--multiple-comparisons none|bonferroni|holm|fdr_bh|fdr_by`.
Method definitions follow the [R statistics p.adjust documentation](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/p.adjust.html).
Each significant result gets up to eight slices in each anatomical plane.
Slice colors show the matching **raw t- or F-statistic**, masked by corrected
significance; neither p-values nor TFCE-transformed values determine the color.
The colorbar is explicitly labelled **t-statistic** or **F-statistic**.
Beneath the slices, the GM/WM histogram shows those raw statistics. The two
tissues share bins, with heights shown as percentages within each tissue.
The subject-level plot shows one point per included subject/session, averaged
across the same significant voxels. Numeric regressions display R², the
two-sided OLS slope p-value, and a shaded 95% pointwise confidence interval for
the fitted mean. They are descriptive post-selection associations, not a second
confirmatory test or the adjusted voxelwise Randomise result.
Each run writes a new `runs/<name>` folder and refuses to replace an existing
one. Its plan records model columns, contrasts, selected-row order, exclusion
audit, quality units/criteria, original paths and input size/mtime fingerprints.
For every metabolite it writes `coverage.nii.gz`, the binary
`population_mask.nii.gz`, `individual_masks/<participant_session>.nii.gz`, and
the `signals.nii.gz` 4D stack under `runs/<name>/<metabolite>/`.
All 4D stacks follow the same explicit model-row order. NIfTI dimensionality,
grid agreement and finite/binary mask values are checked by the background job.

Choose **Existing studies** in the Interface selector to access the established
cohort setup, TemplateFlow anatomy, DWI/structural, SwE and report workflows
outlined below.

## Study setup

Select the cohort registry and a registered cohort in the sidebar. The default
registry is the same `VLAD_configs.txt` used by the command line; set
`VLAD_CONFIG_FILE` before launching to choose another one. You can register an
existing `config_global.sh`, or save cohort settings from the setup form.
The setup form has three tabs: **Study paths**, **Reference anatomy**, and
**Image matching and quality**, with a shared **Save study settings** action.

Choose reference anatomy from the TemplateFlow dropdown, its resolution and,
where applicable, template cohort. Press **Load template** to fetch that image
or reuse a cached copy. Browsing the catalogue does not download anatomy.
The reference template and image **Space label** must agree. A custom `.nii`
or `.nii.gz` path is also supported. TemplateFlow's resolution index identifies
the reference anatomy; the separate image-resolution field matches the exact
`res-` token in your derivative filenames. These need not be the same index or
voxel size. See the [TemplateFlow client documentation](https://www.templateflow.org/usage/client/).

The subject-visit source accepts a `covars.tsv` or CSV with `subject_id` and
`session_id`; `participant_id` is accepted as the BIDS alternative. Identifiers
are read as text, preserving leading zeros, and `sub-`/`ses-` prefixes are
normalised. Duplicate or missing pairs are rejected. VLAD writes the ordered
`SUBJECT_SESSION` list into the study's `Listes/AllSubjects.txt`, preserves the
source table, and preselects it on the design page. The original one-entry-per-line
text format remains supported.

The report-export field follows `<Study folder>/reports` until you enter a
custom path.

Paths belong to the machine running VLAD, including input images, reference
anatomy, subject lists, cohort outputs and report exports. In a container, use
its mounted paths. Enter paths directly or click **Browse…** beside a path field.
The desktop chooser selects a file, folder, or output filename and fills in the
original path. Additional masks support selecting multiple files. Cancelling
leaves the current value unchanged. There are no uploads: choosing inputs does
not transfer or stage files, save settings, or start an analysis.

The chooser opens on the **computer running VLAD** and needs a desktop session.
On macOS, NIfTI **Browse** controls use the system file picker. For a remote/headless server
or a container without desktop access, paste its paths into the editable fields.
The command preview and explicit execution buttons work in either case.

Study setup composes a copyable `vlad configure` command from your inputs.
**Save study settings** executes that command to write configuration and the
normalised subject list. The source table, anatomy and masks remain at their
original paths. Use `./vlad configure --help` for the headless equivalent.

Preparation, analysis and report pages also show their commands before execution.
Changing settings updates the displayed command. Click **Prepare cohort data**,
**Start analysis** or **Generate report** to execute the displayed arguments and
follow the background job's live log. Analysis execution stays disabled until
the required data and design are ready; the command can still be copied.
The command includes the current workspace and cohort registry so copying it
to a terminal uses the same study. Merely viewing a command starts no job.

Use letters, numbers and dashes for cohort, analysis and model names. The
legacy imaging engine currently needs a whitespace-free study folder. Legacy
preparation also needs whitespace-free input/reference/subject paths; the new
Python derivative discovery reads source paths with spaces. Spreadsheet editing
and Python report paths support spaces.

Saving settings establishes the cohort configuration. Use its preparation
action to prepare the selected maps without desktop dialogs. Inputs must still
meet the [cohort preparation requirements](workflow.md); saving a configuration
does not itself preprocess or register images. Existing prepared cohorts can
proceed directly to design and analysis.

### Derivative discovery and masks

**BIDS derivatives** searches the processed-image tree recursively, including
`mrsiprep/` and `dwi-preprocessing/` layouts. It matches each subject/session,
the exact `space-` label, optional `res-` label, and any additional entity
filters such as `run-01`, `acq-dsiNdir129` or `model-SHORE`. Leave resolution
empty only when the selection is unambiguous. Missing images, multiple matches,
raw 4D diffusion series and incompatible image grids stop preparation.

For MRSI, select the `met-` labels and the signal `desc-` label (normally
`signal`). For DWI/DTI, select scalar-map descriptions, suffixes or filename
patterns, such as `dipygfa`, `GFA` or `*desc-dipygfa*_GFA.nii.gz`. The preparation
step copies canonical inputs into `<Study folder>/prepared/`; it never edits
the source derivative tree. Each 4D stack follows the saved design subject
order. A changed preparation manifest or subject list invalidates cached stacks.

The MRSI quality mask uses finite values satisfying all three strict defaults:
CRLB `<20`, FWHM `<0.1` and SNR `>10`. Adjust the thresholds in setup if needed.
Quality maps must match the signal map's space, resolution and grid. The
alternative is a supplied binary population mask containing finite 0/1 values
on that same grid. Preparation exports per-visit masks and per-metabolite
population masks; the run's coverage percentage controls how many selected
visits must pass at each voxel. In the guided GUI, **Anatomical restriction**
can further limit each metabolite mask without combining masks across metabolites.

Tissue masks must already be registered in the selected image space. The
bundled HarvardOxford masks use legacy MNI coordinates; select them only when
appropriate and confirm their space. Grid resampling does not register anatomy.
Choose a matching tissue preset for DWI/structural analysis; missing masks are
reported before launch. Native subject-specific `space-dwi`/`space-T1w` maps
must be normalised upstream to a shared space for multi-subject voxelwise work.

If the source covariates include visits without usable images, build and filter
the design first. Save it, return to Study setup and choose that saved analysis
under **Population to prepare**. Both matching preview and preparation then use
that explicit subject order; no visits are silently dropped. The CLI equivalent
adds `--subjects /study/Listes/List_MyAnalysis.txt` to the preparation command.
The full source covariate table remains available for other analyses.

For BIDS MRSI inputs, create any desired smoothing, metabolite sums or ratios
upstream and select those derivative labels. The legacy derived-map/smoothing
options are not applied to the new BIDS preparation path. DWI scalar smoothing
can still be selected at analysis time.

The corresponding headless command is also available outside the browser:

```bash
./vlad prep --config /study/config_global.sh --modality MRSI --non-interactive
```

Use `DTI` or `STRUCTURAL` for the other configured modalities. Existing outputs
are retained unless overwrite is explicitly selected. Review the preparation
log before building/running an analysis.

## Design and analysis

The guided design page accepts a local covariate TSV, CSV or Excel
table. It follows the preparation flow used by `mrsi_viewer`'s NBS interface:
select observations, assign covariate roles, inspect the model, then define its
hypotheses. Browser design creation does not open desktop dialogs.

VLAD detects `subject_id` or `participant_id` and `session_id` automatically.
Identifiers retain leading zeros; `sub-` and `ses-` prefixes are removed when
building VLAD's subject/session lists. A BIDS session such as `01` remains `01`.
Older combined `SUBJECT_VISIT` lists remain supported. Randomise accepts one
selected visit per participant; use SwE for repeated observations.

Filter category values or numeric bounds, include or exclude participants or
specific visits, and exclude individual data rows. Review the retained table
and exclusion reasons before selecting a main regressor and nuisance
covariates. Categorical variables can use explicit reference levels. Missing
model values are excluded jointly; a rank-deficient model is rejected. Every
export uses the same retained observation order.

Inspect the generated column names before editing contrast weights. A contrast
has one finite weight per displayed design column and at least one nonzero
weight. You can also import FSL `.con`, plain numeric rows, or CSV/TSV weights.
Named CSV/TSV files contain every design column, in any order, and optionally a
`name`, `label` or `contrast` column; VLAD reorders the weights explicitly to
the design. For example, a model with columns `Intercept`, `Score`, `Age` tests
the adjusted positive Score slope with `0 1 0` and the negative slope with
`0 -1 0`.

Custom weights replace automatic contrasts. For a model with three or more
groups, this also replaces the generated omnibus ANOVA F-test with individual
t-contrasts. The preview explains this change before saving. The saved design
JSON records column coding, reference levels, contrast labels and weights;
`<model>_selection.tsv` records the row-selection audit. Use a new analysis name
when changing a previously saved population so existing 4D data stay aligned.

Randomise reports explicitly distinguish custom voxelwise GLM hypotheses from
the descriptive regional correlations/group comparisons. These selected-region
summaries do not reproduce an adjusted custom GLM test. SwE reports continue
to apply the supplied contrast weights to their regional mixed models.

The run form selects the analysis population, matrix, modality and engine.
Common settings include permutation count, tissue masks, metabolite selection
and quality threshold; advanced options are grouped separately. The interface
uses the same scientific workflow and generated files as `./vlad run`.

Analysis runs use the existing prepared inputs and a saved matrix/subject list.
Resolve readiness messages before starting a job. The browser does not silently
choose values for unanswered scientific or destructive prompts.

## Jobs, logs and reports

The interface lists submitted jobs with their status and captured output. Use
the job controls to refresh logs or stop a running task. Logs and job metadata
are stored locally under `.local/gui/` by default; set `VLAD_GUI_STATE_DIR` to
a writable persistent study directory when sharing an installation or using
Docker.

The reports page discovers HTML reports in the selected cohort. Preview a
report or download it to view independently. Report generation remains Python
only and exports the same Feather/SVG/statistical JSON files as the CLI.

## Server and container use

For a local headless session:

```bash
./vlad gui --headless
```

The default bind is local-only. `--host 0.0.0.0` is available when you explicitly
need network or container access. The interface can access the server's study
files and start analysis processes, so use it on a trusted local machine or
behind your own authenticated access layer rather than exposing it publicly.
The GUI does not supply a multi-user authentication system.

The [container guide](../docker/README.md#browser-interface) shows loopback
port forwarding, study mounts and persistent GUI state. No browser-side imaging
installation is required; FSL and Python execute on the Streamlit server.

Launch configuration follows the official
[Streamlit run documentation](https://docs.streamlit.io/develop/api-reference/cli/run)
and [configuration options](https://docs.streamlit.io/develop/api-reference/configuration/config.toml).
