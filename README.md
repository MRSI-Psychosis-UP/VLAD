# VLAD

VLAD is a bash-based workflow for voxel-based analyses of MRSI, DTI, and structural MRI data. It prepares cohort configuration, builds FSL-compatible design matrices from Excel files, runs Randomise or longitudinal SwE analyses, creates result snapshots, and renders HTML summaries from R Markdown.

This repository contains the current bash workflow and the Python/R helper files required by `VLAD_beta7.sh`.

## Included files

- `VLAD_beta7.sh`: main analysis script.
- `Prep_VLAD_b6.1.sh`: interactive cohort/data preparation script.
- `create_matrix_randoMRSI_beta7.py`: design and contrast matrix creation for standard Randomise analyses.
- `create_matrix_VLADlov_swe_alpha2.py`: design, contrast, and subject file creation for FSL SwE longitudinal analyses.
- `create_matrix_VLADlov_afni_alpha1.py`: optional AFNI `3dLME` helper.
- `compute_clr_alpha1.py`: centred log-ratio (CLR) maps and CLR quality mask of one subject, called by the preparation script.
- `resample_masks_b3_replace.py`: mask resampling helper used during preparation.
- `snapshot_results_randomise_beta5.py`: PNG snapshot generation for significant maps.
- `Randomise_sum_up_v3.Rmd`: Randomise HTML summary.
- `SWE_sum_up_v1.5.2.Rmd`: SwE HTML summary.
- `Masks/`: standard HarvardOxford-derived masks that can be selected during cohort configuration.

## External prerequisites

Install these outside Python/R before running VLAD:

- Bash 4 or newer. Both VLAD shell entrypoints verify this and automatically restart with a compatible Bash found in `PATH` or a standard Homebrew location.
- FSL with `fslmaths`, `fslmerge`, `fslsplit`, `fslstats`, `fslval`, `flirt`, `Text2Vest`, and `randomise` or `randomise_parallel` in `PATH`.
- FSL SwE command `swe` if using `--longitudinal swe`.
- AFNI with `3dLME` in `PATH` if using `create_matrix_VLADlov_afni_alpha1.py`.
- R, Rscript, and Pandoc for the HTML reports.
- A Python 3 installation with Tk support, because the matrix helpers open an Excel file-selection dialog.
- `zenity` for the interactive preparation script dialogs on Linux. macOS uses its native file and folder choosers instead.

macOS ships `/bin/bash` 3.2, which is too old for VLAD. Install a current Bash once with `brew install bash`, then run the scripts directly with `./Prep_VLAD_b6.1.sh` or `./VLAD_beta7.sh`. Do not force `/bin/bash`; if automatic discovery is unsuitable, set `VLAD_BASH_BIN` to the compatible Bash executable you want VLAD to use.

## Python setup

From the repository root:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
```

When running the main script, either keep this environment activated or point VLAD to it:

```bash
export VLAD_PYTHON_BIN="$(pwd)/.venv/bin/python"
```

If you use `pyenv`, the main script also accepts:

```bash
./VLAD_beta7.sh --python-env venv-mri ...
```

`Prep_VLAD_b6.1.sh` uses the active `python3`, or the interpreter named by `VLAD_PYTHON_BIN`, for mask validation and resampling. It checks for `nibabel`, `nilearn`, and `numpy` before preparing masks and stops with a clear message if they are unavailable.

## R setup

From the repository root:

```bash
Rscript install_R_packages.R
```

The R package list is stored in `requirements.R`. Some packages, especially `arrow`, can require system libraries depending on the operating system.

## First-time VLAD setup

Run all setup commands from the repository root. The setup script stores paths relative to where it is installed, so avoid launching it from another working directory.

Make the scripts executable if the clone did not preserve file modes:

```bash
chmod +x VLAD_beta7.sh Prep_VLAD_b6.1.sh
```

Launch the scripts directly as shown below. Their interpreter bootstrap checks for Bash 4 or newer and preserves all command-line arguments if it needs to restart under a newer Bash.

Activate the Python environment before preparation (or export `VLAD_PYTHON_BIN` as shown above):

```bash
source .venv/bin/activate
./Prep_VLAD_b6.1.sh
```

For 7T MRSI preparation, pass the B0 mode during preparation:

```bash
./Prep_VLAD_b6.1.sh --b0 7
```

The setup script is `Prep_VLAD_b6.1.sh`. If you see older notes mentioning `VLAD_b6.1.sh` or `setup_VLAD.sh`, they refer to this preparation step.

## Cohort Setup

A cohort is one configured study/data root. Each cohort has its own `GLOBAL_DIR`, subject list, modality configuration, masks, results, and generated files.

When `Prep_VLAD_b6.1.sh` starts, it reads `VLAD_configs.txt` from the VLAD repository. If the file already contains cohort configs, it lists them by `COHORT` name and lets you choose one or create another. If it does not exist, it creates one.

For a new cohort, the script asks for:

- `GLOBAL_DIR`: the main directory for this cohort. VLAD creates `Cartes4D/`, `Masques/`, `Results/`, `Scripts/`, and `Listes/` inside it.
- `COHORT`: the short cohort name used later with `./VLAD_beta7.sh -c COHORT`.
- `T1_MNI`: anatomical reference image used for snapshots and mask alignment.
- `DIR_RANALYSES`: where rendered R summary reports should be copied.
- `LIST_ALL_SUBJECTS`: a text file containing all available subjects and visits.

The subject list must contain one subject/visit per line, using the format:

```text
SUBJECT_VISIT
```

For example:

```text
001_V1
001_V2
002_V1
```

VLAD expects a single underscore separator: the text before the underscore becomes `sub-`, and the text after it becomes `ses-`. The examples above are expected to match files such as `sub-001_ses-V1_...`.

After global setup, choose the modality to configure. For MRSI, type:

```text
mrsi
```

The MRSI setup asks for:

- `NII_DIR_MRSI`: directory containing the MRSI NIfTI files. VLAD searches recursively inside this directory.
- Compression: whether files end in `.nii.gz` or `.nii`.
- `MRSI_SPACE_LABEL`: the value after `space-`, default `mni`.
- `MRSI_EXTRA_TAGS`: optional BIDS-like tags inserted after the space label, for example `res-3.0mm`.
- `MRSI_MASK_LIST`: masks to prepare for MRSI. These are copied/resampled under the cohort `Masques/` tree.
- Metabolite names. Defaults are `CrPCr NAA NAAG GPCPCh Ins Glu Gln GABA GSH`.
- Per-metabolite file descriptions. Defaults are `signal_filtbiharmonic_pvcorr` and `crlb`.
- Global MRSI file descriptions. Defaults are `fwhm` and `snr`.

## Standard Masks

The repository includes standard masks in `Masks/`. During cohort configuration, when `Prep_VLAD_b6.1.sh` asks for `MRSI_MASK_LIST`, you can select one or more of these files. The preparation script copies them into the cohort mask directory, or resamples them to the cohort reference image when needed:

```text
GLOBAL_DIR/Masques/<COHORT>/mrsi/
```

Keep the filenames unchanged, because `VLAD_beta7.sh` searches for masks by these names when using `--mask`.

If you want every `--mask` preset to be available later, select all six standard masks during MRSI cohort configuration.

Included masks:

- `HarvardOxford-white-grey-matter.nii.gz`: default whole white plus grey matter mask.
- `HarvardOxford-white-matter.nii.gz`: white matter mask.
- `HarvardOxford-grey-matter.nii.gz`: grey matter mask.
- `HarvardOxford-cortex.nii.gz`: cortical grey matter mask.
- `HarvardOxford-subcortical-nuclei.nii.gz`: subcortical nuclei mask.
- `HarvardOxford-white-grey-matter-cerebellum.nii.gz`: white plus grey matter plus cerebellum mask.

Mask presets in `VLAD_beta7.sh` use these files:

- default: `HarvardOxford-white-grey-matter.nii.gz`
- `--mask wmgm`: white-grey-matter, white-matter, grey-matter
- `--mask wmgmbg`: white-grey-matter, white-matter, cortex, subcortical-nuclei
- `--mask onlygrey`: grey-matter
- `--mask onlywhite`: white-matter
- `--mask onlygreydetail`: grey-matter, cortex, subcortical-nuclei
- `--mask cerebellum`: white-grey-matter-cerebellum

The mask input accepts a single `.nii`/`.nii.gz` image, multiple files selected in the chooser, or a text manifest ending in `.txt` or `.list`. Manifest lines may contain mask paths or filenames; blank lines and lines beginning with `#` are ignored. A NIfTI image is never read as a text manifest.

### DTI analysis mask

DTI uses one primary analysis mask per cohort. During DTI preparation, select a single mask; its original filename can be arbitrary, for example `FA_2500.nii.gz`, `white_matter_mask.nii.gz`, or `study_FA_threshold.nii.gz`. Preparation copies or nearest-neighbour resamples it into:

```text
GLOBAL_DIR/Masques/<COHORT>/dti/
```

After successful preparation, `config_dti.sh` records the basename as `DTI_ANALYSIS_MASK_FILENAME`. `VLAD_beta7.sh` uses that value for both Randomise and SwE. For older cohorts without this setting, VLAD first supports the legacy `FA_2500.nii.gz` name, then accepts the only NIfTI file in the cohort DTI mask directory. If none or several are present, it stops and asks for an unambiguous primary mask.

The tissue presets selected with `--mask` apply to MRSI and structural analyses, not DTI. Supplying `--mask` with `-t DTI` is rejected because the configured primary DTI mask is always used.

Expected MRSI filenames are:

```text
sub-SUBJECT_ses-VISIT_space-SPACE_met-METAB_desc-DESCRIPTION_mrsi.nii.gz
sub-SUBJECT_ses-VISIT_space-SPACE_desc-snr_mrsi.nii.gz
sub-SUBJECT_ses-VISIT_space-SPACE_desc-fwhm_mrsi.nii.gz
```

Example:

```text
sub-001_ses-V1_space-mni_met-NAANAAG_desc-signal_filtbiharmonic_pvcorr_mrsi.nii.gz
sub-001_ses-V1_space-mni_met-NAANAAG_desc-crlb_mrsi.nii.gz
sub-001_ses-V1_space-mni_desc-snr_mrsi.nii.gz
sub-001_ses-V1_space-mni_desc-fwhm_mrsi.nii.gz
```

DTI and structural setup use one `*_BIDS_INFIX` value for the BIDS tags between `sub-SUBJECT_ses-VISIT` and `desc-DESCRIPTION`. Enter it without leading or trailing underscores; the script also accepts and normalizes them.

Expected DTI and structural filenames are:

```text
sub-SUBJECT_ses-VISIT_<BIDS_INFIX>_desc-DESCRIPTION_<SUFFIX>.nii.gz
```

Defaults:

```text
DTI_BIDS_INFIX=space-mni_acq-dti
DTI_DATA_SUFFIX=dwi
STRUCTURAL_BIDS_INFIX=space-mni_acq-memprage
STRUCTURAL_DATA_SUFFIX=T1w
```

Examples:

```text
sub-001_ses-V1_space-mni_acq-dti_desc-gFA_dwi.nii.gz
sub-001_ses-V1_space-mni_acq-memprage_desc-mwp1_T1w.nii.gz
```

During MRSI preparation, VLAD validates the expected files, creates derived sum/ratio/quotient maps, and creates subject-level quality masks using SNR, FWHM, and CRLB. Missing files are reported in `GLOBAL_DIR/not_found.txt`.

The preparation script creates:

- `GLOBAL_DIR/config_global.sh`
- `GLOBAL_DIR/config_mrsi.sh`
- an entry in local `VLAD_configs.txt` pointing to `GLOBAL_DIR/config_global.sh`

`VLAD_configs.txt` is intentionally ignored by git because it contains computer-specific absolute paths. `VLAD_configs.example.txt` shows the expected format.

## Cohort Selection

The main script selects a cohort from `VLAD_configs.txt`.

Use `-c` when you know the cohort name:

```bash
./VLAD_beta7.sh -c ARMS -t MRSI -n AllSubjects -m PatientsVsControls
```

If `-c` is omitted, VLAD lists all configured cohorts and asks you to select one interactively. The `-c` value must match the `COHORT` value stored in the selected cohort's `config_global.sh`.

## Analysis Name and Matrix Name

`-n` and `-m` are not interchangeable.

`-n` or `--name` is the analysis/population name. It identifies the selected population and controls these generated paths:

```text
GLOBAL_DIR/Listes/List_<NAME>.txt
GLOBAL_DIR/Cartes4D/<NAME>/
GLOBAL_DIR/Results/<NAME>/
```

Use a stable name for the group of subjects included in the analysis, for example:

```bash
-n AllSubjects
-n PatientsVsControls
-n BaselineOnly
```

If `List_<NAME>.txt` does not exist, VLAD can create it while building the matrix. The matrix helper opens an Excel file, asks for the sheet and columns to include, drops rows with missing values, and writes the selected subject list. It defaults to an Excel subject column named `Nom_dossier`; if that column is absent, it asks for the subject column name. The subject values must use the same `SUBJECT_VISIT` format as the global subject list.

`-m` or `--matrix` is the design/contrast name. It controls files under `GLOBAL_DIR/Results/<NAME>/`, such as:

```text
<MATRIX>.mat
<MATRIX>.con
<MATRIX>.csv
main_variable_<MATRIX>.txt
```

Use a name that describes the statistical model, for example:

```bash
-m Group
-m GroupAgeSex
-m SymptomsAgeSex
```

Avoid spaces and underscores in both names. VLAD warns about underscores because they can break parts of the R summary. Prefer letters, numbers, and dashes.

## Running an Analysis

General form:

```bash
./VLAD_beta7.sh -c COHORT -t MRSI -n ANALYSIS_NAME -m MATRIX_NAME -p 500
```

Example MRSI group comparison using absolute metabolites, ratios to sum, quotients, and detailed tissue masks:

```bash
./VLAD_beta7.sh \
  -c ARMS \
  -t MRSI \
  -n PatientsVsControls \
  -m GroupAgeSex \
  -p 500 \
  --metabs NAANAAG CrPCr Ins GPCPCh GluGln \
  --sum \
  -q '*onCrPCr' \
  --mask wmgmbg
```

Preparation only:

```bash
./VLAD_beta7.sh -c ARMS -t MRSI -n PatientsVsControls -m GroupAgeSex --sum --prepare
```

Analyze existing Randomise/SwE results and render the R summary only:

```bash
./VLAD_beta7.sh -c ARMS -t MRSI -n PatientsVsControls -m GroupAgeSex --analyze
```

Prepare now and queue the analysis for later:

```bash
./VLAD_beta7.sh -c ARMS -t MRSI -n PatientsVsControls -m GroupAgeSex --sum --prepare --batch queue
./VLAD_beta7.sh --batch run
```

## Important MRSI Options

- `-t MRSI`: selects the MRSI branch. The value is case-insensitive.
- `--b0 3`: default 3T-style analysis using `SumMetabs` and `RatioSum`.
- `--b0 7`: 7T-style analysis using 9-metabolite sums where available, with `SumMetabs9` and `RatioSum9`.
- `--b0 7as3`: analyze 7T data with the 3T-style 5-metabolite set, using `SumMetabs5` and `RatioSum5`.
- `--metabs MET1 MET2`: analyze only selected absolute metabolites.
- `--metabs none`: skip absolute metabolite analyses.
- `-s` or `--sum`: include sum and ratio-to-sum analyses. Without values, VLAD uses all configured sum outputs. With values, it restricts to selected sum/ratio outputs.
- `-q` or `--quotients`: include metabolite quotient analyses. You can list exact quotients or shell globs. Quote globs in zsh, for example `-q '*onCrPCr'`.
- `--clr [MET1 MET2]`: include centred log-ratio (CLR) analyses of all 5 metabolites, or only of the selected ones. See [Centred log-ratio](#centred-log-ratio-clr).
- `--mask wmgm`: analyze `white-grey-matter`, `white-matter`, and `grey-matter`.
- `--mask wmgmbg`: analyze `white-grey-matter`, `white-matter`, `cortex`, and `subcortical-nuclei`.
- `--mask onlygrey`, `--mask onlywhite`, `--mask onlygreydetail`, or `--mask cerebellum`: narrower mask presets.
- `--qualithresh 50`: require at least 50 percent of subjects to have valid quality mask coverage in a voxel. Default is `68`.
- `--cards`: force recreation of the 4D cards and 4D QMasks. Volumes are merged in the order of `List_<NAME>.txt`; each card has a `_subjects.txt` file recording that order.
- `--smooth [sigma]`: create smoothed 4D cards, including MRSI cards. Smoothing is applied before the analysis quality/tissue mask; default sigma is `1`.
- `--logarithm`: apply log transform before Randomise or SwE.
- `-p 500`: number of permutations. Default is `300`.
- `--noparallel`: use `randomise` instead of `randomise_parallel`.
- `--longitudinal swe`: use the FSL SwE workflow and the SwE R summary.
- `--confirmation little`: rerun with higher permutations and warnings disabled.
- `--confirmation masked`: confirmation mode using subject-level quality masks.
- `-cm` or `--confirmation_M`: prepare masked confirmation design files.
- `--remakeall`: delete the current `Cartes4D/<NAME>`, `Results/<NAME>`, and `Listes/List_<NAME>.txt` outputs before rebuilding.

Because `-m` means matrix, use the long option `--mask` for tissue masks.

These `--mask` presets are for MRSI and structural analyses. DTI uses its configured primary analysis mask instead.

For help:

```bash
./VLAD_beta7.sh --help
```

## Centred log-ratio (CLR)

In each voxel, `CLR(x) = ln(x) - mean(ln(NAANAAG, CrPCr, GPCPCh, Ins, GluGln))`. It is an alternative to the ratio to the sum of metabolites, for transversal MRSI analyses only.

New MRSI preparations create the CLR maps automatically. To add them to a cohort that is already prepared, without redoing its configuration, run the command below and select the cohort. Existing maps and quality masks are only read; the CLR files are created next to them and `METABCLR` is added to `config_mrsi.sh`.

```bash
./Prep_VLAD_b6.1.sh --clr-only
```

If the concentration maps or quality masks change later, recreate the CLR maps with `./Prep_VLAD_b6.1.sh --overwrite --clr-only`.

Example, CLR only:

```bash
./VLAD_beta7.sh -c ARMS -t MRSI -n PatientsVsControls -m GroupAgeSex --metabs none --clr
```

- Maps are named `NAANAAGCLR`, `CrPCrCLR`... at 3T, and `NAANAAGCLR5`, `CrPCrCLR5`... at 7T (`--b0 7` or `--b0 7as3`). The set of 5 is also used at 7T because `NAAG` and `Gln` alone are too unstable.
- Selecting one metabolite only limits what is tested. The mean always uses the 5 metabolites.
- The CLR quality mask keeps a voxel only if the 5 metabolites have good quality and a value above 0. It is used for all the CLR maps.
- `--clr` is refused with `--smooth`, `--logarithm` and `--longitudinal`.
- A CLR is relative to the geometric mean of the set. The 5 CLR values sum to 0 in each voxel, so if one metabolite increases alone, the CLR of the 4 others decreases. Interpret the 5 results together, with the absolute values or the quotients.

## Files intentionally not committed

The repository ignores local cohort configuration, queued batch commands, analysis outputs, old experiments, publication figures, editor settings, and the separate `VLAD_py/` Python application repository. Those files are either machine-specific, generated, or part of a separate project.
