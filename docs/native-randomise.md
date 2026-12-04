# Native threaded Randomise

The guided workflow uses one FSL `randomise` process per map test. `npar` is the
maximum number of simultaneous tests; `nthread` is the number of native C++
permutation threads inside each test. VLAD rejects allocations where
`npar × nthread` exceeds the logical CPUs available to the process, including
CPU affinity and Linux container quotas.

With `nthread=1`, VLAD uses the installed FSL `randomise`. With `nthread>1`, it
builds and uses `vlad_randomise`, a source patch to FSL Randomise 2203.3
(upstream commit `9c5dbb11cfefadb85746402220d81036aabd5603`). The threaded
program writes the usual FSL outputs directly and reports permutation progress.
It does not require `fsl_sub` or scheduler configuration.

## Build

The first threaded run builds the executable automatically. To build it ahead
of time, run:

```bash
./.venv/bin/python -m vlad.native_randomise.build
```

Requirements are a complete FSL installation with its C++ headers, libraries,
and Randomise source, an OpenMP-enabled C++17 compiler, and `patch`. VLAD tries
the compiler supplied by FSL before compilers on `PATH`. The source revision
is verified before applying the patch; unsupported revisions produce an error.
The build never modifies the installed FSL source or executables.

Build outputs normally live under `.local/native-randomise/<fingerprint>/`,
including `bin/vlad_randomise`, `build.log`, `build.json`, and patched source.
The fingerprint includes the source patch, FSL library metadata, compiler,
and platform. A file lock prevents concurrent builds of the same executable.

Optional environment overrides:

| Variable | Purpose |
| --- | --- |
| `VLAD_RANDOMISE_SOURCE` | Directory containing the unchanged supported `randomise.cc`, `ranopts.cc`, and `ranopts.h`. |
| `VLAD_RANDOMISE_CXX` | C++ compiler command, including any needed OpenMP include or linker flags. |
| `VLAD_RANDOMISE_CACHE` | Writable cache directory for native builds. |

The build CLI also accepts `--fsl-dir`, `--source`, and `--cache-dir`.
The OpenMP build has been checked on Linux with the installed FSL GCC compiler;
macOS needs a compiler with OpenMP support. If a native build fails, its log
shows the compiler error, and `nthread=1` remains available.

## Statistical behavior

FSL's model fitting, permutation rules, TFCE, and p-value calculations are
retained. The unpermuted statistic is evaluated first to initialize TFCE's
integration step. A coordinator generates permutation vectors in FSL's original
sequence, then sends a bounded batch to independent workers. Each worker owns
its temporary matrices and image caches. Results are accumulated and written
in their original permutation order. Nested FSL and math-library parallelism
is limited to one thread per worker.

This preserves the requested seed and the serial permutation sequence across
thread counts. Exhaustive runs and small permutation spaces follow FSL's
normal behavior without fragment padding or merging. Ordinary t and F tests,
TFCE, voxelwise inference, variance smoothing, exchangeability blocks, and
two-pass normalization are supported. Upstream voxelwise-EV and multivariate
modes retain an explicitly reported serial compatibility path; the guided
workflow does not expose those modes.

The patch is derived from the University of Oxford's FSL source. Upstream
copyright and licensing remain applicable; consult the installed
`LICENCE.FSL` and [FSL source project](https://git.fmrib.ox.ac.uk/fsl/randomise).

## Validate against your FSL installation

```bash
./.venv/bin/python scripts/validate-randomise.py \
  --candidate /path/to/cache/bin/vlad_randomise \
  --reference "$FSLDIR/bin/randomise" --threads 1 2 4
```

The script creates deterministic synthetic inputs and compares every output
image array, affine, permutation-vector file, and null-distribution file with
stock FSL. Exact numerical equality is required by default. Cases cover t/F
tests, TFCE, voxelwise and uncorrected outputs, variance smoothing, blocks,
exhaustive runs, capped permutation spaces, cluster statistics, and two-pass
normalization. Use `--work-dir` to retain inputs, outputs, and logs.
