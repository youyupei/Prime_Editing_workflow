#!/usr/bin/env bash
# Run the edit-calling pipeline without writing any config file.
# Start with:  ./run_pipeline.sh --help
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
VERSION="$(cat "$ROOT/VERSION" 2>/dev/null || echo unknown)"

usage() {
cat <<EOF
Edit-calling pipeline $VERSION

Usage:
  ./run_pipeline.sh --sample-sheet SHEET.tsv --out RESULTS_FOLDER [options]
  ./run_pipeline.sh --test [--out FOLDER]        run on small simulated data (about 5 minutes)
  ./run_pipeline.sh --example [--out FOLDER]     run on the mock example in example/ (your first run)

Required (not with --test or --example):
  --sample-sheet FILE   tab-separated sheet with the columns sample, fastq, reference
                        (optional: sample_type, group). See config/example_sample_sheet.tsv
  --out FOLDER          where the results are written (created if missing)

Options:
  --cores N             CPU cores to use (default 4)
  --samples a,b,c       run only these samples of the sheet
  --check-only          check the inputs and show what would run; run nothing
  --no-report           do not make the HTML report (tables only)
  --slurm               submit one job per step to a SLURM cluster (uses profile/slurm)
  --conda-prefix DIR    folder holding (or to hold) the tool environments; needed on a
                        cluster whose compute nodes have no internet. Or set PIPELINE_CONDA_PREFIX
  --no-conda            do not build the tool environments; use bowtie2, samtools, python
                        (pandas, pysam) and R (rmarkdown) already on your PATH instead
  --set KEY=VALUE       change a setting from config/example.yaml, e.g. --set min_baseq_unintended=30
                        (can be repeated)
  --version             print the version
  -h, --help            this text

Examples:
  ./run_pipeline.sh --sample-sheet my_samples.tsv --out results --check-only
  ./run_pipeline.sh --sample-sheet my_samples.tsv --out results --cores 8
EOF
}

die() { echo "ERROR: $*" >&2; exit 2; }

SHEET="" OUT="" CORES=4 SAMPLES="" CHECK_ONLY=0 NO_REPORT=0 TEST=0 EXAMPLE=0 SLURM=0 USE_CONDA=1
PREFIX="${PIPELINE_CONDA_PREFIX:-}"
SETS=()
while [[ $# -gt 0 ]]; do
  case "$1" in
    --sample-sheet) [[ $# -ge 2 ]] || die "--sample-sheet needs a file"; SHEET="$2"; shift 2;;
    --out)          [[ $# -ge 2 ]] || die "--out needs a folder"; OUT="$2"; shift 2;;
    --cores)        [[ $# -ge 2 ]] || die "--cores needs a number"; CORES="$2"; shift 2;;
    --samples)      [[ $# -ge 2 ]] || die "--samples needs a comma-separated list"; SAMPLES="$2"; shift 2;;
    --conda-prefix) [[ $# -ge 2 ]] || die "--conda-prefix needs a folder"; PREFIX="$2"; shift 2;;
    --set)          [[ $# -ge 2 && "$2" == *=* ]] || die "--set needs KEY=VALUE"; SETS+=("$2"); shift 2;;
    --no-conda)     USE_CONDA=0; shift;;
    --check-only)   CHECK_ONLY=1; shift;;
    --no-report)    NO_REPORT=1; shift;;
    --slurm)        SLURM=1; shift;;
    --test)         TEST=1; shift;;
    --example)      EXAMPLE=1; shift;;
    --version)      echo "$VERSION"; exit 0;;
    -h|--help)      usage; exit 0;;
    *)              usage; die "unknown option: $1";;
  esac
done

[[ "$CORES" =~ ^[0-9]+$ && "$CORES" -ge 1 ]] || die "--cores must be a whole number, got '$CORES'"
command -v snakemake >/dev/null 2>&1 || die "snakemake is not available. Install it and activate it (see docs/quickstart.md, step 0), then run this again."
command -v python3 >/dev/null 2>&1 || die "python3 is not available (needed for the input check)."

abspath() { (cd "$(dirname "$1")" 2>/dev/null && printf '%s/%s\n' "$(pwd)" "$(basename "$1")"); }

if [[ $EXAMPLE -eq 1 ]]; then
  [[ -n "$OUT" ]] || OUT="example_output"
  mkdir -p "$OUT"; OUT="$(abspath "$OUT")"
  # the committed sheet uses paths relative to the repository; write a copy with full paths
  SHEET="$OUT/example_sample_sheet.tsv"
  sed "s#\texample/#\t$ROOT/example/#g" "$ROOT/example/example_sample_sheet.tsv" > "$SHEET"
  echo "== Mock example data (simulated, in $ROOT/example); sample sheet: $SHEET"
elif [[ $TEST -eq 1 ]]; then
  [[ -n "$OUT" ]] || OUT="pipeline_test_output"
  mkdir -p "$OUT"; OUT="$(abspath "$OUT")"
  echo "== Making simulated test data in $OUT/test_data"
  python3 "$ROOT/tests/make_test_data.py" "$OUT/test_data"
  SHEET="$OUT/test_data/sample_sheet.tsv"
else
  [[ -n "$SHEET" ]] || { usage; die "--sample-sheet is required"; }
  [[ -n "$OUT" ]] || { usage; die "--out is required"; }
  [[ -f "$SHEET" ]] || die "sample sheet not found: $SHEET"
  mkdir -p "$OUT"; OUT="$(abspath "$OUT")"
  SHEET="$(abspath "$SHEET")"
fi

# Snakemake runs from the output folder, so short (relative) or ~ paths in the sheet would not be
# found. Work from a copy whose fastq / reference paths are full paths (relative to where you run from).
python3 - "$SHEET" "$OUT/sample_sheet_used.tsv" <<'PY'
import os, sys
src, dst = sys.argv[1:3]
with open(src, newline="") as fh:
    lines = fh.read().split("\n")
header = lines[0].rstrip("\r").split("\t") if lines else []
cols = [i for i, c in enumerate(header) if c.strip() in ("fastq", "reference")]
out = []
for n, line in enumerate(lines):
    cells = line.split("\t")
    if n > 0 and line.strip() and len(cells) == len(header):
        for i in cols:
            p = cells[i].strip()
            if p:
                cells[i] = os.path.abspath(os.path.expanduser(p))
    out.append("\t".join(cells))
with open(dst, "w") as fh:
    fh.write("\n".join(out))
PY
SHEET="$OUT/sample_sheet_used.tsv"

CONFIG="$OUT/config_used.yaml"
{
  echo "# written by run_pipeline.sh; edit and pass with --configfile to run snakemake by hand"
  echo "sample_sheet: \"$SHEET\""
  echo "output_dir: \"$OUT\""
  [[ -z "$SAMPLES" ]] || echo "samples: [${SAMPLES}]"
  [[ $NO_REPORT -eq 0 ]] || echo "make_report: false"
  for kv in ${SETS[@]+"${SETS[@]}"}; do echo "${kv%%=*}: ${kv#*=}"; done
} > "$CONFIG"

echo "== Checking the inputs"
CHECK=(python3 "$ROOT/script/validate_inputs.py" --sample-sheet "$SHEET" --out "$OUT")
[[ -z "$SAMPLES" ]] || CHECK+=(--samples "$SAMPLES")
"${CHECK[@]}" || { echo; echo "The inputs have problems (see above). Nothing was run."; exit 1; }

SM=(snakemake -s "$ROOT/Snakefile" --configfile "$CONFIG" --directory "$OUT" --keep-going)
if [[ $USE_CONDA -eq 1 ]]; then
  SM+=(--use-conda)
  [[ -z "$PREFIX" ]] || SM+=(--conda-prefix "$PREFIX")
fi
if [[ $SLURM -eq 1 ]]; then SM+=(--profile "$ROOT/profile/slurm"); else SM+=(--cores "$CORES"); fi

if [[ $CHECK_ONLY -eq 1 ]]; then
  echo "== What would run (dry-run)"
  "${SM[@]}" --dry-run 2>&1 | tail -25 || true
  echo; echo "Check finished; nothing was run. Remove --check-only to run."
  exit 0
fi

echo "== Running (settings in $CONFIG)"
if "${SM[@]}"; then
  echo
  echo "Done. Start with:"
  echo "  $OUT/results_summary.tsv    one row per sample"
  [[ $NO_REPORT -eq 1 ]] || echo "  $OUT/reports/demux_bam_report.html    the report (copy it to your computer and open it in a browser)"
  echo "  $OUT/README_results.txt     what every result file is"
  if [[ $TEST -eq 1 ]]; then
    echo "== Checking the test results"
    python3 "$ROOT/tests/check_test_results.py" "$OUT" "$OUT/test_data"
  fi
  if [[ $EXAMPLE -eq 1 ]]; then
    echo "== Checking the example results"
    python3 "$ROOT/tests/check_example_results.py" "$OUT" "$ROOT/example"
  fi
else
  echo
  echo "Something failed. Read the first error message above (the lines starting with 'Error in rule')."
  echo "Logs are in $OUT/logs and $OUT/.snakemake/log. Common fixes: docs/quickstart.md, 'If something goes wrong'."
  echo "Run the same command again after fixing it: finished steps are not repeated."
  exit 1
fi
