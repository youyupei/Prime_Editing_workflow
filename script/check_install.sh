#!/usr/bin/env bash
# Check that this computer can run the pipeline. Prints PASS / WARN / FAIL for each need.
#   bash script/check_install.sh [conda-prefix-folder]
# Give the folder of ready-made tool environments if you use one (needed where the compute nodes
# have no internet access).
PREFIX="${1:-${PIPELINE_CONDA_PREFIX:-}}"
fails=0
pass() { echo "PASS  $*"; }
warn() { echo "WARN  $*"; }
fail() { echo "FAIL  $*"; fails=$((fails + 1)); }

command -v python3 >/dev/null 2>&1 && pass "python3: $(python3 --version 2>&1)" || fail "python3 not found (needed for the input check)"

if command -v conda >/dev/null 2>&1; then
  pass "conda: $(conda --version 2>&1)"
else
  fail "conda not found. Install Miniforge: https://github.com/conda-forge/miniforge"
fi

if command -v snakemake >/dev/null 2>&1; then
  v="$(snakemake --version 2>&1 | head -1)"
  if [[ "${v%%.*}" =~ ^[0-9]+$ && "${v%%.*}" -ge 8 ]]; then pass "snakemake $v"; else fail "snakemake $v is older than 8 (see docs/quickstart.md, step 0)"; fi
else
  fail "snakemake not found. Create it with: conda env create -f environment.yaml; conda activate edit-pipeline"
fi

if command -v sbatch >/dev/null 2>&1; then
  if python3 -c "import snakemake_executor_plugin_slurm" 2>/dev/null; then pass "SLURM found and the snakemake SLURM plugin is installed"
  else warn "SLURM found but the snakemake SLURM plugin is not installed (only needed for --slurm)"; fi
else
  pass "no SLURM here: run with --cores (the default)"
fi

if [[ -n "$PREFIX" ]]; then
  if [[ -d "$PREFIX" && -n "$(ls -A "$PREFIX" 2>/dev/null)" ]]; then pass "tool environments found in $PREFIX"
  else warn "no ready-made tool environments in $PREFIX (they are built on first use, which needs internet)"; fi
else
  if command -v curl >/dev/null 2>&1 && curl -sI --max-time 8 https://conda.anaconda.org >/dev/null 2>&1; then
    pass "internet access to conda channels: the tool environments can be built on first use"
  elif command -v wget >/dev/null 2>&1 && wget -q --spider --timeout=8 https://conda.anaconda.org 2>/dev/null; then
    pass "internet access to conda channels: the tool environments can be built on first use"
  else
    warn "no internet access to conda channels from here. Build the environments on a computer that has it, or pass a folder of ready-made ones (--conda-prefix)"
  fi
fi

free_gb=$(df -Pk . 2>/dev/null | awk 'NR==2 {printf "%d", $4/1048576}')
[[ -n "$free_gb" ]] && pass "${free_gb} GB free in this folder (plan about 1 GB per sample)"

echo
if [[ $fails -eq 0 ]]; then echo "Ready. Try: bash run_pipeline.sh --test"; else echo "$fails problem(s) to fix first."; exit 1; fi
