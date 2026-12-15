# BAM-based edit calling: reference table -> masked oligo reference -> R1 mapping ->
# demux_bam.py -> run summary and HTML report.
#
# Easiest way to run it: ./run_pipeline.sh --help   (it writes the config and checks the inputs).
# Directly:
#   snakemake -s <this repo>/Snakefile --configfile <config.yaml> --use-conda --cores 8 [--profile profile/slurm]
#
# Each rule runs in a conda env from envs/ (--use-conda). Without --use-conda the tools
# (bowtie2, samtools, python with pandas + pysam, R + rmarkdown) must be on PATH.
#
# Config (see config/example.yaml):
#   sample_sheet: TSV with sample, fastq (R1), reference (reference table) columns; optional
#                 sample_type (plasmid) and group columns, used only by the report.
#   output_dir:   where reference/, mapping/, demux_bam/ and reports/ are written.
#   samples:      optional subset of the sheet to run; default all.
#   make_report:  render the HTML report (default true). Set false to stop after the tables.
#   keep_tagged_bam, keep_mapping_bam: keep the per-sample BAMs (default true). Set false to
#                 delete each after the steps that need it (saves disk; reruns map again).
#   preflight_reads: reads per sample for the barcode check of the inputs; default 20000, 0 skips.
#   report_min_assigned_reads: the report's per-barcode coverage filter (MUT + WT
#                 reads); default 20.
#   report_min_alt_af: alt_af threshold for the report's barcode-level unintended-edit
#                 figures (sites below it are ignored there); default 0.05. Can only be
#                 stricter than min_alt_af; the report also shows those figures across a range
#                 of thresholds.
#   min_baseq:    demux_bam.py --min_baseq, the read-level cut (intended call and the
#                 per-read unintended-site test behind the read category); default 20.
#   min_baseq_unintended: demux_bam.py --min_baseq_unintended, the stringent cut for
#                 calling unintended sites only (reporter pileup); default 40. Not
#                 derived from min_baseq.
#   min_alt_reads, min_alt_af: a site is an unintended edit with at least this many
#                 non-reference reads and at least this non-reference frequency; defaults 10, 0.05.
#   max_alleles:  most common alleles reported per oligo; default 20 (0 = no allele table).
#   demux_suffix: optional suffix for a parameter variant, e.g. "_q40": its calls and
#                 report go to demux_bam<suffix>/ and reports/demux_bam<suffix>_report.html,
#                 so variants sit side by side. Reference and mapping are shared.
#   report_name:  optional report file stem (reports/<report_name>.html); default
#                 demux_bam<demux_suffix>_report. Lets several sample sets that share one
#                 demux_bam<suffix>/ directory each have their own report.
# Optional sample-sheet columns, used only by the report: `group` groups samples
# (default: by reference library); `sample_type` = plasmid marks a sample never exposed
# to the editor, whose called sites are the background for its library's other samples.
#
# Why R1 only, and why FINAL_OLIGO works as the reference:
#   R1 (150bp, reverse strand) covers, in order, a 0-8nt stagger, ~23nt of vector, the
#   reporter (70nt), the barcode (12nt), the polyT, the extension, and then up to ~10nt
#   of the real sgRNA scaffold's 3' end. Everything but the two ends is present and
#   contiguous in FINAL_OLIGO (the cloning stuffer it carries in place of the scaffold
#   sits 5' of the extension, outside R1's reach), so the mapping must soft-clip:
#   bowtie2 --local, never its default end-to-end mode.
#
# Why bowtie2 and not bwa: the reference has the intended and PAM / incidental RTT
# sites masked as N (make_oligo_reference.py), so neither the WT nor the edited allele
# is favoured by the aligner. bwa replaces reference N's with random bases at index
# time, which reintroduces a (random) allele preference; bowtie2 with --np 0 scores a
# reference N as neutral for every read base.

import json
import os
import sys
from datetime import datetime
from os.path import basename, join, splitext

script_dir = join(workflow.basedir, "script")
env_dir = join(workflow.basedir, "envs")
docs_dir = join(workflow.basedir, "docs")
sys.path.insert(0, script_dir)
import validate_inputs


def as_bool(value, default=True):
    if value is None:
        return default
    return value if isinstance(value, bool) else str(value).strip().lower() in ("1", "true", "yes", "y")


for _key, _hint in (("sample_sheet", "the path of your sample sheet (a tab-separated file)"),
                    ("output_dir", "the folder where the results should be written")):
    if not config.get(_key):
        raise WorkflowError(f"The config has no `{_key}` line. Add `{_key}: {_hint}`; "
                            "see config/example.yaml (or use ./run_pipeline.sh, which writes the config for you).")
if not os.path.isfile(config["sample_sheet"]):
    raise WorkflowError(f"Sample sheet not found: {config['sample_sheet']}. Check the `sample_sheet:` line of the config.")

output_dir = config["output_dir"]
reference_dir = join(output_dir, "reference")
mapping_dir = join(output_dir, "mapping")
demux_suffix = config.get("demux_suffix", "")
demux_dir = join(output_dir, "demux_bam" + demux_suffix)
report_dir = join(output_dir, "reports")
# report file stem; set report_name to give a run its own, e.g. demux_bam_report_HAP1_A
report_name = config.get("report_name", f"demux_bam{demux_suffix}_report")
make_report = as_bool(config.get("make_report"))
keep_tagged_bam = as_bool(config.get("keep_tagged_bam"))
keep_mapping_bam = as_bool(config.get("keep_mapping_bam"))
min_alt_reads = config.get("min_alt_reads", 10)
min_alt_af = config.get("min_alt_af", 0.05)
report_min_alt_af = config.get("report_min_alt_af", 0.05)
if float(report_min_alt_af) < float(min_alt_af):
    raise WorkflowError(f"report_min_alt_af ({report_min_alt_af}) is lower than min_alt_af ({min_alt_af}). "
                        "The report can only be stricter than the calling threshold: raise report_min_alt_af "
                        "or lower min_alt_af.")

BT2_INDEX_SUFFIXES = [".1.bt2", ".2.bt2", ".3.bt2", ".4.bt2", ".rev.1.bt2", ".rev.2.bt2"]
REFERENCE_SUFFIXES = [".masked.fa", ".oligos.tsv", ".sites.tsv", ".features.bed"]

_selected = config.get("samples") or None
if isinstance(_selected, str):
    _selected = [s for s in _selected.split(",") if s]
_rows, _problems = validate_inputs.sheet_rows_or_error(config["sample_sheet"], _selected)
if _problems:
    raise WorkflowError("There is a problem with the sample sheet:\n" + _problems)
SAMPLES = [r["sample"] for r in _rows]
fastq_by_sample = {r["sample"]: r["fastq"] for r in _rows}
reference_by_sample = {r["sample"]: r["reference"] for r in _rows}


def library_key(reference_path):
    """Several samples share one reference table; build each reference once, under a
    key derived from its filename (e.g. Final_reference_g.txt -> Final_reference_g)."""
    return splitext(basename(reference_path))[0]


_tables = {reference_by_sample[s] for s in SAMPLES}
if len({library_key(t) for t in _tables}) != len(_tables):
    raise WorkflowError("Two different reference tables have the same file name (apart from the folder). "
                        "Rename one of them: the file name is used to name the library in the results.")
library_by_sample = {s: library_key(reference_by_sample[s]) for s in SAMPLES}
table_by_library = {library_by_sample[s]: reference_by_sample[s] for s in SAMPLES}


def reference_prefix(sample):
    return join(reference_dir, library_by_sample[sample])


def optional_temp(path, keep):
    return path if keep else temp(path)


rule all:
    input:
        expand(join(demux_dir, "{sample}.intended.tsv"), sample=SAMPLES),
        expand(join(mapping_dir, "{sample}.stats.txt"), sample=SAMPLES),
        join(output_dir, f"results_summary{demux_suffix}.tsv"),
        join(output_dir, "run_info.txt"),
        join(output_dir, "README_results.txt"),
        [join(report_dir, report_name + ".html")] if make_report else [],
    default_target: True


rule preflight:
    """Check the inputs and say in plain language what is wrong (see script/validate_inputs.py)."""
    input:
        sample_sheet=config["sample_sheet"],
        script=join(script_dir, "validate_inputs.py"),
    output:
        join(output_dir, "preflight.txt"),
    params:
        samples=",".join(SAMPLES),
        reads=config.get("preflight_reads", 20000),
    log:
        join(output_dir, "logs", "preflight.log"),
    conda:
        join(env_dir, "python.yaml")
    shell:
        """
        python3 {input.script} --sample-sheet {input.sample_sheet} --samples {params.samples} \
            --out {output_dir} --reads {params.reads} --report-file {output} 2>&1 | tee {log}
        """


rule oligo_reference:
    input:
        table=lambda w: table_by_library[w.library],
        preflight=rules.preflight.output,
        # input, not params: tracked by mtime, so editing the script rebuilds
        script=join(script_dir, "make_oligo_reference.py"),
    output:
        multiext(join(reference_dir, "{library}"), *REFERENCE_SUFFIXES),
    params:
        prefix=join(reference_dir, "{library}"),
    log:
        join(reference_dir, "{library}.log"),
    conda:
        join(env_dir, "python.yaml")
    shell:
        """
        python3 {input.script} -r {input.table} -o {params.prefix} 2> {log}
        """


rule bowtie2_index:
    input:
        fasta=join(reference_dir, "{library}.masked.fa"),
    output:
        multiext(join(reference_dir, "{library}.masked"), *BT2_INDEX_SUFFIXES),
    params:
        prefix=join(reference_dir, "{library}.masked"),
    conda:
        join(env_dir, "mapping.yaml")
    shell:
        """
        bowtie2-build -q {input.fasta} {params.prefix}
        """


rule map_r1:
    input:
        fq=lambda w: fastq_by_sample[w.sample],
        index=lambda w: multiext(reference_prefix(w.sample) + ".masked", *BT2_INDEX_SUFFIXES),
        preflight=rules.preflight.output,
    output:
        bam=optional_temp(join(mapping_dir, "{sample}.bam"), keep_mapping_bam),
        bai=optional_temp(join(mapping_dir, "{sample}.bam.bai"), keep_mapping_bam),
    params:
        index=lambda w: reference_prefix(w.sample) + ".masked",
    log:
        # bowtie2's alignment summary
        join(mapping_dir, "{sample}.bowtie2.log"),
    threads: 16
    resources:
        mem_mb=8000,
        runtime=120,
    conda:
        join(env_dir, "mapping.yaml")
    shell:
        """
        bowtie2 --local --np 0 -p {threads} -x {params.index} -U {input.fq} 2> {log} \
            | samtools sort -@ 4 -o {output.bam} -
        samtools index {output.bam}
        """


rule mapping_stats:
    input:
        bam=rules.map_r1.output.bam,
        bai=rules.map_r1.output.bai,
    output:
        # Reads per oligo, and mapping rate / mismatch / soft-clip totals.
        idxstats=join(mapping_dir, "{sample}.idxstats.txt"),
        stats=join(mapping_dir, "{sample}.stats.txt"),
    conda:
        join(env_dir, "mapping.yaml")
    shell:
        """
        samtools idxstats {input.bam} > {output.idxstats}
        samtools stats {input.bam} > {output.stats}
        """


rule demux_bam:
    input:
        bam=rules.map_r1.output.bam,
        bai=rules.map_r1.output.bai,
        oligos=lambda w: reference_prefix(w.sample) + ".oligos.tsv",
        sites=lambda w: reference_prefix(w.sample) + ".sites.tsv",
        script=join(script_dir, "demux_bam.py"),
    output:
        intended=join(demux_dir, "{sample}.intended.tsv"),
        unintended=join(demux_dir, "{sample}.unintended_edits.tsv"),
        pileup=join(demux_dir, "{sample}.reporter_pileup.tsv"),
        alleles=join(demux_dir, "{sample}.alleles.tsv"),
        read_stats=join(demux_dir, "{sample}.read_stats.tsv"),
        # every mapped read, tagged fs (filter status), ic (intended call) and rc (read
        # category) as counted in the tables above; definitions in the header's @CO lines
        tagged_bam=optional_temp(join(demux_dir, "{sample}.tagged.bam"), keep_tagged_bam),
        tagged_bai=optional_temp(join(demux_dir, "{sample}.tagged.bam.bai"), keep_tagged_bam),
    params:
        # both scripts take prefixes, not files
        reference=lambda w: reference_prefix(w.sample),
        prefix=join(demux_dir, "{sample}"),
        min_baseq=config.get("min_baseq", 20),
        min_baseq_unintended=config.get("min_baseq_unintended", 40),
        min_alt_reads=min_alt_reads,
        min_alt_af=min_alt_af,
        max_alleles=config.get("max_alleles", 20),
    threads: 16
    resources:
        mem_mb=16000,
        runtime=120,
    conda:
        join(env_dir, "python.yaml")
    shell:
        """
        python3 {input.script} \
            -b {input.bam} \
            -r {params.reference} \
            -o {params.prefix} \
            --bam_out {output.tagged_bam} \
            --min_baseq {params.min_baseq} \
            --min_baseq_unintended {params.min_baseq_unintended} \
            --min_alt_reads {params.min_alt_reads} \
            --min_alt_af {params.min_alt_af} \
            --max_alleles {params.max_alleles} \
            --threads {threads}
        """


rule run_summary:
    """One row per sample, plus plain-language QC warnings."""
    input:
        sample_sheet=config["sample_sheet"],
        intended=expand(rules.demux_bam.output.intended, sample=SAMPLES),
        unintended=expand(rules.demux_bam.output.unintended, sample=SAMPLES),
        read_stats=expand(rules.demux_bam.output.read_stats, sample=SAMPLES),
        bowtie2_logs=expand(join(mapping_dir, "{sample}.bowtie2.log"), sample=SAMPLES),
        script=join(script_dir, "make_run_summary.py"),
    output:
        summary=join(output_dir, f"results_summary{demux_suffix}.tsv"),
        flags=join(output_dir, f"qc_flags{demux_suffix}.tsv"),
    params:
        samples=",".join(SAMPLES),
        min_assigned_reads=config.get("report_min_assigned_reads", 20),
    conda:
        join(env_dir, "python.yaml")
    shell:
        """
        python3 {input.script} --sample-sheet {input.sample_sheet} --samples {params.samples} \
            --demux-dir {demux_dir} --mapping-dir {mapping_dir} \
            --min-assigned-reads {params.min_assigned_reads} --summary {output.summary} --flags {output.flags}
        """


rule run_info:
    """Record what produced the results: versions, date and every setting."""
    input:
        sample_sheet=config["sample_sheet"],
        intended=expand(rules.demux_bam.output.intended, sample=SAMPLES),
    output:
        join(output_dir, "run_info.txt"),
    run:
        try:
            import snakemake as _sm
            sm_version = getattr(_sm, "__version__", "unknown")
        except ImportError:
            sm_version = "unknown"
        version_file = join(workflow.basedir, "VERSION")
        pipeline_version = open(version_file).read().strip() if os.path.exists(version_file) else "unknown"
        with open(output[0], "w") as fh:
            fh.write(f"pipeline version: {pipeline_version}\n")
            fh.write(f"snakemake version: {sm_version}\n")
            fh.write(f"date: {datetime.now().isoformat(timespec='seconds')}\n")
            fh.write(f"pipeline folder: {workflow.basedir}\n")
            fh.write(f"samples ({len(SAMPLES)}): {', '.join(SAMPLES)}\n")
            fh.write("tools (conda environments): " + ", ".join(
                f"{n}.yaml" for n in ("mapping", "python", "report")) + " in the pipeline's envs/ folder\n")
            fh.write("settings:\n" + json.dumps(config, indent=2, default=str) + "\n")


rule output_readme:
    input:
        join(docs_dir, "OUTPUT_README.txt"),
    output:
        join(output_dir, "README_results.txt"),
    shell:
        "cp {input} {output}"


rule report:
    input:
        sample_sheet=config["sample_sheet"],
        intended=expand(rules.demux_bam.output.intended, sample=SAMPLES),
        unintended=expand(rules.demux_bam.output.unintended, sample=SAMPLES),
        read_stats=expand(rules.demux_bam.output.read_stats, sample=SAMPLES),
        bowtie2_logs=expand(join(mapping_dir, "{sample}.bowtie2.log"), sample=SAMPLES),
        oligos=expand(join(reference_dir, "{library}.oligos.tsv"), library=table_by_library),
        qc_flags=rules.run_summary.output.flags,
        # input, not params: tracked by mtime, so editing the report re-renders it
        script=join(script_dir, "demux_bam_report.Rmd"),
    output:
        html=join(report_dir, report_name + ".html"),
    params:
        samples=",".join(SAMPLES),
        demux_subdir=basename(demux_dir),
        min_assigned_reads=config.get("report_min_assigned_reads", 20),
        min_alt_af=report_min_alt_af,
        # knitr writes its intermediates beside the Rmd unless told otherwise; keep them
        # out of the repo (and away from another run rendering at the same time)
        tmp=join(report_dir, report_name + "_tmp"),
    resources:
        mem_mb=16000,
        runtime=60,
    conda:
        join(env_dir, "report.yaml")
    shell:
        """
        # ~/.Renviron can set R_LIBS_USER to a personal library built for another R,
        # which then shadows the env's packages (and fails to load); read none.
        export R_ENVIRON_USER=/dev/null
        # Likewise a different Rscript earlier on PATH (a personal install, a module) must not
        # win over the environment's own R and pandoc.
        if [ -n "${{CONDA_PREFIX:-}}" ]; then export PATH="$CONDA_PREFIX/bin:$PATH"; fi
        mkdir -p {params.tmp}
        Rscript -e "rmarkdown::render('{input.script}',
            output_file = '{output.html}',
            intermediates_dir = '{params.tmp}', knit_root_dir = '{params.tmp}',
            params = list(sample_sheet = '{input.sample_sheet}', output_dir = '{output_dir}',
                          demux_subdir = '{params.demux_subdir}',
                          samples = '{params.samples}',
                          min_assigned_reads = {params.min_assigned_reads},
                          min_alt_af = {params.min_alt_af},
                          qc_flags = '{input.qc_flags}'),
            envir = new.env())"
        rm -rf {params.tmp}
        """
