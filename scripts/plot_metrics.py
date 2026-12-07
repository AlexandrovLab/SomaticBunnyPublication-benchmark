#!/usr/bin/env python3
"""Figures 2 and 3 of the benchmark, from the runs' Nextflow trace records.

usage:
  plot_metrics.py --run SomaticBunny_WGS30x=runs/somaticbunny/wgs_30x --run Sarek_WGS30x=runs/sarek/wgs_30x \\
                  [--run ...] [--samples TCGA-BA-6871,TCGA-CN-5359,...] [--samples WES=downsampling/samples_wes.txt] \\
                  [--outdir figures] [--table tables/per_sample_process_metrics.tsv] \\
                  [--datasets WES,WGS30x,WGS60x,WGS90x] [--fig3-datasets WES,WGS30x,WGS60x,WGS90x] \\
                  [--coverage WGS90x=40x/90x] [--error sd|sem] \\
                  [--formats png,pdf]

Run labels are <SomaticBunny|Sarek>_<dataset>, as in the README. Each --run is a run's records
directory: the trace gives each task's time, CPU and memory; the HTML report (report*.html, saved by
collect_provenance.sh) gives each task's command.

Samples: --samples gives the patient names, as a comma list or a file with one name per line
(# comments allowed); --samples DATASET=... sets them for one dataset only. Defaults:
downsampling/samples.txt for the WGS datasets, downsampling/samples_wes.txt for WES.

How the numbers are made
  1. Every task is assigned to a process group by its process name (GROUPS below; an unknown name
     stops the script) and to a patient by finding the patient names in the task's command (from
     the report) and its Nextflow tag (Sarek tags its tasks). For BWA_MEM, MKDUP, RECAL and
     CRAM_PROCESSING the command must also name the sample as <patient>..._normal or
     <patient>..._tumor (e.g. TCGA-BA-6871_A_tumor_recal.bam); a task naming neither, or both,
     stops the script. Tasks naming no patient (interval preparation, MULTIQC, ...) are split
     equally among all patients; tasks naming several (combined reports, the CNVkit reference) are
     split equally among those.
  2. Per patient, per group (and per normal/tumor sample for BWA_MEM, MKDUP, RECAL and
     CRAM_PROCESSING): realtime and CPU time are summed over the patient's tasks; memory is the
     largest peak RSS of any one of those tasks. Only completed tasks count for time; CPU time is
     realtime x %cpu, as in benchmark_metrics.py.
  3. Bars are the mean over the run's patients (five per dataset); error bars are the standard
     deviation over patients (--error sem for the standard error).

Groups
  BWA_MEM, MKDUP, RECAL (BQSR), CRAM_PROCESSING (Sarek only): per normal and per tumor sample.
  QC: everything else outside variant calling and SV/CNV analysis (FASTQC, BAM checks, coverage,
      contamination checks, interval and report steps, ...), per tumor/normal pair.
  MUTECT2, STRELKA, MuSE, SAGE (SomaticBunny), FREEBAYES (Sarek), POST (the consensus step and,
      for SomaticBunny, its VAF/AlleleCounter step): per tumor/normal pair.
  SV/CNV analysis (CNVkit, Manta, ASCAT, Delly) is left out of both figures.

Figures (PNG and PDF):
  fig2_somaticbunny_resources  SomaticBunny only, as the original Fig. 2, with WES next to WGS 30x, 60x
                               and 90x (--datasets). A: BWA_MEM, MKDUP, RECAL
                               (one bar per normal coverage, one per tumor coverage) and QC (one bar
                               per dataset); B: MUTECT2, STRELKA, MuSE, SAGE and POST. Rows:
                               realtime (min), CPU hours (hr), memory (GB).
  fig3_somaticbunny_vs_sarek   As the original Fig. 3, with WES next to WGS 30x, 60x and 90x
                               (--fig3-datasets). A: mean CPU time per patient (alignment groups +
                               variant-calling groups); B: alignment groups stacked; C: variant-calling
                               groups stacked. For each dataset, A = B + C.
Requires matplotlib.
"""
import argparse
import csv
import glob
import math
import os
import re
import sys
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.transforms import blended_transform_factory  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from benchmark_metrics import duration_s, find_records, mem_b, pct, short_name  # noqa: E402

# ------------------------------------------------------------------ process groups
EXCLUDED = "SV/CNV"
SAMPLE_GROUPS = ["BWA_MEM", "MKDUP", "RECAL", "CRAM_PROCESSING"]          # per normal / tumor sample
GROUPS = {
    "SomaticBunny": [
        ("BWA_MEM", r"BWA_MEM"),
        ("MKDUP", r"MKDUP"),
        ("RECAL", r"RECALIBRATE_.*"),
        ("MUTECT2", r"MUTECT2_CALLING|GETpileUP|GETpileUP_Merge|LearnReadOrientationModel|MergeMutectStats|"
                    r"MergeVcfs|CalculateContamination|FilterMutectCalls|SAVE_CSV_Mutect2"),
        ("STRELKA", r"STRELKA|SAVE_CSV_STRELKA"),
        ("MuSE", r"MuSE|SAVE_CSV_MuSE"),
        ("SAGE", r"SAGE|SAVE_CSV_SAGE"),
        ("POST", r"POST_SCENARIOS|POST_SCENARIOS_NONHUMAN|POST_scenario\d|ALLELECOUNTER"),
        (EXCLUDED, r"MANTA|MANTA_.*|CNVkit|CNVkit_buildcnn|ASCAT|ASCAT_.*|Delly_.*|Create_sample_tsv"),
        ("QC", r"FASTQC|CHECK_BAM_.*|COMBINE_REPORTS_.*|CLEANUP_.*|RENAME_BAM_HEADER|MOSDEPTH|CONPAIR|"
               r"SAVE_CSV_FASTQC|SAVE_CSV_BWA_MEM|SAVE_CSV_MKDUP|SAVE_CSV_RECAL|SAVE_CSV_MOSDEPTH|SAVE_CSV_CONPAIR|"
               r"GENERATE_INTERVALS|BQSR_INTERVALS|MULTIQC"),
    ],
    "Sarek": [
        ("BWA_MEM", r"BWAMEM1_MEM|BWAMEM2_MEM"),
        ("MKDUP", r"GATK4_MARKDUPLICATES|GATK4SPARK_MARKDUPLICATES"),
        ("RECAL", r"GATK4_BASERECALIBRATOR|GATK4SPARK_BASERECALIBRATOR|GATK4_GATHERBQSRREPORTS|"
                  r"GATK4_APPLYBQSR|GATK4SPARK_APPLYBQSR"),
        ("CRAM_PROCESSING", r"MERGE_CRAM|INDEX_CRAM|CRAM_TO_BAM|SAMTOOLS_CONVERT|SAMTOOLS_INDEX"),
        ("MUTECT2", r"MUTECT2_PAIRED|MERGE_MUTECT2|GETPILEUPSUMMARIES_.*|GATHERPILEUPSUMMARIES_.*|"
                    r"LEARNREADORIENTATIONMODEL|MERGEMUTECTSTATS|CALCULATECONTAMINATION|FILTERMUTECTCALLS"),
        ("STRELKA", r"STRELKA_SOMATIC|MERGE_STRELKA_.*"),
        ("MuSE", r"MUSE_CALL|MUSE_SUMP|TABIX_MUSE"),
        ("FREEBAYES", r"FREEBAYES|MERGE_FREEBAYES|BCFTOOLS_SORT|VCFLIB_VCFFILTER|TABIX_VC_FREEBAYES_FILT"),
        ("POST", r"BCFTOOLS_ISEC|CONSENSUS_FROM_SITES|BCFTOOLS_CONCAT|ADD_INFO_TO_VCF|TABIX_EXT_VCF|"
                 r"VCFS_NORM|VCFS_NORM_SORT"),
        (EXCLUDED, r"MANTA_.*|CNVKIT_.*|ASCAT|ASCAT_.*|CONTROLFREEC_.*|TIDDIT_.*"),
        ("QC", r"FASTQC|FASTP|MOSDEPTH|SAMTOOLS_STATS|BCFTOOLS_STATS|VCFTOOLS_.*|MULTIQC|CREATE_INTERVALS_BED|"
               r"BUILD_INTERVALS|TABIX_BGZIPTABIX_INTERVAL_.*|CUSTOM_DUMPSOFTWAREVERSIONS|PREPARE_.*|UNZIP.*|UNTAR.*|"
               r"SAMPLESHEET_.*|GATK4_INTERVALLISTTOBED"),
    ],
}
GROUPS = {p: [(g, re.compile(rf"^({rx})$")) for g, rx in v] for p, v in GROUPS.items()}

# ------------------------------------------------------------------ datasets and styling
DEFAULT_COVERAGE = {"WGS30x": ("30x", "30x"), "WGS60x": ("30x", "60x"), "WGS90x": ("40x", "90x"),  # normal, tumor
                    "WES": ("WES", "WES")}
PIPELINES = {"somaticbunny": "SomaticBunny", "sarek": "Sarek"}
PIPELINE_LABEL = {"SomaticBunny": "SomaticBunny", "Sarek": "SAREK"}
# original Fig. 2 colors (colorblind palette), fixed per coverage so adding WES does not change the WGS colors
NORMAL_COLORS = {"30x": "#0173B2", "40x": "#56B4E9", "WES": "#029E73"}
TUMOR_COLORS = {"30x": "#D55E00", "60x": "#CC78BC", "90x": "#CA9161", "WES": "#DE8F05"}
PAIR_COLORS = {"WGS30x": "#FBAFE4", "WGS60x": "#949494", "WGS90x": "#ECE133", "WES": "#76B7B2"}
EXTRA_COLORS = ["#8C564B", "#BCBD22", "#17BECF", "#7F7F7F"]          # for any other coverage / dataset
FIG2_A = ["BWA_MEM", "MKDUP", "RECAL"]
FIG2_B = ["MUTECT2", "STRELKA", "MuSE", "SAGE", "POST"]
# original Fig. 3 stacks and colors
FIG3_B = [("BWA_MEM", "normal", "#1f77b4"), ("BWA_MEM", "tumor", "#aec7e8"), ("MKDUP", "normal", "#98df8a"),
          ("MKDUP", "tumor", "#d62728"), ("RECAL", "normal", "#c49c94"), ("RECAL", "tumor", "#e377c2"),
          ("CRAM_PROCESSING", "normal", "#ff7f0e"), ("CRAM_PROCESSING", "tumor", "#ffbb78"),
          ("QC", "consensus", "#8c564b")]
FIG3_C = [("FREEBAYES", "consensus", "#2ca02c"), ("MUTECT2", "consensus", "#ff9896"), ("MuSE", "consensus", "#9467bd"),
          ("SAGE", "consensus", "#f7b6d2"), ("STRELKA", "consensus", "#7f7f7f"), ("POST", "consensus", "#c5b0d5")]



# ------------------------------------------------------------------ reading the runs
def parse_label(label):
    pipe, _, ds = label.partition("_")
    pipe = PIPELINES.get(pipe.lower())
    if not pipe or not ds:
        sys.exit(f"run label '{label}' is not <SomaticBunny|Sarek>_<dataset> (e.g. SomaticBunny_WGS30x)")
    ds = re.sub(r"[^0-9A-Za-z]", "", ds)
    ds = re.sub(r"^wgs", "WGS", re.sub(r"^wes$", "WES", ds, flags=re.I), flags=re.I)
    return pipe, ds


def tag_of(name):
    m = re.search(r"\(([^()]*)\)\s*$", name or "")
    return m.group(1).strip() if m else ""


def report_commands(run_dir):
    """task_id -> the task's record text in the HTML report (command, work dir, ...), or {} without a report.

    Only searched for sample names, so the report's JSON need not be parsed (Nextflow does not escape
    its free-text fields reliably, see benchmark_metrics.load_report)."""
    if os.path.isfile(run_dir):
        run_dir = os.path.dirname(run_dir) or "."
    reports = sorted(glob.glob(os.path.join(run_dir, "*report*.html")))
    if not reports:
        return {}, None
    html = open(reports[0], encoding="utf-8", errors="replace").read()
    i = html.find("window.data")
    text = html[i:] if i >= 0 else ""
    starts = [m.start() for m in re.finditer(r'\{"task_id":"', text)]
    out = {}
    for k, st in enumerate(starts):
        end = starts[k + 1] if k + 1 < len(starts) else len(text)
        rec = text[st:end]
        tid = re.match(r'\{"task_id":"([^"]*)"', rec).group(1)
        out[tid] = rec
    return out, reports[0]


def read_samples(spec, base):
    """Comma list or file of patient names."""
    path = spec if os.path.isabs(spec) else os.path.join(base, spec)
    if os.path.isfile(spec) or os.path.isfile(path):
        src = spec if os.path.isfile(spec) else path
        names = [l.split("#")[0].strip() for l in open(src)]
    else:
        names = [n.strip() for n in spec.split(",")]
    names = [n for n in names if n]
    if not names:
        sys.exit(f"--samples {spec}: no sample names")
    return names


def group_of(pipe, proc):
    for g, rx in GROUPS[pipe]:
        if rx.match(proc):
            return g
    return None


def load_run(label, path, samples):
    """Per-patient sums for one run: {(group, status): {patient: [realtime_min, cpu_h, peak_gb]}}."""
    pipe, ds = parse_label(label)
    rows, src, _ = find_records(path)
    cached = [r for r in rows if r.get("status") == "CACHED"]
    if cached:
        sys.exit(f"{label}: {src} contains CACHED tasks (a resumed run); benchmark runs are made from scratch")
    commands, report = report_commands(path)
    name_rx = {p: re.compile(r"(?<![A-Za-z0-9])" + re.escape(p) + r"(?![0-9])") for p in samples}
    status_rx = {p: re.compile(r"(?<![A-Za-z0-9])" + re.escape(p) + r"""[^\s"'\\/,|;]*?_(normal|tumor)(?![A-Za-z0-9])""")
                 for p in samples}

    tasks, unknown, seen = [], set(), set()
    for r in rows:
        name = r.get("name") or r.get("process") or ""
        proc = short_name(name)
        g = group_of(pipe, proc)
        if g is None:
            unknown.add(proc)
            continue
        if g == EXCLUDED:
            continue
        text = tag_of(name) + " " + r.get("tag", "") + " " + commands.get(str(r.get("task_id", "")).strip(), "")
        found = [p for p in samples if name_rx[p].search(text)]
        seen.update(found)
        status = None
        if g in SAMPLE_GROUPS:
            st = {m.group(1) for p in found for m in status_rx[p].finditer(text)}
            if len(found) != 1 or len(st) != 1:
                why = ("none of the --samples names" if not found else f"several patients ({', '.join(found)})"
                       if len(found) > 1 else "neither <patient>..._normal nor <patient>..._tumor" if not st
                       else "both <patient>..._normal and <patient>..._tumor")
                hint = "" if report else f" (no HTML report in {path}: SomaticBunny tasks are matched by their command)"
                sys.exit(f"{label}: cannot tell the sample of {name} (task {r.get('task_id')}): its command contains {why}{hint}")
            status = st.pop()
        done = r.get("status") == "COMPLETED"
        rt = duration_s(r.get("realtime", "-")) / 60.0 if done else 0.0
        cpu = rt / 60.0 * pct(r.get("%cpu", "-")) / 100.0 if done else 0.0
        tasks.append((g, status, found, rt, cpu, mem_b(r.get("peak_rss", "-")) / 1024 ** 3))
    if unknown:
        sys.exit(f"{label}: process name(s) not assigned to a group, add them to GROUPS: {sorted(unknown)}")
    missing = [p for p in samples if p not in seen]
    if missing:
        sys.exit(f"{label}: sample(s) {', '.join(missing)} appear in no task of {src}"
                 + ("" if report else " (and there is no HTML report)") + "; check --samples")

    acc = defaultdict(lambda: defaultdict(lambda: [0.0, 0.0, 0.0]))
    n_shared = 0
    for g, status, found, rt, cpu, mem in tasks:
        key = (g, status) if g in SAMPLE_GROUPS else (g, "consensus")
        owners = found if found else samples        # no patient named: shared by all; several: shared by those
        if len(owners) != 1:
            n_shared += 1
        for p in owners:
            a = acc[key][p]
            a[0] += rt / len(owners); a[1] += cpu / len(owners); a[2] = max(a[2], mem)
    for key in acc:                                  # a patient with no task in a group counts as 0
        for p in samples:
            acc[key].setdefault(p, [0.0, 0.0, 0.0])
    print(f"# {label}: {len(tasks)} tasks from {src}" + (f" + commands from {report}" if report else "") +
          f"; {n_shared} shared tasks split among patients; patients: {', '.join(samples)}", file=sys.stderr)
    return pipe, ds, samples, acc


def stats(values, error):
    n = len(values)
    if n == 0:
        return 0.0, 0.0
    mean = sum(values) / n
    sd = math.sqrt(sum((v - mean) ** 2 for v in values) / (n - 1)) if n > 1 else 0.0
    return mean, (sd / math.sqrt(n) if error == "sem" else sd)


# ------------------------------------------------------------------ figures
def save(fig, outdir, name, formats):
    for fmt in formats:
        out = os.path.join(outdir, f"{name}.{fmt}")
        fig.savefig(out, dpi=300, bbox_inches="tight")
        print(out)
    plt.close(fig)


def group_axis(ax, centers, names, positions, labels):
    """Group names under the axis, then the rotated per-bar labels, as in the original Fig. 2."""
    ax.set_xticks(positions)
    ax.set_xticklabels(labels, rotation=45, ha="right", rotation_mode="anchor", fontsize=10)
    ax.tick_params(axis="x", pad=16)
    trans = blended_transform_factory(ax.transData, ax.transAxes)
    for c, n in zip(centers, names):
        ax.text(c, -0.015, n, transform=trans, ha="center", va="top", fontsize=11)


def fig2(runs, datasets, coverage, outdir, formats, error):
    sb = {ds: runs[("SomaticBunny", ds)] for ds in datasets if ("SomaticBunny", ds) in runs}
    if not sb:
        print("# no SomaticBunny runs for the chosen datasets: Fig. 2 skipped", file=sys.stderr)
        return
    dss = list(sb)
    # normal bars: one per normal coverage; a coverage used by several datasets is averaged per patient
    normals = []
    for ds in dss:
        if coverage[ds][0] not in normals:
            normals.append(coverage[ds][0])
    def color(table, key, i):
        return table.get(key, EXTRA_COLORS[i % len(EXTRA_COLORS)])

    sample_bars = [("normal", cov, [d for d in dss if coverage[d][0] == cov], color(NORMAL_COLORS, cov, i))
                   for i, cov in enumerate(normals)]
    sample_bars += [("tumor", coverage[d][1], [d], color(TUMOR_COLORS, coverage[d][1], i)) for i, d in enumerate(dss)]
    pair_bars = [("WES" if d == "WES" else f"{coverage[d][0]} normal | {coverage[d][1]} tumor", d,
                  color(PAIR_COLORS, d, i)) for i, d in enumerate(dss)]

    def sample_values(group, status, dslist, idx):
        per_patient = defaultdict(list)
        for d in dslist:
            for p, v in sb[d][1].get((group, status), {}).items():
                per_patient[p].append(v[idx])
        return [sum(v) / len(v) for v in per_patient.values()]

    def pair_values(group, d, idx):
        return [v[idx] for v in sb[d][1].get((group, "consensus"), {}).values()]

    metrics = [(0, "Realtime (min)"), (1, "CPU hours (hr)"), (2, "Memory (GB)")]
    width_s = min(0.17, 0.85 / len(sample_bars))      # per-sample bars (BWA_MEM, MKDUP, RECAL)
    width = min(0.17, 0.85 / len(pair_bars))          # per-pair bars (QC and panel B)
    wide = len(sample_bars) > 5 or len(pair_bars) > 3
    fig, axes = plt.subplots(3, 2, figsize=(17 if wide else 14, 9.5), gridspec_kw={"width_ratios": [1.15, 1.25]})
    for row, (idx, ylabel) in enumerate(metrics):
        # A: per-sample groups + QC
        ax = axes[row][0]
        positions, labels, centers = [], [], []
        x = 0.0
        for group in FIG2_A:
            n = len(sample_bars)
            xs = [x + (i - (n - 1) / 2) * width_s for i in range(n)]
            for xb, (status, cov, dsl, col) in zip(xs, sample_bars):
                m, e = stats(sample_values(group, status, dsl, idx), error)
                ax.bar(xb, m, width_s, color=col, yerr=e, capsize=3, error_kw={"elinewidth": 1})
                positions.append(xb); labels.append(f"{cov} {status}")
            centers.append(x); x += 1.0
        n = len(pair_bars)
        xs = [x + (i - (n - 1) / 2) * width for i in range(n)]
        for xb, (lab, d, col) in zip(xs, pair_bars):
            m, e = stats(pair_values("QC", d, idx), error)
            ax.bar(xb, m, width, color=col, yerr=e, capsize=3, error_kw={"elinewidth": 1})
            positions.append(xb); labels.append(lab)
        centers.append(x)
        ax.set_ylabel(ylabel)
        ax.set_ylim(bottom=0)
        if row == 2:
            group_axis(ax, centers, FIG2_A + ["QC"], positions, labels)
        else:
            ax.set_xticks(positions); ax.set_xticklabels([])
        # B: variant calling
        ax = axes[row][1]
        positions, labels, centers = [], [], []
        for j, group in enumerate(FIG2_B):
            xs = [j + (i - (n - 1) / 2) * width for i in range(n)]
            for xb, (lab, d, col) in zip(xs, pair_bars):
                m, e = stats(pair_values(group, d, idx), error)
                ax.bar(xb, m, width, color=col, yerr=e, capsize=3, error_kw={"elinewidth": 1})
                positions.append(xb); labels.append(lab)
            centers.append(j)
        ax.set_ylabel(ylabel)
        ax.set_ylim(bottom=0)
        if row == 2:
            group_axis(ax, centers, FIG2_B, positions, labels)
        else:
            ax.set_xticks(positions); ax.set_xticklabels([])
    for ax, letter in ((axes[0][0], "A"), (axes[0][1], "B")):
        ax.text(-0.15, 1.02, letter, transform=ax.transAxes, fontsize=22, fontweight="bold")
    fig.tight_layout()
    save(fig, outdir, "fig2_somaticbunny_resources", formats)


def mean_cpu(run, group, status):
    vals = [v[1] for v in run[1].get((group, status), {}).values()]
    return sum(vals) / len(vals) if vals else 0.0


def fig3(runs, datasets, coverage, outdir, formats):
    pipes = [p for p in ("SomaticBunny", "Sarek") if any((p, d) in runs for d in datasets)]
    if not pipes:
        return
    bars, x = [], 0.0
    for d in datasets:
        present = [p for p in pipes if (p, d) in runs]
        for p in present:
            bars.append((x, p, d)); x += 1
        if present:
            x += 1.2
    def label_a(p, d):        # "30X coverage" / "WES"
        return f"{PIPELINE_LABEL[p]}\n" + ("WES" if d == "WES" else f"{re.sub(r'x$', 'X', coverage[d][1])} coverage")

    def label_b(p, d):        # "30X Coverage" / "WES"
        return f"{PIPELINE_LABEL[p]}\n" + ("WES" if d == "WES" else f"{re.sub(r'x$', 'X', coverage[d][1])} Coverage")

    def label_c(p, d):        # "30x normal | 30x tumor" / "WES"
        return f"{PIPELINE_LABEL[p]}\n" + ("WES" if d == "WES" else f"{coverage[d][0]} normal | {coverage[d][1]} tumor")

    fig = plt.figure(figsize=(max(16, 2.25 * len(bars)), 7.5))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.15, 1.35], hspace=0.75, wspace=0.18)
    ax_a, ax_b, ax_c = fig.add_subplot(gs[:, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, 1])

    for xb, p, d in bars:
        run = runs[(p, d)]
        total = sum(mean_cpu(run, g, s) for g, s, _ in FIG3_B + FIG3_C)
        ax_a.bar(xb, total, 0.8, color="skyblue")
    ax_a.set_xticks([b[0] for b in bars])
    ax_a.set_xticklabels([label_a(p, d) for _, p, d in bars], rotation=45, ha="right", rotation_mode="anchor",
                         fontsize=9 if len(bars) > 6 else 10)
    ax_a.set_ylabel("Mean CPU Time (hours)")

    for ax, stack, labeller in ((ax_b, FIG3_B, label_b), (ax_c, FIG3_C, label_c)):
        for xb, p, d in bars:
            bottom = 0.0
            for g, s, color in stack:
                v = mean_cpu(runs[(p, d)], g, s)
                if v:
                    ax.bar(xb, v, 0.8, bottom=bottom, color=color)
                    bottom += v
        ax.set_xticks([b[0] for b in bars])
        ax.set_xticklabels([labeller(p, d) for _, p, d in bars], rotation=45, ha="right", fontsize=8)
        ax.set_ylabel("Mean CPU Time (hours)", fontsize=9)
        ax.tick_params(axis="y", labelsize=8)
        handles = [plt.Rectangle((0, 0), 1, 1, color=c) for _, _, c in stack]
        ax.legend(handles, [f"{g} | {s}" for g, s, _ in stack], fontsize=8, loc="upper left",
                  bbox_to_anchor=(1.02, 1.0), frameon=True)
    for ax, letter in ((ax_a, "A"), (ax_b, "B"), (ax_c, "C")):
        ax.text(-0.12 if ax is ax_a else -0.1, 1.02, letter, transform=ax.transAxes, fontsize=16, fontweight="bold")
        ax.set_ylim(bottom=0)
    save(fig, outdir, "fig3_somaticbunny_vs_sarek", formats)


def write_table(runs, path):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w") as fh:
        fh.write("pipeline\tdataset\tgroup\tsample\tpatient\trealtime_min\tcpu_h\tpeak_mem_gb\n")
        for (p, d), (_, acc) in sorted(runs.items()):
            for (g, s), per in sorted(acc.items()):
                for patient, (rt, cpu, mem) in sorted(per.items()):
                    fh.write(f"{p}\t{d}\t{g}\t{s}\t{patient}\t{rt:.2f}\t{cpu:.3f}\t{mem:.2f}\n")
    print(path)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", action="append", required=True, metavar="LABEL=PATH")
    ap.add_argument("--samples", action="append", default=[], metavar="[DATASET=]NAMES_OR_FILE",
                    help="patient names, comma-separated or a file with one per line; DATASET= limits it to one dataset "
                         "(default: downsampling/samples.txt for WGS, downsampling/samples_wes.txt for WES)")
    ap.add_argument("--outdir", default="figures")
    ap.add_argument("--table", default="tables/per_sample_process_metrics.tsv",
                    help="per-patient values behind the figures (default %(default)s; '' to skip)")
    ap.add_argument("--datasets", default="WES,WGS30x,WGS60x,WGS90x",
                    help="datasets in Fig. 2, in order (default %(default)s); a dataset without runs is left out")
    ap.add_argument("--fig3-datasets", default="WES,WGS30x,WGS60x,WGS90x",
                    help="datasets in Fig. 3, in order (default %(default)s); a dataset without runs is left out")
    ap.add_argument("--coverage", action="append", default=[], metavar="DATASET=NORMAL/TUMOR",
                    help="normal/tumor coverage labels, e.g. WGS90x=40x/90x (defaults: WGS30x 30x/30x, WGS60x 30x/60x, WGS90x 40x/90x)")
    ap.add_argument("--error", choices=["sd", "sem"], default="sd", help="error bars in Fig. 2 (default sd)")
    ap.add_argument("--formats", default="png,pdf")
    args = ap.parse_args()

    coverage = dict(DEFAULT_COVERAGE)
    for spec in args.coverage:
        d, _, nt = spec.partition("=")
        n, _, t = nt.partition("/")
        if not (d and n and t):
            sys.exit(f"--coverage needs DATASET=NORMAL/TUMOR, got {spec}")
        coverage[parse_label("Sarek_" + d)[1]] = (n, t)
    datasets = [parse_label("Sarek_" + d.strip())[1] for d in args.datasets.split(",") if d.strip()]
    fig3_datasets = [parse_label("Sarek_" + d.strip())[1] for d in args.fig3_datasets.split(",") if d.strip()]
    for d in datasets + fig3_datasets:
        if d not in coverage:
            sys.exit(f"no coverage labels for dataset {d}; give --coverage {d}=NORMAL/TUMOR")

    repo = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    sample_default = {"WGS": "downsampling/samples.txt", "WES": "downsampling/samples_wes.txt"}
    sample_all, sample_ds = None, {}
    for spec in args.samples:
        head, sep, rest = spec.partition("=")
        if sep and re.fullmatch(r"[A-Za-z0-9]+", head):
            sample_ds[parse_label("Sarek_" + head)[1]] = rest
        else:
            sample_all = spec

    runs = {}
    for spec in args.run:
        label, _, path = spec.partition("=")
        if not path:
            sys.exit(f"--run needs LABEL=PATH, got {spec}")
        ds = parse_label(label)[1]
        sspec = sample_ds.get(ds) or sample_all or sample_default.get("WES" if ds == "WES" else "WGS")
        samples = read_samples(sspec, repo)
        pipe, ds, patients, acc = load_run(label, path, samples)
        runs[(pipe, ds)] = (patients, acc)

    os.makedirs(args.outdir, exist_ok=True)
    formats = [f.strip() for f in args.formats.split(",") if f.strip()]
    if args.table:
        write_table(runs, args.table)
    fig2(runs, datasets, coverage, args.outdir, formats, args.error)
    fig3(runs, fig3_datasets, coverage, args.outdir, formats)


if __name__ == "__main__":
    main()
