#!/usr/bin/env python3
"""
make_figure4.py -- SomaticBunny Figure 4 (consensus scenarios S1-S6): one complete figure per sample.

  A  scenario schematic                                   (same in every figure)
  B  number of mutations per scenario, all samples        (same in every figure)
  C  tumour VAF distribution per scenario, all samples    (same in every figure)
  D  COSMIC v3.6 SBS signatures assigned per scenario     (the figure's sample)
  E  non-silent mutations in OSCC driver genes (VEP)      (the figure's sample)
  F  SBS96 profile of all SNVs per scenario               (the figure's sample)
  Panels C and F carry the name of the figure's sample; C itself is drawn from all samples.

  Extended data, two more figures per sample: the SBS96 profile of the low-VAF SNVs per scenario, and the SBS96
  profile of the SNVs dropped at each step S1 -> S2, S2 -> S3, ... S5 -> S6.

SCENARIOS (the script reads the folders scenario_1 .. scenario_6 as they are numbered)
    1  original VCFs from each caller                 4  2+ consensus with at least one PASS
    2  2+ consensus                                   5  PASS-filtered VCFs followed by 2+ consensus
    3  PASS-filtered VCFs from each caller            6  scenario 5 + strand-bias, TLOD / SomaticEVS filtering

RUN
    python make_figure4.py                      # reads the folder POST next to this script
    python make_figure4.py --post-dir /path/to/SomaticBunny/RESULTS/POST

  One command does everything, from any shell in which `conda` works. The script changes conda environment
  by itself:
    1. it restarts itself in the SigProfiler environment (--sigprofiler-env, default "sptools"), which holds
       numpy, pandas, scipy, matplotlib, SigProfilerMatrixGenerator and SigProfilerAssignment;
    2. it runs vcf2maf + Ensembl VEP for panel E in the VEP environment (--vep-env, default "alleleCounter");
    3. it writes <environment>.yml for both environments into the folder it is run from, so that the
       environments used for the figure can be rebuilt elsewhere.
  Results are cached in <out-dir>/work: a second run only redraws. --force recomputes everything.

SETUP ON ANOTHER MACHINE
    conda env create -f sptools.yml
    conda env create -f alleleCounter.yml
  Not inside a conda environment, so installed separately and given in the SETTINGS block below or on the
  command line: vcf2maf (--vcf2maf), Ensembl VEP with its offline cache (--vep-path, --vep-data), the reference
  FASTA (--ref-fasta) and samtools (--samtools). `tabix` must be on the PATH of the VEP environment.
  The SigProfilerMatrixGenerator GRCh38 reference is downloaded on first use (about 3 GB).
  Next to this script: hnsc_driver_genes_GRCh38.json (coding exons of the panel E genes).

INPUT (SomaticBunny RESULTS/POST)
    <post>/<SAMPLE>/scenario_<N>/<SAMPLE>_final.vcf        N = 1..6
    <post>/VAF/<SAMPLE>_scenario_<N>_VAF.tsv               written by the pipeline for N = 4, 5, 6
  VAF for scenarios 1-3: the pipeline writes VAF tables for scenarios 4-6 only. Every scenario is a subset of
  scenario 1, so one extra table per sample, <post>/VAF/<SAMPLE>_scenario_1_VAF.tsv (compute_vaf_s1.sh), is
  enough: scenarios 2 and 3 are looked up in it. Without it, S1-S3 are drawn as "n/a" in panel C and in the
  extended-data figure.

OUTPUT (<out-dir>, default Fig4_output)
    Fig4_<SAMPLE>.pdf / .png                 one figure per sample
    Fig4_ExtData_lowVAF_<SAMPLE>.pdf / .png  extended data, one per sample: SBS96 of the low-VAF SNVs, S1-S6
    Fig4_ExtData_dropped_<SAMPLE>.pdf / .png extended data, one per sample: SBS96 of the SNVs dropped at each step
    Fig4_dropped_counts.tsv                  SNVs before, after, dropped and gained at each step
    Fig4_mutation_counts.tsv                 panels B and C
    Fig4_signature_activities.tsv            panel D
    Fig4_driver_mutations.tsv                panel E
    Fig4_driver_annotation_check.tsv         panel E: VEP next to the script's own codon-based annotation
    work/                                    cache, SBS96 matrices, SigProfiler output, VEP input and MAFs

METHODS IN SHORT
  B  SNVs + indels in each scenario's consensus VCF; bar = mean of the samples, error bar = SD, one dot per
     sample; log10 y axis (--linear-counts for the linear, cut axis).
  C  tumour VAF of all samples pooled; low-VAF = VAF < --low-vaf (default 0.1).
  D  SBS96 matrix of all SNVs (SigProfilerMatrixGenerator), fitted to COSMIC v3.6 with SigProfilerAssignment
     cosmic_fit; a signature is shown when it is assigned any mutations (--min-sig-frac to raise this).
     "Possible artefacts" are the signatures COSMIC lists as possible sequencing artefacts.
  E  only the variants in or next to the coding span of the panel E genes are sent to VEP (union of the six
     scenarios, one small VCF per sample). A mutation is drawn when vcf2maf's Variant_Classification is
     non-silent (missense, nonsense, nonstop, translation start site, splice site, frameshift, in-frame indel)
     and its Hugo_Symbol is a panel E gene. This is "non-silent mutation in a driver gene", not a call that
     the mutation is a driver. --annotation builtin uses the script's own annotation and needs no VEP.
  F  SBS96 counts of all SNVs (SigProfilerMatrixGenerator; the matrix fitted in panel D), drawn as they are.
  Extended data: the same for the low-VAF SNVs only (tumour VAF < --low-vaf).
  Extended data, dropped SNVs: for each step S(n) -> S(n+1), the SNVs of scenario n that are not in scenario n+1
     (same CHROM, POS, REF, ALT), counted in SBS96 by SigProfilerMatrixGenerator. The scenarios are not strictly
     nested: scenario 3 also has PASS calls of a single caller that scenario 2 lacks; these are the "gained"
     SNVs in Fig4_dropped_counts.tsv and are not drawn.
"""
import argparse
import csv
import json
import logging
import os
import re
import shlex
import shutil
import subprocess
import sys
from pathlib import Path

# ───────────────── SETTINGS: edit here, or override on the command line ─────────────────
POST_DIR = str(Path(__file__).resolve().parent / "POST")     # SomaticBunny RESULTS/POST (or a copy of it)
SIGPROFILER_ENV = "sptools"          # conda environment with the SigProfiler tools and the plotting packages
VEP_ENV = "alleleCounter"            # conda environment in which vcf2maf and VEP run
VCF2MAF = "/tscc/lustre/restricted/alexandrov-ddn/users/tiy002/vcf2maf/vcf2maf.pl"
VEP_PATH = "/tscc/projects/ps-lalexandrov/tiy002/ensembl-vep"
VEP_DATA = "/tscc/projects/ps-lalexandrov/tiy002/ensembl-vep"
REF_FASTA = "/tscc/lustre/restricted/alexandrov-ddn/users/tiy002/GRCh38.d1.vd1/GRCh38.d1.vd1.fa"
SAMTOOLS = "/tscc/nfs/home/tiy002/anaconda3/envs/samtools/bin/samtools"
# Genes drawn in panel E (top to bottom). Any gene present in the JSON file can be used with --genes.
DRIVER_GENES = ["EPHA2", "KMT2D", "HRAS", "CASP8", "PIK3CA", "NOTCH1", "CDKN2A", "FAT1", "TP53"]
LOW_VAF = 0.1                        # low-VAF = tumour VAF below this value


def build_parser():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--post-dir", default=POST_DIR, help="SomaticBunny RESULTS/POST folder")
    ap.add_argument("--out-dir", default="Fig4_output")
    ap.add_argument("--samples", nargs="+", help="samples to use (default: every sample folder in --post-dir)")
    ap.add_argument("--low-vaf", type=float, default=LOW_VAF, help="low-VAF = tumour VAF below this value")
    ap.add_argument("--dpi", type=int, default=900)
    ap.add_argument("--genome", default="GRCh38")
    ap.add_argument("--force", action="store_true", help="ignore the cache in <out-dir>/work")
    g = ap.add_argument_group("conda environments")
    g.add_argument("--sigprofiler-env", default=SIGPROFILER_ENV,
                   help="environment the script restarts itself in ('none' = stay in the current one)")
    g.add_argument("--vep-env", default=VEP_ENV,
                   help="environment in which vcf2maf/VEP are run ('none' = the current one)")
    g.add_argument("--no-env-yml", action="store_true",
                   help="do not write <environment>.yml files into the current folder")
    g = ap.add_argument_group("panels B and D")
    g.add_argument("--linear-counts", action="store_true",
                   help="panel B on a linear axis, cut between the tallest scenario and the rest (default: log10 "
                        "axis)")
    g.add_argument("--no-break", action="store_true",
                   help="with --linear-counts: one continuous linear axis instead of the cut one")
    g.add_argument("--min-sig-frac", type=float, default=0.0,
                   help="panel D: a signature is present when it explains more than this fraction of the SNVs "
                        "(default 0 = every signature assigned by SigProfilerAssignment)")
    g.add_argument("--ref-volume", help="folder holding (or to receive) the SigProfilerMatrixGenerator reference "
                                        "genome, instead of the copy inside the conda environment")
    g.add_argument("--threads", type=int, default=-1, help="CPUs for SigProfilerAssignment (default all)")
    g = ap.add_argument_group("panel E")
    g.add_argument("--genes", nargs="+", default=DRIVER_GENES, help="driver genes, top to bottom")
    g.add_argument("--gene-models", default=str(Path(__file__).resolve().parent / "hnsc_driver_genes_GRCh38.json"))
    g.add_argument("--annotation", choices=["vep", "builtin"], default="vep",
                   help="consequences from VEP through vcf2maf (default) or from the script's own annotation")
    g.add_argument("--no-run-vep", action="store_true",
                   help="do not run vcf2maf/VEP: write the candidate VCFs and run_vcf2maf.sh, and stop if a MAF "
                        "is missing")
    g.add_argument("--vcf2maf", default=VCF2MAF, help="vcf2maf.pl")
    g.add_argument("--vep-path", default=VEP_PATH, help="folder with the VEP script (vcf2maf --vep-path)")
    g.add_argument("--vep-data", default=VEP_DATA, help="VEP cache folder (vcf2maf --vep-data)")
    g.add_argument("--ref-fasta", default=REF_FASTA, help="reference FASTA for vcf2maf")
    g.add_argument("--samtools", default=SAMTOOLS, help="samtools for vcf2maf (--samtools-exec)")
    return ap


# ─────────────────────────── conda environments ───────────────────────────

def log(msg):
    print(f"[fig4] {msg}", file=sys.stderr, flush=True)


def conda_exe():
    return os.environ.get("CONDA_EXE") or shutil.which("conda")


def wants_env(env):
    return bool(env) and env.lower() != "none"


def inside(env):
    return os.environ.get("CONDA_DEFAULT_ENV") == env


def env_names():
    """Names of the conda environments on this machine, or None when they cannot be listed."""
    r = subprocess.run([conda_exe(), "env", "list", "--json"], capture_output=True, text=True)
    if r.returncode:
        return None
    paths = json.loads(r.stdout).get("envs", [])
    return {"base"} | {Path(p).name for p in paths}


def in_env(env, cmd, role):
    """The command that runs cmd (a list) inside the conda environment env; cmd itself when env is 'none' or is
    the environment we are already in. role names the option to change, for the error messages."""
    if not wants_env(env) or inside(env):
        return list(cmd)
    if not conda_exe():
        sys.exit(f"[fig4] conda was not found, so the environment '{env}' cannot be activated.\n"
                 f"       Start the script in a shell where conda works, or pass {role} none to use the current "
                 f"environment.")
    names = env_names()
    if names is not None and env not in names:
        sys.exit(f"[fig4] there is no conda environment called '{env}'.\n"
                 f"       Create it (conda env create -f {env}.yml) or name another one with {role}.")
    return [conda_exe(), "run", "--no-capture-output", "-n", env] + list(cmd)


def enter_sigprofiler_env():
    """Restart this script inside the SigProfiler environment, unless it is already running there."""
    args = build_parser().parse_args()                      # --help and wrong options are handled here
    env = args.sigprofiler_env
    if not wants_env(env) or inside(env) or os.environ.get("MAKE_FIGURE4_RESTARTED"):
        return
    cmd = in_env(env, ["python", os.path.abspath(__file__)] + sys.argv[1:], "--sigprofiler-env")
    log(f"restarting in the conda environment '{env}'")
    sys.exit(subprocess.run(cmd, env={**os.environ, "MAKE_FIGURE4_RESTARTED": "1"}).returncode)


if __name__ == "__main__":
    enter_sigprofiler_env()

try:
    import numpy as np
    import pandas as pd
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyBboxPatch, Rectangle, Patch
    from matplotlib.lines import Line2D
    from matplotlib.offsetbox import AnchoredOffsetbox, HPacker, TextArea
    from matplotlib.ticker import FuncFormatter, LogLocator, MaxNLocator, NullFormatter, ScalarFormatter
    from scipy.ndimage import gaussian_filter1d
except ImportError as err:
    sys.exit(f"[fig4] {err}.\n       numpy, pandas, scipy and matplotlib are needed: name the conda environment that "
             f"has them (and the SigProfiler tools) with --sigprofiler-env.")

SCENARIOS = [1, 2, 3, 4, 5, 6]
STEPS = list(zip(SCENARIOS[:-1], SCENARIOS[1:]))      # S1 -> S2, S2 -> S3, ...: the dropped-mutation figure
COLORS = {1: "#E27D7D", 2: "#E9965A", 3: "#5BAA7A", 4: "#4E79B5", 5: "#8E72B8", 6: "#CDB45A"}
SCENARIO_TEXT = {
    1: "Original VCFs\nfrom each caller",
    2: "2+ consensus",
    3: "PASS-filtered VCFs\nfrom each caller",
    4: "2+ consensus with\nat least one PASS",
    5: "PASS-filtered VCFs\nfollowed by\n2+ consensus",
    6: "Scenario 5 followed by\nstrand-bias, TLOD /\nSomaticEVS filtering",
}
# COSMIC SBS signatures annotated as possible sequencing artefacts
ARTEFACT_SIGS = {"SBS27", "SBS43", "SBS95"} | {f"SBS{i}" for i in range(45, 61)}
NONSILENT = {"Missense", "Nonsense", "Start_lost", "Stop_lost", "Splice_site", "Frameshift", "Inframe_indel"}
# vcf2maf Variant_Classification values counted as non-silent in panel E
MAF_NONSILENT = {"Missense_Mutation", "Nonsense_Mutation", "Nonstop_Mutation", "Translation_Start_Site",
                 "Splice_Site", "Frame_Shift_Del", "Frame_Shift_Ins", "In_Frame_Del", "In_Frame_Ins"}
# the script's own classes and the vcf2maf classes they correspond to (annotation check)
BUILTIN_TO_MAF = {"Missense": {"Missense_Mutation"}, "Nonsense": {"Nonsense_Mutation"},
                  "Start_lost": {"Translation_Start_Site"}, "Stop_lost": {"Nonstop_Mutation"},
                  "Splice_site": {"Splice_Site"}, "Frameshift": {"Frame_Shift_Del", "Frame_Shift_Ins"},
                  "Inframe_indel": {"In_Frame_Del", "In_Frame_Ins"}, "Synonymous": {"Silent"}}
HIGH_COLOR, LOW_COLOR, NA_COLOR = "#2166AC", "#F5A623", "#9A9A9A"
SBS_COLORS = {"C>A": "#03BCEE", "C>G": "#010101", "C>T": "#E32926", "T>A": "#CAC9C9", "T>C": "#A1CE63", "T>G": "#EBC6C4"}
SBS96 = [f"{a}[{m}]{b}" for m in SBS_COLORS for a in "ACGT" for b in "ACGT"]
NBINS = 200
CACHE_VERSION = 5

FS = 14          # base font size (points) on a 16 x 10.5 inch canvas
plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": FS, "axes.labelsize": FS + 2, "axes.titlesize": FS + 2, "xtick.labelsize": FS, "ytick.labelsize": FS,
    "legend.fontsize": FS - 1, "axes.linewidth": 1.2, "xtick.major.width": 1.2, "ytick.major.width": 1.2,
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
})


logging.getLogger("fontTools").setLevel(logging.WARNING)   # no font-subsetting chatter when saving the PDF


# ─────────────────────────────── inputs ───────────────────────────────

def find_samples(post):
    return sorted(d.name for d in post.iterdir()
                  if d.is_dir() and (d / "scenario_1").is_dir() and d.name != "VAF")


def final_vcf(post, sample, n):
    return post / sample / f"scenario_{n}" / f"{sample}_final.vcf"


def vaf_table(post, sample, n):
    return post / "VAF" / f"{sample}_scenario_{n}_VAF.tsv"


def stamp(path):
    st = path.stat()
    return [str(path), st.st_size, int(st.st_mtime)]


def read_variants(path):
    """CHROM, POS, REF, ALT of a consensus VCF (the long INFO column is not parsed)."""
    df = pd.read_csv(path, sep="\t", comment="#", header=None, usecols=[0, 1, 3, 4],
                     names=["CHROM", "POS", "REF", "ALT"], dtype=str, quoting=csv.QUOTE_NONE, engine="c",
                     keep_default_na=False)
    df["POS"] = pd.to_numeric(df["POS"], errors="coerce")
    df = df[df["POS"].notna() & (df["REF"] != "") & (df["ALT"] != "")].copy()
    df["POS"] = df["POS"].astype(np.int64)
    df["REF"], df["ALT"] = df["REF"].str.upper(), df["ALT"].str.upper()
    return df


def read_vaf(path):
    df = pd.read_csv(path, sep="\t", usecols=["CHROM", "POS", "REF", "ALT", "TUMOR_VAF", "STATUS"],
                     dtype={"CHROM": str, "REF": str, "ALT": str, "STATUS": str, "TUMOR_VAF": str},
                     quoting=csv.QUOTE_NONE, keep_default_na=False)
    df = df[df["STATUS"] == "OK"].copy()
    df["VAF"] = pd.to_numeric(df["TUMOR_VAF"], errors="coerce")
    return df.dropna(subset=["VAF"])[["CHROM", "POS", "REF", "ALT", "VAF"]]


def write_snvs(df, path):
    """Minimal VCF body for SigProfilerMatrixGenerator."""
    out = pd.DataFrame({"c": df["CHROM"], "p": df["POS"], "i": ".", "r": df["REF"], "a": df["ALT"],
                        "q": ".", "f": "PASS", "x": "."})
    out.to_csv(path, sep="\t", header=False, index=False)


def is_snv(df):
    return df["REF"].isin(list("ACGT")) & df["ALT"].isin(list("ACGT"))


def in_genes(df, models):
    """Variants in or next to the coding span of a driver gene (70 bp upstream so that deletions reaching
    into the gene are kept); the exact consequence is decided later by annotate()."""
    keep = np.zeros(len(df), dtype=bool)
    for g in models.values():
        lo, hi = g["cds"][0][0] - 70, g["cds"][-1][1] + 10
        keep |= ((df["CHROM"] == g["chrom"]) & (df["POS"] >= lo) & (df["POS"] <= hi)).to_numpy()
    return df[keep]


def process(post, work, sample, n, low, models, force):
    """One sample x scenario: counts, SNV list, VAF histogram, low-VAF SNV list, driver-gene candidates."""
    vcf, own, s1 = final_vcf(post, sample, n), vaf_table(post, sample, n), vaf_table(post, sample, 1)
    cache = work / "cache" / f"{sample}.S{n}.json"
    all_f = work / "snv_lists" / f"{sample}__S{n}__all.vcf"
    low_f = work / "snv_lists" / f"{sample}__S{n}__low.vcf"
    src = own if own.exists() else (s1 if s1.exists() else None)
    key = {"v": CACHE_VERSION, "vcf": stamp(vcf), "vaf": stamp(src) if src else None, "low": low,
           "genes": sorted(models)}
    if cache.exists() and not force:
        res = json.loads(cache.read_text())
        if res.get("key") == key and all_f.exists() and (not res.get("low_file") or low_f.exists()):
            # the lists are where this run's work folder is, whatever path the cache was written with
            res["all_file"], res["low_file"] = str(all_f), (str(low_f) if res.get("low_file") else None)
            return res, False

    log(f"{sample} S{n}: reading {vcf.name}")
    var = read_variants(vcf)
    snv = is_snv(var)
    res = {"key": key, "sample": sample, "scenario": n, "n_total": int(len(var)), "n_snv": int(snv.sum()),
           "n_indel": int(len(var) - snv.sum()), "vaf_source": None, "all_file": str(all_f), "low_file": None}
    write_snvs(var[snv], all_f)
    res["candidates"] = in_genes(var, models).values.tolist()
    if low_f.exists():
        low_f.unlink()

    if src is not None:
        vaf = read_vaf(src)
        if src is not own:   # scenario without its own table: look its variants up in the scenario-1 table
            vaf = var.merge(vaf, on=["CHROM", "POS", "REF", "ALT"], how="inner")
        res["vaf_source"] = "own table" if src is own else "scenario-1 table"
        v = vaf["VAF"].to_numpy()
        res["hist"] = np.histogram(v, bins=NBINS, range=(0, 1))[0].tolist()
        res.update(vaf_n=int(v.size), vaf_sum=float(v.sum()), vaf_sumsq=float((v ** 2).sum()),
                   n_low=int((v < low).sum()))
        lowsnv = vaf[(vaf["VAF"] < low) & is_snv(vaf)]
        res["n_low_snv"] = int(len(lowsnv))
        if len(lowsnv):
            write_snvs(lowsnv, low_f)
            res["low_file"] = str(low_f)
        g = in_genes(vaf, models)
        res["gene_vaf"] = {f"{c}:{p}:{r}:{a}": float(x) for c, p, r, a, x in g.values.tolist()}
        log(f"{sample} S{n}: {res['n_total']:,} mutations, VAF for {v.size:,} ({res['vaf_source']}), "
            f"{res['n_low']:,} low-VAF")
    else:
        log(f"{sample} S{n}: {res['n_total']:,} mutations, NO VAF table")
    cache.write_text(json.dumps(res))
    return res, True


# ─────────────────────────── SigProfiler ───────────────────────────

def ensure_genome(genome, volume):
    """Install the SigProfilerMatrixGenerator reference when it is missing or is an outdated revision.
    With --ref-volume it is installed there and the copy inside the conda env is left untouched."""
    try:
        from SigProfilerMatrixGenerator.scripts import reference_genome_manager as rgm
        ok = rgm.ReferenceGenomeManager(volume).is_genome_installed(genome)
    except (ImportError, AttributeError):          # older SigProfilerMatrixGenerator
        import SigProfilerMatrixGenerator as spmg
        tsb = Path(volume or Path(spmg.__file__).parent) / "references" / "chromosomes" / "tsb" / genome
        ok = tsb.is_dir() and any(tsb.iterdir())
    if ok:
        return
    where = volume or "the conda env"
    log(f"{genome} reference for SigProfilerMatrixGenerator is missing or outdated in {where} -> installing "
        f"(about 3 GB download, needs internet: run on a login node if compute nodes are offline)")
    from SigProfilerMatrixGenerator import install as gen_install
    if volume:
        gen_install.install(genome, volume=volume)
    else:
        gen_install.install(genome)


def read_snv_list(path):
    return pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 3, 4], names=["CHROM", "POS", "REF", "ALT"],
                       dtype={"CHROM": str, "POS": np.int64, "REF": str, "ALT": str}, quoting=csv.QUOTE_NONE,
                       keep_default_na=False)


def dropped_snvs(work, sample, redo):
    """SNVs removed at each step S(n) -> S(n+1): those in the SNV list of scenario n that are not in the list of
    scenario n+1 (same CHROM, POS, REF, ALT). One list per step is written for SigProfilerMatrixGenerator.
    'gained' counts the opposite, SNVs of scenario n+1 that scenario n does not have: the scenarios are not
    strictly nested (scenario 3 keeps PASS calls of a single caller, which the 2+ consensus of scenario 2 lacks).
    Returns the steps of the sample and whether they were recomputed."""
    cache = work / "cache" / f"{sample}.dropped.json"
    lists = {n: work / "snv_lists" / f"{sample}__S{n}__all.vcf" for n in SCENARIOS}
    key = {"v": CACHE_VERSION, "lists": [[p.stat().st_size, int(p.stat().st_mtime)] for p in lists.values()]}
    if cache.exists() and not redo:
        res = json.loads(cache.read_text())
        here = {r["step"]: work / "snv_lists" / f"{sample}__{r['step']}__dropped.vcf" for r in res.get("steps", [])}
        if res.get("key") == key and all(here[r["step"]].exists() for r in res["steps"] if r["file"]):
            for r in res["steps"]:                 # as above: the path under this run's work folder
                r["file"] = str(here[r["step"]]) if r["file"] else None
            return res["steps"], False
    snv = {n: read_snv_list(p) for n, p in lists.items()}
    steps = []
    for a, b in STEPS:
        on = ["CHROM", "POS", "REF", "ALT"]
        m = snv[a].merge(snv[b].drop_duplicates(), on=on, how="left", indicator=True)
        gone = m[m["_merge"] == "left_only"][on]
        back = snv[b].merge(snv[a].drop_duplicates(), on=on, how="left", indicator=True)
        f = work / "snv_lists" / f"{sample}__S{a}toS{b}__dropped.vcf"
        if f.exists():
            f.unlink()
        if len(gone):
            write_snvs(gone, f)
        steps.append({"sample": sample, "step": f"S{a}toS{b}", "before": int(len(snv[a])), "after": int(len(snv[b])),
                      "dropped": int(len(gone)), "gained": int((back["_merge"] == "left_only").sum()),
                      "file": str(f) if len(gone) else None})
        log(f"{sample} S{a} -> S{b}: {len(gone):,} SNVs dropped" +
            (f", {steps[-1]['gained']:,} gained" if steps[-1]["gained"] else ""))
    cache.write_text(json.dumps({"key": key, "steps": steps}))
    return steps, True


def run_spmg(work, files, genome, volume, sub="spmg"):
    from SigProfilerMatrixGenerator.scripts import SigProfilerMatrixGeneratorFunc as matgen
    ensure_genome(genome, volume)
    proj = work / sub
    if proj.exists():
        shutil.rmtree(proj)
    proj.mkdir(parents=True)
    for f in files:
        os.symlink(os.path.abspath(f), proj / Path(f).name)
    log(f"SigProfilerMatrixGenerator on {len(files)} SNV lists")
    extra = {"volume": volume} if volume else {}
    matgen.SigProfilerMatrixGeneratorFunc("fig4", genome, str(proj) + os.sep, plot=False, seqInfo=False, **extra)
    m = pd.read_csv(proj / "output" / "SBS" / "fig4.SBS96.all", sep="\t", index_col=0)
    return m.reindex(SBS96).fillna(0).astype(int)


def run_spa(work, matrix_all, genome, threads):
    from SigProfilerAssignment import Analyzer as analyze
    out = work / "spa"
    if out.exists():
        shutil.rmtree(out)
    inp = work / "SBS96_all_scenarios.tsv"
    m = matrix_all.loc[:, matrix_all.sum() > 0]
    m.rename_axis("MutationType").to_csv(inp, sep="\t")
    log(f"SigProfilerAssignment cosmic_fit (COSMIC v3.6) on {m.shape[1]} sample x scenario profiles")
    analyze.cosmic_fit(samples=str(inp), output=str(out), input_type="matrix", context_type="96",
                       genome_build=genome, cosmic_version=3.6, collapse_to_SBS96=True, make_plots=False,
                       sample_reconstruction_plots=False, export_probabilities=False, cpu=threads, verbose=False)
    act = next(out.rglob("Assignment_Solution_Activities.txt"))
    return pd.read_csv(act, sep="\t", index_col=0)


# ─────────────────────────── driver genes ───────────────────────────

CODON = {a + b + c: aa for (a, b, c), aa in zip(
    [(a, b, c) for a in "TCAG" for b in "TCAG" for c in "TCAG"],
    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")}
COMP = str.maketrans("ACGT", "TGCA")


def annotate(g, pos, ref, alt):
    """Consequence of one variant on the gene's canonical (MANE Select) coding sequence."""
    segs, strand, seq = g["cds"], g["strand"], g["cds_seq"]
    splice = set()
    for (_, e1), (s2, _) in zip(segs[:-1], segs[1:]):
        splice.update((e1 + 1, e1 + 2, s2 - 2, s2 - 1))

    def cds_index(p):
        off = 0
        for s, e in (segs if strand == 1 else segs[::-1]):
            if s <= p <= e:
                return off + (p - s if strand == 1 else e - p)
            off += e - s + 1
        return None

    if len(ref) == 1 and len(alt) == 1:
        i = cds_index(pos)
        if i is None:
            return ("Splice_site", "splice") if pos in splice else ("Non_coding", "")
        a = alt if strand == 1 else alt.translate(COMP)
        if seq[i] != (ref if strand == 1 else ref.translate(COMP)):
            sys.exit(f"REF {ref} at {g['chrom']}:{pos} does not match the coding sequence of {g['transcript']}: "
                     f"the gene models are GRCh38, is the VCF on another genome build?")
        c0 = seq[i - i % 3: i - i % 3 + 3]
        c1 = c0[:i % 3] + a + c0[i % 3 + 1:]
        a0, a1, num = CODON[c0], CODON[c1], i // 3 + 1
        change = f"p.{a0}{num}{a1}"
        if a0 == a1:
            return "Synonymous", change
        if num == 1:
            return "Start_lost", change
        if a1 == "*":
            return "Nonsense", change
        if a0 == "*":
            return "Stop_lost", change
        return "Missense", change
    if len(ref) > len(alt):                      # deletion of pos+1 .. pos+len(ref)-len(alt)
        lo, hi = pos + len(alt), pos + len(ref) - 1
    else:                                        # insertion between pos and pos+1
        lo, hi = pos, pos + 1
    coding = sum(max(0, min(hi, e) - max(lo, s) + 1) for s, e in segs)
    if len(ref) < len(alt):
        coding = 1 if any(s <= lo and hi <= e for s, e in segs) else 0
        hits_splice = lo in splice and hi in splice
    else:
        hits_splice = any(p in splice for p in range(lo, hi + 1))
    if hits_splice:
        return "Splice_site", "splice"
    if not coding:
        return "Non_coding", ""
    size = abs(len(ref) - len(alt))
    kind = "del" if len(ref) > len(alt) else "ins"
    return ("Frameshift", f"fs {kind}{size}") if size % 3 else ("Inframe_indel", f"inframe {kind}{size}")


def builtin_hits(models, chrom, pos, ref, alt):
    """The script's own annotation of one variant: (gene, class, change, transcript) for every panel E gene on
    that chromosome in which it is not simply non-coding."""
    hits = []
    for gene, g in models.items():
        if g["chrom"] == chrom:
            cls, change = annotate(g, int(pos), ref, alt)
            if cls != "Non_coding":
                hits.append((gene, cls, change, g.get("transcript", "")))
    return hits


def vaf_groups(low):
    return [f"VAF>={low:g}", f"VAF<{low:g}", "VAF n/a"]


def driver_table(results, sample, models, low, vep=None):
    """Non-silent mutations in the panel E genes for one sample, one row per mutation x scenario.
    vep: {(chrom, pos, ref, alt): annotation} from load_vep(), or None to use the script's own annotation."""
    hi, lo, na = vaf_groups(low)
    vaf = {}
    for n in SCENARIOS:
        vaf.update(results[(sample, n)].get("gene_vaf", {}))
    rows = []
    for n in SCENARIOS:
        for chrom, pos, ref, alt in results[(sample, n)]["candidates"]:
            if vep is not None:
                a = vep[(chrom, int(pos), ref, alt)]
                keep = a["gene"] in models and a["class"] in MAF_NONSILENT
                hits = [(a["gene"], a["class"], a["change"], a["transcript"])] if keep else []
            else:
                hits = [h for h in builtin_hits(models, chrom, pos, ref, alt) if h[1] in NONSILENT]
            for gene, cls, change, transcript in hits:
                v = vaf.get(f"{chrom}:{pos}:{ref}:{alt}")
                group = na if v is None else (lo if v < low else hi)
                rows.append([sample, f"S{n}", gene, chrom, pos, ref, alt, cls, change, transcript,
                             "VEP (vcf2maf)" if vep is not None else "built-in", v, group])
    df = pd.DataFrame(rows, columns=["sample", "scenario", "gene", "CHROM", "POS", "REF", "ALT", "class",
                                     "change", "transcript", "annotation", "tumor_VAF", "VAF_group"])
    df["tumor_VAF"] = pd.to_numeric(df["tumor_VAF"])
    return df


def annotation_check(sample, vep, models):
    """VEP next to the script's own annotation for every candidate variant of one sample."""
    rows = []
    for (chrom, pos, ref, alt), a in vep.items():
        own = builtin_hits(models, chrom, pos, ref, alt)
        gene, cls, change, _ = own[0] if own else ("", "Non_coding", "", "")
        vep_nonsilent = a["gene"] in models and a["class"] in MAF_NONSILENT
        if cls in BUILTIN_TO_MAF:
            same_class = a["class"] in BUILTIN_TO_MAF[cls] and a["gene"] == gene
        else:                                   # non-coding for the script: any non-coding VEP class agrees
            same_class = a["class"] not in MAF_NONSILENT and a["class"] != "Silent"
        rows.append([sample, chrom, pos, ref, alt, a["gene"], a["class"], a["change"], a["transcript"], gene, cls,
                     change, same_class, vep_nonsilent == (cls in NONSILENT)])
    return pd.DataFrame(rows, columns=["sample", "CHROM", "POS", "REF", "ALT", "VEP_gene", "VEP_class",
                                       "VEP_change", "VEP_transcript", "builtin_gene", "builtin_class",
                                       "builtin_change", "same_class", "same_nonsilent_call"])


# ─────────────────────── VEP annotation (vcf2maf) ───────────────────────

def chrom_rank(c):
    c = c[3:] if c.startswith("chr") else c
    return (int(c), "") if c.isdigit() else (99, c)


def candidate_variants(results, sample):
    """Every variant of the sample, in any scenario, that lies in or next to a panel E gene."""
    seen = {(c, int(p), r, a) for n in SCENARIOS for c, p, r, a in results[(sample, n)]["candidates"]}
    return sorted(seen, key=lambda v: (chrom_rank(v[0]), v[1], v[2], v[3]))


def write_candidate_vcf(path, variants):
    """Small VCF for VEP; the ID column carries CHROM:POS:REF:ALT. Rewritten only when its content changes, so
    that an existing MAF stays valid."""
    lines = ["##fileformat=VCFv4.2",
             "##source=make_fig4.py: variants in or next to the panel E genes, union of the six scenarios",
             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"]
    lines += [f"{c}\t{p}\t{c}:{p}:{r}:{a}\t{r}\t{a}\t.\tPASS\t." for c, p, r, a in variants]
    text = "\n".join(lines) + "\n"
    if not path.exists() or path.read_text() != text:
        path.write_text(text)


def write_vep_script(vep_dir, samples, args):
    path = vep_dir / "run_vcf2maf.sh"
    q = shlex.quote
    path.write_text(f"""#!/usr/bin/env bash
# Written by make_figure4.py, which also runs it. VEP annotation (through vcf2maf) of the variants in the
# panel E genes. By hand: run it in the environment where vcf2maf.pl and VEP work; sample names can be given
# as arguments to annotate only those.
set -euo pipefail
cd "$(dirname "$0")"
samples=("$@")
[ ${{#samples[@]}} -gt 0 ] || samples=({' '.join(q(s) for s in samples)})
for s in "${{samples[@]}}"; do
    # an old .vep.vcf would be reused by some vcf2maf versions and makes VEP stop in others
    rm -f "${{s}}.driver_candidates.vep.vcf" "${{s}}.driver_candidates.maf"
    perl {q(args.vcf2maf)} --input-vcf "${{s}}.driver_candidates.vcf" --output-maf "${{s}}.driver_candidates.maf" \\
        --tumor-id "${{s}}" --normal-id "${{s}}" --vep-path {q(args.vep_path)} --vep-data {q(args.vep_data)} \\
        --species homo_sapiens --ref-fasta {q(args.ref_fasta)} --ncbi-build {q(args.genome)} \\
        --samtools-exec {q(args.samtools)}
done
""")
    return path


def strip_chr(c):
    return c[3:] if c.startswith("chr") else c


def maf_key(chrom, pos, ref, alt):
    """Chromosome, Start_Position, Reference_Allele, Tumor_Seq_Allele2 that vcf2maf gives a VCF record: shared
    leading bases are removed, an empty allele is '-', and an insertion starts at the base before it."""
    pos = int(pos)
    while ref and alt and ref[0] == alt[0] and ref != alt:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    if not ref:
        return strip_chr(chrom), pos - 1, "-", alt
    return strip_chr(chrom), pos, ref, alt or "-"


MAF_COLS = ["Hugo_Symbol", "Chromosome", "Start_Position", "Reference_Allele", "Tumor_Seq_Allele2",
            "Variant_Classification", "HGVSp_Short", "HGVSc", "Transcript_ID"]


def read_maf(path):
    """Annotation per variant of a vcf2maf MAF, keyed by the VCF ID (when the MAF has a vcf_id column) and by
    the MAF coordinates."""
    with open(path) as fh:
        skip, line = 0, fh.readline()
        while line.startswith("#"):
            skip, line = skip + 1, fh.readline()
    header = line.rstrip("\n").split("\t")
    missing = [c for c in MAF_COLS if c not in header]
    if missing:
        sys.exit(f"{path} is not a vcf2maf MAF: column(s) {missing} not found")
    cols = MAF_COLS + (["vcf_id"] if "vcf_id" in header else [])
    maf = pd.read_csv(path, sep="\t", skiprows=skip, usecols=cols, dtype=str, quoting=csv.QUOTE_NONE,
                      keep_default_na=False)
    ann = {}
    for r in maf.to_dict("records"):
        a = {"gene": r["Hugo_Symbol"], "class": r["Variant_Classification"],
             "change": r["HGVSp_Short"] or r["HGVSc"], "transcript": r["Transcript_ID"]}
        ann[(strip_chr(r["Chromosome"]), int(r["Start_Position"]), r["Reference_Allele"], r["Tumor_Seq_Allele2"])] = a
        if r.get("vcf_id", "").count(":") >= 3:
            ann[r["vcf_id"]] = a
    return ann


def load_vep(results, samples, work, args):
    """{sample: {(chrom, pos, ref, alt): annotation}} for the candidate variants, from the vcf2maf MAFs.
    Writes the candidate VCFs and run_vcf2maf.sh, and stops with instructions when a MAF is missing or older
    than its VCF."""
    vep_dir = work / "vep"
    vep_dir.mkdir(parents=True, exist_ok=True)
    cands = {s: candidate_variants(results, s) for s in samples}
    vcf = {s: vep_dir / f"{s}.driver_candidates.vcf" for s in samples}
    maf = {s: vep_dir / f"{s}.driver_candidates.maf" for s in samples}
    for s in samples:
        write_candidate_vcf(vcf[s], cands[s])
    helper = write_vep_script(vep_dir, samples, args)

    def pending():
        return [s for s in samples if not maf[s].exists() or maf[s].stat().st_mtime < vcf[s].stat().st_mtime]

    activate = f"conda activate {args.vep_env}; " if wants_env(args.vep_env) else ""
    by_hand = (f"       By hand:  {activate}bash {helper}\n"
               f"       then rerun this script. --annotation builtin draws panel E without VEP.")
    todo = pending()
    if todo and not args.no_run_vep:
        where = f"in the conda environment '{args.vep_env}'" if wants_env(args.vep_env) else "in this environment"
        log(f"vcf2maf + VEP for the panel E candidates of {', '.join(todo)} ({where})")
        if subprocess.run(in_env(args.vep_env, ["bash", str(helper)] + todo, "--vep-env")).returncode:
            sys.exit(f"[fig4] vcf2maf/VEP failed; its messages are above.\n{by_hand}")
        todo = pending()
    if todo:
        sys.exit(f"[fig4] panel E needs the VEP annotation of the candidate variants; no up-to-date MAF for "
                 f"{', '.join(todo)}.\n"
                 f"       Candidate VCFs ({sum(len(c) for c in cands.values()):,} variants in total) are in "
                 f"{vep_dir}.\n{by_hand}")
    out = {}
    for s in samples:
        ann, out[s], lost = read_maf(maf[s]), {}, []
        for v in cands[s]:
            a = ann.get("%s:%s:%s:%s" % v) or ann.get(maf_key(*v))
            if a is None:
                lost.append("%s:%s:%s:%s" % v)
            else:
                out[s][v] = a
        if lost:
            sys.exit(f"[fig4] {len(lost)} of {len(cands[s])} candidate variants of {s} are not in {maf[s]} "
                     f"(first: {', '.join(lost[:5])}).\n"
                     f"       Delete that MAF and rerun this script; --annotation builtin draws panel E without VEP.")
        log(f"{s}: VEP annotation for {len(out[s])} candidate variants")
    return out


# ─────────────────────────────── panels ───────────────────────────────

def clean(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def sample_label(fig, x, y, sample):
    """Name of the figure's sample, right-aligned above a panel (TCGA-CV-6936_A is shown as TCGA-CV-6936)."""
    shown = sample[:-2] if sample.endswith("_A") else sample
    fig.text(x, y, shown, ha="right", va="bottom", fontsize=FS - 2, color="#555555")


def panel_a(fig, rect):
    ax = fig.add_axes(rect)
    w, h = rect[2] * fig.get_figwidth(), rect[3] * fig.get_figheight()   # data units = inches
    ax.set_xlim(0, w)
    ax.set_ylim(0, h)
    ax.axis("off")
    gap = 0.52
    bw = (w - gap * 5) / 6
    head = 0.36
    for k, n in enumerate(SCENARIOS):
        x = k * (bw + gap)
        style = "round,pad=0,rounding_size=0.07"
        outer = FancyBboxPatch((x, 0.02), bw, h - 0.04, boxstyle=style, fc=COLORS[n], ec="none")
        ax.add_patch(outer)
        body = Rectangle((x, 0.02), bw, h - 0.04 - head, fc="white", ec="none")
        ax.add_patch(body)
        body.set_clip_path(outer)
        ax.add_patch(FancyBboxPatch((x, 0.02), bw, h - 0.04, boxstyle=style, fc="none", ec=COLORS[n], lw=2.2))
        ax.text(x + bw / 2, h - 0.02 - head / 2, f"Scenario {n}", ha="center", va="center",
                fontsize=FS + 1, fontweight="bold")
        ax.text(x + bw / 2, (h - head) / 2, SCENARIO_TEXT[n], ha="center", va="center", fontsize=FS - 1,
                linespacing=1.15)
        if k < 5:
            ax.annotate("", xy=(x + bw + gap - 0.09, h / 2), xytext=(x + bw + 0.09, h / 2),
                        arrowprops=dict(arrowstyle="simple,head_width=1.1,head_length=0.8", fc="#222222", ec="none",
                                        mutation_scale=16))


def panel_b(fig, rect, results, samples, log_counts, break_axis=True):
    vals = {n: np.array([results[(s, n)]["n_total"] for s in samples], dtype=float) for n in SCENARIOS}
    sds = {n: (v.std(ddof=1) if len(v) > 1 else 0.0) for n, v in vals.items()}

    def draw(ax):
        for n in SCENARIOS:
            y, sd = vals[n], sds[n]
            ax.bar(n, y.mean(), width=0.68, color=COLORS[n], zorder=2)
            lower = min(sd, y.mean() * 0.999) if log_counts else sd
            ax.errorbar(n, y.mean(), yerr=[[lower], [sd]], color="#222222", capsize=4, lw=1.4, zorder=3)
            jit = np.linspace(-0.2, 0.2, len(y)) if len(y) > 1 else [0]
            ax.scatter(n + np.array(jit), y, s=34, fc="white", ec="#333333", lw=1.0, zorder=4)
        ax.set_xlim(0.4, 6.6)

    # Broken y axis: one scenario (S1) is far above the rest, so the axis is cut between them and the
    # lower part gets most of the height. Everything is drawn on both parts; each part shows its own range.
    tall = max(SCENARIOS, key=lambda n: vals[n].mean())
    rest_hi = max(max(vals[n].max(), vals[n].mean() + sds[n]) for n in SCENARIOS if n != tall)
    tall_lo = min(vals[tall].min(), vals[tall].mean() - sds[tall])
    tall_hi = max(vals[tall].max(), vals[tall].mean() + sds[tall])
    if break_axis and not log_counts and tall_lo > 2 * rest_hi:
        x0, y0, w, h = rect
        gap, top_h = 0.035 * h, 0.27 * h
        lo = fig.add_axes([x0, y0, w, h - top_h - gap])
        hi = fig.add_axes([x0, y0 + h - top_h, w, top_h])
        draw(lo)
        draw(hi)
        span = max(tall_hi - tall_lo, 0.1 * tall_hi)           # one sample: no spread, still a visible range
        lo.set_ylim(0, rest_hi * 1.12)
        hi.set_ylim(tall_lo - 0.12 * span, tall_hi + 0.10 * span)
        unit = 1e3 if rest_hi >= 20000 else 1                  # thousands only when the ticks are whole thousands
        fmt = FuncFormatter(lambda v, _: f"{v / unit:,.0f}")
        lo.yaxis.set_major_formatter(fmt)
        hi.yaxis.set_major_formatter(fmt)
        lo.yaxis.set_major_locator(MaxNLocator(nbins=5))
        hi.yaxis.set_major_locator(MaxNLocator(nbins=3))
        lo.set_xticks(SCENARIOS, [f"S{n}" for n in SCENARIOS])
        hi.set_xticks([])
        clean(lo)
        clean(hi)
        hi.spines["bottom"].set_visible(False)
        mark = dict(marker=[(-1, -0.6), (1, 0.6)], markersize=11, linestyle="none", color="#222222", mec="#222222",
                    mew=1.3, clip_on=False, zorder=5)
        lo.plot([0], [1], transform=lo.transAxes, **mark)      # the two slanted marks on the cut axis
        hi.plot([0], [0], transform=hi.transAxes, **mark)
        lo.set_ylabel("Number of mutations (×10³)" if unit == 1e3 else "Number of mutations")
        lo.yaxis.set_label_coords(-0.22, 0.5 * h / (h - top_h - gap))   # centred on the whole panel
        return
    ax = fig.add_axes(rect)
    draw(ax)
    ax.set_xticks(SCENARIOS, [f"S{n}" for n in SCENARIOS])
    ax.set_ylabel("Number of mutations")
    if log_counts:
        # log10 axis from the power of ten below the smallest sample to just above the largest one
        lowest = min(v.min() for v in vals.values())
        highest = max(max(v.max(), v.mean() + sds[n]) for n, v in vals.items())
        ax.set_yscale("log")
        ax.set_ylim(10.0 ** np.floor(np.log10(lowest)), highest * 1.5)
        ax.yaxis.set_major_locator(LogLocator(base=10, numticks=12))
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: rf"$\mathregular{{10^{{{np.log10(v):.0f}}}}}$"))
        ax.yaxis.set_minor_formatter(NullFormatter())
    else:
        fmt = ScalarFormatter(useMathText=True)
        fmt.set_powerlimits((0, 0))
        ax.yaxis.set_major_formatter(fmt)
        ax.set_ylim(0, None)
    clean(ax)


def panel_c(fig, rect, results, samples, low):
    ax = fig.add_axes(rect)
    centers = (np.arange(NBINS) + 0.5) / NBINS
    ax.axhspan(-0.03, low, color="#E24A4A", alpha=0.13, lw=0, zorder=0)
    ax.axhline(low, color="#D62728", ls="--", lw=1.3, zorder=1)
    for n in SCENARIOS:
        rs = [results[(s, n)] for s in samples if results[(s, n)].get("vaf_n")]
        if len(rs) < len(samples):
            ax.text(n, 0.5, "n/a", ha="center", va="center", color="#888888", fontsize=FS)
            continue
        hist = np.sum([r["hist"] for r in rs], axis=0).astype(float)
        cnt = sum(r["vaf_n"] for r in rs)
        mean = sum(r["vaf_sum"] for r in rs) / cnt
        sd = np.sqrt(max(sum(r["vaf_sumsq"] for r in rs) / cnt - mean ** 2, 0))
        dens = gaussian_filter1d(hist, 1.5, mode="nearest")
        half = 0.43 * dens / dens.max()
        ax.fill_betweenx(centers, n - half, n + half, color=COLORS[n], lw=0, alpha=0.95, zorder=2)
        ax.errorbar(n, mean, yerr=[[min(sd, mean)], [sd]], color="black", marker="D", ms=5.5, capsize=4, lw=1.4,
                    zorder=3)
        pct = 100 * sum(r["n_low"] for r in rs) / cnt
        ax.text(n, 1.045, f"{pct:.0f}%", ha="center", va="bottom", color="#C0392B", fontsize=FS - 1,
                fontweight="bold", clip_on=False)
    ax.set_xlim(0.4, 6.6)
    ax.set_ylim(-0.03, 1.03)
    ax.set_xticks(SCENARIOS, [f"S{n}" for n in SCENARIOS])
    ax.set_ylabel("Tumor VAF")
    handles = [Patch(fc="#E24A4A", alpha=0.3, label=f"Low-VAF (< {low:g}); % of mutations on top"),
               Line2D([], [], color="black", marker="D", ms=5.5, lw=1.4, label="Mean ± SD")]
    ax.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 1.115), ncol=2, frameon=False,
              handlelength=1.3, columnspacing=1.2, borderaxespad=0)
    clean(ax)


def sig_number(s):
    m = re.match(r"SBS(\d+)(.*)", s)
    return (int(m.group(1)), m.group(2)) if m else (999, s)


def panel_d(fig, rect, act, sample, min_frac):
    ax = fig.add_axes(rect)
    rows = {n: f"{sample}__S{n}__all" for n in SCENARIOS}
    sub = act.reindex(list(rows.values())).fillna(0)
    frac = sub.div(sub.sum(axis=1).replace(0, np.nan), axis=0).fillna(0)
    present = frac > min_frac if min_frac > 0 else sub > 0
    sigs = sorted([s for s in present.columns if present[s].any()], key=lambda s: (s in ARTEFACT_SIGS, sig_number(s)))
    n_real = sum(s not in ARTEFACT_SIGS for s in sigs)
    ax.set_facecolor("#EEEEEE")
    if n_real < len(sigs):
        ax.add_patch(Rectangle((n_real, 0), len(sigs) - n_real, 6, fc="#FBE3E3", ec="none", zorder=0))
    for i, n in enumerate(SCENARIOS):
        for j, s in enumerate(sigs):
            if present.loc[rows[n], s]:
                ax.add_patch(Rectangle((j, i), 1, 1, fc=COLORS[n], ec="none", zorder=1))
    for x in range(len(sigs) + 1):
        ax.axvline(x, color="white", lw=1.6, zorder=2)
    for y in range(7):
        ax.axhline(y, color="white", lw=1.6, zorder=2)
    if 0 < n_real < len(sigs) or (n_real == 0 and sigs):
        ax.axvline(n_real, color="#D62728", ls="--", lw=2.2, zorder=3)
    if n_real < len(sigs):
        ax.text((n_real + len(sigs)) / 2, 6.12, "Possible\nartefacts", ha="center", va="bottom", color="#C0392B",
                fontsize=FS - 2, fontweight="bold", linespacing=0.95)
    ax.set_xlim(0, max(len(sigs), 1))
    ax.set_ylim(0, 6)
    fs = FS - 1 if len(sigs) <= 14 else max(8, FS - 1 - (len(sigs) - 14) * 0.45)
    ax.set_xticks(np.arange(len(sigs)) + 0.5, sigs, rotation=50, ha="right", rotation_mode="anchor", fontsize=fs)
    ax.set_yticks(np.arange(6) + 0.5, [f"S{n}" for n in SCENARIOS], fontweight="bold")
    for t, n in zip(ax.get_yticklabels(), SCENARIOS):
        t.set_color(COLORS[n])
    ax.tick_params(length=0)
    ax.set_ylabel("Scenario")
    for sp in ax.spines.values():
        sp.set_visible(False)
    return sigs


def panel_e(fig, rect_heat, rect_bar, drv, genes, low):
    axb, ax = fig.add_axes(rect_bar), fig.add_axes(rect_heat)
    ax.set_facecolor("#EEEEEE")
    g_hi, g_lo, g_na = vaf_groups(low)
    group_color = {g_hi: HIGH_COLOR, g_lo: LOW_COLOR, g_na: NA_COLOR}
    counts = {c: [0] * 6 for c in group_color}
    drv = drv[drv["gene"].isin(genes)]
    for j, n in enumerate(SCENARIOS):
        d = drv[drv["scenario"] == f"S{n}"]
        for c in counts:
            counts[c][j] = int((d["VAF_group"] == c).sum())
        for i, gene in enumerate(genes[::-1]):
            m = d[d["gene"] == gene]
            if m.empty:
                continue
            best = m.sort_values("tumor_VAF", ascending=False, na_position="last").iloc[0]
            color = group_color[best["VAF_group"]]
            ax.add_patch(Rectangle((j + 0.07, i + 0.1), 0.86, 0.8, fc=color, ec="none", zorder=2))
            label = "n/a" if pd.isna(best["tumor_VAF"]) else f"{best['tumor_VAF']:.2f}"
            # several mutations in one gene: the cell shows the highest VAF, all are counted in the bar above
            ax.text(j + 0.5, i + 0.48, label, ha="center", va="center", color="white", fontweight="bold",
                    fontsize=FS - 2, zorder=3)
    for x in range(7):
        ax.axvline(x, color="white", lw=1.6, zorder=1)
    for y in range(len(genes) + 1):
        ax.axhline(y, color="white", lw=1.6, zorder=1)
    ax.set_xlim(0, 6)
    ax.set_ylim(0, len(genes))
    ax.set_xticks(np.arange(6) + 0.5, [f"S{n}" for n in SCENARIOS])
    ax.set_yticks(np.arange(len(genes)) + 0.5, genes[::-1], fontstyle="italic", fontsize=FS - 1)
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)

    bottom = np.zeros(6)
    show_na = sum(counts[g_na]) > 0
    for c, color in group_color.items():
        axb.bar(np.arange(6) + 0.5, counts[c], bottom=bottom, width=0.78, color=color)
        bottom += np.array(counts[c])
    top = max(bottom.max(), 1)
    for j, t in enumerate(bottom):
        axb.text(j + 0.5, t + top * 0.06, f"{int(t)}", ha="center", va="bottom", fontsize=FS - 1, fontweight="bold")
    axb.set_xlim(0, 6)
    axb.set_ylim(0, top * 1.45)
    axb.set_xticks([])
    axb.yaxis.set_major_locator(MaxNLocator(nbins=3, integer=True))
    axb.set_ylabel("Mutations", fontsize=FS - 1)
    handles = [Patch(fc=HIGH_COLOR, label=f"VAF ≥ {low:g}"), Patch(fc=LOW_COLOR, label=f"VAF < {low:g}")]
    if show_na:
        handles.append(Patch(fc=NA_COLOR, label="VAF n/a"))
    axb.legend(handles=handles, loc="lower right", bbox_to_anchor=(1.0, 1.02), ncol=len(handles), frameon=False,
               handlelength=1.0, handletextpad=0.4, columnspacing=1.0, borderaxespad=0, fontsize=FS - 1)
    clean(axb)


def panel_f(fig, rect, matrix, results, sample, low, kind="all"):
    """SBS96 profiles of one sample, one row each. kind = "all": every SNV of each scenario (panel F);
    kind = "low": only its low-VAF SNVs (extended data); kind = "dropped": the SNVs removed at each step
    S1 -> S2 ... S5 -> S6 (extended data). Spacings are set in inches, so the panel looks the same on any canvas."""
    x0, y0, w, h = rect
    fw, fh = fig.get_figwidth(), fig.get_figheight()
    head_h, gap, sep = 0.147 / fh, 0.126 / fh, 0.084 / fh
    rows = STEPS if kind == "dropped" else SCENARIOS
    row_h = (h - head_h - sep - gap * (len(rows) - 1)) / len(rows)
    unit = {"all": "SBSs", "low": "low-VAF SBSs", "dropped": "dropped SBSs"}[kind]
    axh = fig.add_axes([x0, y0 + h - head_h, w, head_h])
    axh.set_xlim(-0.75, 95.75)
    axh.set_ylim(0, 1)
    axh.axis("off")
    for k, (m, c) in enumerate(SBS_COLORS.items()):
        axh.add_patch(Rectangle((k * 16 - 0.4, 0), 15.8, 1, fc=c, ec="none"))
        axh.text(k * 16 + 7.5, 1.35, m, ha="center", va="bottom", fontsize=FS, fontweight="bold")
    bar_colors = [SBS_COLORS[t[2:5]] for t in SBS96]
    for i, n in enumerate(rows):
        ax = fig.add_axes([x0, y0 + h - head_h - sep - (i + 1) * row_h - i * gap, w, row_h])
        col = f"{sample}__S{n[0]}toS{n[1]}__dropped" if kind == "dropped" else f"{sample}__S{n}__{kind}"
        ax.set_xlim(-0.75, 95.75)
        ax.set_xticks([])
        clean(ax)
        if kind == "dropped":
            # "S1 → S2  1,234 dropped SBSs" on one baseline, each scenario in its own colour
            big = dict(fontsize=FS + 3, fontweight="bold")
            y = matrix[col].to_numpy() if col in matrix.columns else np.zeros(96)
            parts = [TextArea(f"S{n[0]}", textprops=dict(color=COLORS[n[0]], **big)),
                     TextArea("→", textprops=dict(color="#555555", **big)),
                     TextArea(f"S{n[1]}", textprops=dict(color=COLORS[n[1]], **big)),
                     TextArea(f" {int(y.sum()):,} {unit}", textprops=dict(fontsize=FS - 1))]
            ax.add_artist(AnchoredOffsetbox(loc="upper left", child=HPacker(children=parts, align="baseline", pad=0,
                                                                            sep=3),
                                            pad=0, borderpad=0, frameon=False, bbox_transform=ax.transAxes,
                                            bbox_to_anchor=(0.057 / (w * fw), 0.93)))
        else:
            ax.text(0.057 / (w * fw), 0.93, f"S{n}", transform=ax.transAxes, ha="left", va="top", color=COLORS[n],
                    fontsize=FS + 3, fontweight="bold")
        if kind == "low" and results[(sample, n)].get("vaf_n") is None:
            ax.text(0.5, 0.45, "VAF table not available", transform=ax.transAxes, ha="center", va="center",
                    color="#888888")
            ax.set_yticks([])
        else:
            y = matrix[col].to_numpy() if col in matrix.columns else np.zeros(96)
            ax.bar(np.arange(96), y, width=0.72, color=bar_colors)
            ax.set_ylim(0, max(y.max(), 1) * 1.38)
            ax.yaxis.set_major_locator(MaxNLocator(nbins=3, integer=True))
            ax.tick_params(axis="y", labelsize=FS - 2)
            for k in range(1, 6):
                ax.axvline(k * 16 - 0.5, color="#DDDDDD", lw=0.8, zorder=0)
            if kind != "dropped":
                ax.text(0.404 / (w * fw), 0.91, f"{int(y.sum()):,} {unit}", transform=ax.transAxes, ha="left",
                        va="top", fontsize=FS - 1)
        if i == len(rows) - 1:
            # COSMIC-style axis: the trinucleotide of each of the 96 channels, written upwards with the 5' base
            # at the bottom, the mutated (middle) base bold and in the colour of its substitution class
            pitch = w * fig.get_figwidth() * 72 / 96.5              # points available per bar
            fs, pad = pitch / 0.8, 3.0
            step = 0.86 * fs
            for k, t in enumerate(SBS96):                           # t is like A[C>A]A
                for j, base in enumerate(t[0] + t[2] + t[6]):
                    ax.annotate(base, xy=(k, 0), xycoords=("data", "axes fraction"),
                                xytext=(0, -(pad + (2.5 - j) * step)), textcoords="offset points", rotation=90,
                                ha="center", va="center", fontsize=fs, annotation_clip=False,
                                color=bar_colors[k] if j == 1 else "#7A7A7A",
                                fontweight="bold" if j == 1 else "normal")
            ax.set_xlabel("96 trinucleotide contexts", fontsize=FS, labelpad=pad + 3 * step + 4)
    what = {"all": "single base substitutions", "low": f"low-VAF (< {low:g}) single base substitutions",
            "dropped": "dropped single base substitutions"}[kind]
    fig.text(x0 - 0.832 / fw, y0 + (h - head_h) / 2, f"Number of {what}", rotation=90, ha="center", va="center",
             fontsize=FS + 1)
    sample_label(fig, x0 + w, y0 + h + 0.3885 / fh, sample)


def save_figure(fig, out, stem, dpi):
    for ext in ("pdf", "png"):
        path = out / f"{stem}.{ext}"
        fig.savefig(path, dpi=dpi)
        log(f"wrote {path}")
    plt.close(fig)


def make_figure(sample, samples, results, matrix, act, drv, genes, args, out):
    fig = plt.figure(figsize=(16, 10.5))
    rect_c = [0.318, 0.50, 0.275, 0.255]
    panel_a(fig, [0.045, 0.862, 0.94, 0.125])
    panel_b(fig, [0.062, 0.50, 0.185, 0.255], results, samples, not args.linear_counts, not args.no_break)
    panel_c(fig, rect_c, results, samples, args.low_vaf)
    panel_d(fig, [0.062, 0.105, 0.245, 0.245], act, sample, args.min_sig_frac)
    panel_e(fig, [0.398, 0.075, 0.195, 0.225], [0.398, 0.318, 0.195, 0.058], drv, genes, args.low_vaf)
    panel_f(fig, [0.688, 0.055, 0.297, 0.715], matrix, results, sample, args.low_vaf)
    # the sample's name above panel C, over its legend (panel F writes the name above itself)
    sample_label(fig, rect_c[0] + rect_c[2], 0.818, sample)
    for letter, x, y in (("A", 0.008, 0.992), ("B", 0.008, 0.835), ("C", 0.262, 0.835), ("D", 0.008, 0.425),
                         ("E", 0.335, 0.425), ("F", 0.622, 0.835)):
        fig.text(x, y, letter, fontsize=28, fontweight="bold", ha="left", va="top")
    save_figure(fig, out, f"Fig4_{sample}", args.dpi)


def make_profile_figure(sample, results, matrix, args, out, kind):
    """Extended data in panel F's layout, for one sample. kind = "low": SBS96 profile of the low-VAF SNVs in each
    scenario; kind = "dropped": SBS96 profile of the SNVs removed at each step S1 -> S2 ... S5 -> S6."""
    fw, fh = 7.2, {"low": 9.0, "dropped": 7.75}[kind]             # the rows are equally tall in both figures
    left, right, bottom, top = 1.15, 0.2, 0.65, 0.65              # margins in inches
    fig = plt.figure(figsize=(fw, fh))
    panel_f(fig, [left / fw, bottom / fh, (fw - left - right) / fw, (fh - bottom - top) / fh], matrix, results,
            sample, args.low_vaf, kind=kind)
    save_figure(fig, out, f"Fig4_ExtData_{'lowVAF' if kind == 'low' else 'dropped'}_{sample}", args.dpi)


def export_env_yml(envs, folder):
    """<environment>.yml for each conda environment that was used, written into folder: package versions without
    build strings, and without the machine-specific 'prefix' line. Rebuild with: conda env create -f <file>."""
    if not conda_exe():
        log("WARNING: conda not found, no environment .yml files written")
        return
    for env in dict.fromkeys(e for e in envs if wants_env(e)):
        r = subprocess.run([conda_exe(), "env", "export", "-n", env, "--no-builds"], capture_output=True, text=True)
        if r.returncode or not r.stdout.strip():
            log(f"WARNING: could not export the conda environment '{env}': {r.stderr.strip()[-200:]}")
            continue
        text = "".join(line for line in r.stdout.splitlines(True) if not line.startswith("prefix:"))
        path = folder / f"{env}.yml"
        if not path.exists() or path.read_text() != text:
            path.write_text(text)
        log(f"conda environment '{env}' -> {path}")


# ─────────────────────────────── main ───────────────────────────────

def main():
    args = build_parser().parse_args()

    post, out = Path(args.post_dir), Path(args.out_dir)
    if not post.is_dir():
        sys.exit(f"[fig4] --post-dir {post} is not a folder: give the SomaticBunny RESULTS/POST folder")
    if not Path(args.gene_models).is_file():
        sys.exit(f"[fig4] gene models not found: {args.gene_models} (hnsc_driver_genes_GRCh38.json belongs next to "
                 f"this script, or give its path with --gene-models)")
    work = out / "work"
    for d in (work / "cache", work / "snv_lists"):
        d.mkdir(parents=True, exist_ok=True)
    all_models = json.loads(Path(args.gene_models).read_text())["genes"]
    missing = [g for g in args.genes if g not in all_models]
    if missing:
        sys.exit(f"genes without a model in {args.gene_models}: {missing}")
    models = {g: all_models[g] for g in args.genes}
    samples = args.samples or find_samples(post)
    if not samples:
        sys.exit(f"no sample folders with scenario_1 found in {post}")
    log(f"{len(samples)} samples: {', '.join(samples)}")

    results, changed = {}, False
    for s in samples:
        for n in SCENARIOS:
            results[(s, n)], new = process(post, work, s, n, args.low_vaf, models, args.force)
            changed |= new
    no_vaf =sorted({n for (s, n), r in results.items() if r.get("vaf_n") is None})
    if no_vaf:
        log(f"WARNING: no VAF table for scenario(s) {no_vaf} -> drawn as n/a in panel C and in the extended-data "
            f"figure. "
            f"Create <post>/VAF/<SAMPLE>_scenario_1_VAF.tsv with compute_vaf_s1.sh and rerun.")
    vep = load_vep(results, samples, work, args) if args.annotation == "vep" else None

    matrix_f, act_f = work / "SBS96_matrix.tsv", work / "COSMIC_v3.6_activities.tsv"
    files = [r[k] for r in results.values() for k in ("all_file", "low_file") if r.get(k)]
    names = sorted(Path(f).stem for f in files)
    if not changed and matrix_f.exists() and act_f.exists() and \
            sorted(pd.read_csv(matrix_f, sep="\t", index_col=0, nrows=1).columns) == names:
        matrix, act = pd.read_csv(matrix_f, sep="\t", index_col=0), pd.read_csv(act_f, sep="\t", index_col=0)
        log("SBS96 matrices and signature activities taken from the cache")
    else:
        matrix = run_spmg(work, files, args.genome, args.ref_volume)
        for nme in names:                       # a list whose SNVs were all rejected has no column
            if nme not in matrix.columns:
                matrix[nme] = 0
        matrix = matrix[names]
        matrix.to_csv(matrix_f, sep="\t")
        act = run_spa(work, matrix[[c for c in names if c.endswith("__all")]], args.genome, args.threads)
        act.to_csv(act_f, sep="\t")

    # SNVs dropped at each step S(n) -> S(n+1), and their SBS96 matrix (its own SigProfilerMatrixGenerator run and
    # cache file, so that the matrix and the signature assignment above are not recomputed for it)
    steps, redo = [], False
    for s in samples:
        st, new = dropped_snvs(work, s, changed or args.force)
        steps += st
        redo |= new
    dmatrix_f = work / "SBS96_dropped_matrix.tsv"
    dnames = sorted(f"{r['sample']}__{r['step']}__dropped" for r in steps)
    if not redo and dmatrix_f.exists() and \
            sorted(pd.read_csv(dmatrix_f, sep="\t", index_col=0, nrows=1).columns) == dnames:
        dmatrix = pd.read_csv(dmatrix_f, sep="\t", index_col=0)
        log("SBS96 matrix of the dropped SNVs taken from the cache")
    else:
        dfiles = [r["file"] for r in steps if r["file"]]
        dmatrix = run_spmg(work, dfiles, args.genome, args.ref_volume, sub="spmg_dropped") if dfiles else \
            pd.DataFrame(index=SBS96)
        for nme in dnames:
            if nme not in dmatrix.columns:
                dmatrix[nme] = 0
        dmatrix = dmatrix[dnames]
        dmatrix.to_csv(dmatrix_f, sep="\t")
    pd.DataFrame([[r["sample"], r["step"].replace("to", "->"), r["before"], r["after"], r["dropped"], r["gained"],
                   int(dmatrix[f"{r['sample']}__{r['step']}__dropped"].sum())] for r in steps],
                 columns=["sample", "step", "SNVs_before", "SNVs_after", "dropped_SNVs", "gained_SNVs",
                          "dropped_SNVs_in_SBS96"]).to_csv(out / "Fig4_dropped_counts.tsv", sep="\t", index=False)

    # source tables next to the figures
    pd.DataFrame([[s, f"S{n}", r["n_total"], r["n_snv"], r["n_indel"], r.get("vaf_n"), r.get("n_low"),
                   r.get("n_low_snv"), r.get("vaf_source")] for (s, n), r in results.items()],
                 columns=["sample", "scenario", "mutations", "SNVs", "indels", "with_VAF", "low_VAF",
                          "low_VAF_SNVs", "VAF_source"]).to_csv(out / "Fig4_mutation_counts.tsv", sep="\t", index=False)
    drivers = pd.concat([driver_table(results, s, models, args.low_vaf, vep[s] if vep else None) for s in samples],
                        ignore_index=True)
    drivers.to_csv(out / "Fig4_driver_mutations.tsv", sep="\t", index=False)
    if vep:
        check = pd.concat([annotation_check(s, vep[s], models) for s in samples], ignore_index=True)
        check.to_csv(out / "Fig4_driver_annotation_check.tsv", sep="\t", index=False)
        log(f"panel E annotation check: VEP and the script's own annotation give the same class for "
            f"{int(check['same_class'].sum()):,} of {len(check):,} candidate variants and the same non-silent call "
            f"for {int(check['same_nonsilent_call'].sum()):,} -> Fig4_driver_annotation_check.tsv")
    act.loc[:, act.sum() > 0].to_csv(out / "Fig4_signature_activities.tsv", sep="\t")

    for s in samples:
        make_figure(s, samples, results, matrix, act, drivers[drivers["sample"] == s], list(args.genes), args, out)
        make_profile_figure(s, results, matrix, args, out, "low")
        make_profile_figure(s, results, dmatrix, args, out, "dropped")
    if not args.no_env_yml:
        export_env_yml([args.sigprofiler_env] + ([args.vep_env] if vep else []), Path.cwd())
    log("done")


if __name__ == "__main__":
    main()
