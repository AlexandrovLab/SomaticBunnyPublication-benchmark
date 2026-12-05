# Figure 4: consensus scenarios S1-S6

`make_figure4.py` draws Figure 4 of the SomaticBunny manuscript and its extended-data figures from
the `RESULTS/POST` folder of a SomaticBunny run: the consensus VCF of each of the six scenarios and
the tumor VAF tables. The figure in the manuscript is made from the SomaticBunny WGS 90x run of the
five tumor/normal pairs in `downsampling/samples.txt`.

One command makes everything, one complete figure per sample:

```bash
python make_figure4.py --post-dir /path/to/POST
```

## What is drawn

| Panel | Content | Data |
|---|---|---|
| A | scenario schematic | - |
| B | number of mutations (SNVs + indels) per scenario; bar = mean, error bar = SD, one dot per sample; log10 axis | all samples |
| C | tumor VAF distribution per scenario, mean ± SD, and the percentage of low-VAF mutations (VAF < 0.1) | all samples, pooled |
| D | COSMIC v3.6 SBS signatures assigned per scenario; signatures COSMIC lists as possible sequencing artefacts are marked | the figure's sample |
| E | non-silent mutations in OSCC driver genes (VEP through vcf2maf), with their tumor VAF | the figure's sample |
| F | SBS96 profile of all SNVs per scenario | the figure's sample |

Extended data, two more figures per sample, in the layout of panel F:

- `Fig4_ExtData_lowVAF_<SAMPLE>`: SBS96 profile of the low-VAF SNVs (VAF < 0.1) in each scenario.
- `Fig4_ExtData_dropped_<SAMPLE>`: SBS96 profile of the SNVs dropped at each step S1 → S2, S2 → S3,
  ... S5 → S6, that is, the SNVs of one scenario that are not in the next one.

## Scenarios

| Scenario | Content | Folder |
|---|---|---|
| S1 | original VCFs from each caller | `scenario_1` |
| S2 | 2+ consensus | `scenario_2` |
| S3 | PASS-filtered VCFs from each caller | `scenario_3` |
| S4 | 2+ consensus with at least one PASS | `scenario_4` |
| S5 | PASS-filtered VCFs followed by 2+ consensus | `scenario_5` |
| S6 | scenario 5 followed by strand-bias, TLOD / SomaticEVS filtering | `scenario_6` |

The scenarios are not strictly nested: S3 keeps PASS calls made by a single caller, which the 2+
consensus of S2 does not have. The dropped-SNV figure draws only what a step removes; the SNVs a
step adds are counted in `Fig4_dropped_counts.tsv` (`gained_SNVs`, non-zero only for S2 → S3).

## Files

| File | Purpose |
|---|---|
| `make_figure4.py` | the figure, the extended-data figures and their source tables |
| `compute_vaf_s1.sh` | VAF table of scenario 1 for one sample (SLURM job) |
| `hnsc_driver_genes_GRCh38.json` | coding exons of the panel E genes, GRCh38, canonical / MANE Select transcripts from Ensembl |
| `sptools.yml`, `alleleCounter.yml` | the two conda environments the figure was made with |

## Input

```
<post>/<SAMPLE>/scenario_<N>/<SAMPLE>_final.vcf        N = 1..6
<post>/VAF/<SAMPLE>_scenario_<N>_VAF.tsv               N = 1, 4, 5, 6
```

The pipeline writes VAF tables for scenarios 4-6 only. Every scenario is a subset of scenario 1, so
one more table per sample, that of scenario 1, covers scenarios 2 and 3 as well: they are looked up
in it. `compute_vaf_s1.sh` makes it in the same way as the pipeline's own step (alleleCounter for
SNVs, read counting with pysam for indels, `VAF.py` of SomaticBunny) and needs the recalibrated
tumor and normal BAMs (`--publish recal_bam`). Without the scenario-1 table, S1-S3 are drawn as
"n/a" in panel C and in the low-VAF figure.

## Steps

```bash
# 1. VAF table of scenario 1, once per sample
export VAF_PY=/path/to/SomaticBunny/VAF.py
POST=/path/to/RESULTS/POST sbatch compute_vaf_s1.sh TCGA-BA-6871_A /path/TCGA-BA-6871_A_tumor_recal.bam /path/TCGA-BA-6871_A_normal_recal.bam

# 2. the figures
python make_figure4.py --post-dir /path/to/RESULTS/POST
```

Step 2 can be started from any shell in which `conda` works. The script restarts itself in the
SigProfiler environment (`--sigprofiler-env`, default `sptools`), runs vcf2maf + VEP for panel E in
a second one (`--vep-env`, default `alleleCounter`) and writes `<environment>.yml` for both into the
folder it is run from. Results are cached in `<out-dir>/work`, so a second run only redraws;
`--force` recomputes everything. `python make_figure4.py --help` lists every option.

## Requirements

```bash
conda env create -f sptools.yml          # numpy, pandas, scipy, matplotlib, SigProfilerMatrixGenerator, SigProfilerAssignment
conda env create -f alleleCounter.yml
```

Installed separately and given in the `SETTINGS` block at the top of the script or on the command
line: vcf2maf (`--vcf2maf`), Ensembl VEP with its offline cache (`--vep-path`, `--vep-data`), the
reference FASTA (`--ref-fasta`) and samtools (`--samtools`); `tabix` must be on the `PATH` of the
VEP environment. The values in the script are those of the TSCC runs. The GRCh38 reference of
SigProfilerMatrixGenerator is downloaded on first use (about 3 GB; `--ref-volume` to keep it
outside the conda environment). `--annotation builtin` draws panel E from the script's own
codon-based annotation and needs neither vcf2maf nor VEP.

## Output

In `--out-dir` (default `Fig4_output`):

| File | Content |
|---|---|
| `Fig4_<SAMPLE>.pdf` / `.png` | the figure, one per sample |
| `Fig4_ExtData_lowVAF_<SAMPLE>.pdf` / `.png` | SBS96 of the low-VAF SNVs, S1-S6 |
| `Fig4_ExtData_dropped_<SAMPLE>.pdf` / `.png` | SBS96 of the SNVs dropped at each step |
| `Fig4_mutation_counts.tsv` | panels B and C: mutations, SNVs, indels, mutations with a VAF, low-VAF mutations |
| `Fig4_signature_activities.tsv` | panel D: SigProfilerAssignment activities |
| `Fig4_driver_mutations.tsv` | panel E: one row per mutation and scenario |
| `Fig4_driver_annotation_check.tsv` | panel E: VEP next to the script's own annotation |
| `Fig4_dropped_counts.tsv` | SNVs before, after, dropped and gained at each step |
| `work/` | cache, SNV lists, SBS96 matrices, SigProfiler output, VEP input and MAFs |

The inputs and the output folder are not part of this repository.

## Methods in short

- **B.** SNVs and indels in each scenario's consensus VCF, one record = one mutation.
- **C.** Tumor VAF of all samples pooled. A mutation has a VAF when both tumor and normal are
  covered at its position; the percentage of low-VAF mutations (VAF < `--low-vaf`, default 0.1) is
  taken over the mutations that have one.
- **D.** SBS96 matrix of all SNVs (SigProfilerMatrixGenerator), fitted to COSMIC v3.6 with
  SigProfilerAssignment `cosmic_fit`. A signature is shown when it is assigned any mutations
  (`--min-sig-frac` to raise this).
- **E.** Only the variants in or next to the coding span of the panel E genes are sent to VEP (union
  of the six scenarios, one small VCF per sample). A mutation is drawn when vcf2maf's
  `Variant_Classification` is non-silent (missense, nonsense, nonstop, translation start site,
  splice site, frameshift, in-frame indel) and its gene is a panel E gene. This is "non-silent
  mutation in a driver gene", not a call that the mutation is a driver. A cell shows the highest
  VAF of the gene's mutations; the bar above counts all of them.
- **F and extended data.** SBS96 counts from SigProfilerMatrixGenerator, drawn as they are: all
  SNVs of the scenario (F), its low-VAF SNVs, and the SNVs of scenario n that are not in scenario
  n+1 (same chromosome, position, REF and ALT).
