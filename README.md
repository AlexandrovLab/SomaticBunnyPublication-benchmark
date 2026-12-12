# SomaticBunny publication benchmark

Everything needed to reproduce the comparison of [SomaticBunny](https://github.com/AlexandrovLab/SomaticBunny)
with [nf-core/sarek](https://nf-co.re/sarek) reported in the SomaticBunny manuscript: the protocol
of both pipelines, the exact release versions, the cluster overlay configurations, the sample
sheets, the downsampling procedure, every run's records (trace, report, timeline, parameters, tool
versions, disk, database hashes), the metric definitions and the code that computes the tables and
figures. The SomaticBunny repository itself holds only the pipeline.

## Versions

| Pipeline | Version | How it is run |
|---|---|---|
| SomaticBunny | tag `v1.0.1` | from a checkout of the tag, its `conda` profile, scheduler settings from `config/cluster.config` |
| nf-core/sarek | release `3.8.1` (`-r 3.8.1`) | directly from nf-core, scheduler settings from `config/cluster.config` and the four justified memory overrides of `config/sarek_resources.config`; nothing of Sarek's configuration tree is copied. 3.8.1 contains the SNV-consensus fix ([nf-core/sarek#2128](https://github.com/nf-core/sarek/pull/2128)) that earlier lab runs patched into 3.8.0 |
| Nextflow | 25.10.2 (`env/env_nf.yml`) | the same environment for both pipelines |

Both pipelines run with `config/trace.config`, which writes the trace with the `cpus` and `memory`
fields, the report and the timeline in the same way.

## Layout

```
config/        cluster.config (scheduler settings, both pipelines); trace.config (run records, both pipelines); sarek_resources.config (Sarek memory overrides)
somaticbunny/  run_somaticbunny_wgs.sh, run_somaticbunny_wes.sh, paths.env, samplesheets/
sarek/         run_sarek_wgs.sh, run_sarek_wes.sh, paths.env, samplesheets/, intervals/ (WGS intervals)
downsampling/  the WGS and WES sample IDs, how each dataset was produced, the records of each downsampling
env/           env_nf.yml
runs/          one directory of records per completed run, runs/<pipeline>/<dataset>/ (runs/README.md)
scripts/       collect_provenance.sh, benchmark_metrics.py, plot_metrics.py, resource_usage.py, pon_flag_counts.py
tables/        metrics.tsv, pon_flag_counts.tsv (generated)
figures/       Fig. 2 (SomaticBunny per process) and Fig. 3 (SomaticBunny vs Sarek), PNG and PDF, and in
               figures/tables/ the values behind them (generated)
figures/       one PNG per metric (generated)
figure4/       make_figure4.py and its helpers: Figure 4, the consensus scenarios S1-S6 (figure4/README.md)
METRICS.md     metric and stage definitions
```

## Datasets

Five TCGA tumor/normal WGS pairs (`downsampling/samples.txt`) at three tumor coverages (30x, 60x,
90x; see `downsampling/README.md` for how they were produced) and five TCGA tumor/normal WES
pairs. Each pipeline is run once per dataset, so eight runs in all: `wgs_30x`, `wgs_60x`,
`wgs_90x`, `wes` for each pipeline. FASTQ paths are not part of this repository; the sample sheets
under `*/samplesheets/` are templates.

## Protocol

Both pipelines, every dataset, the same way:

1. **Cluster.** UCSD TSCC, `platinum` partition, SLURM executor. The head job is an interactive
   session, `srun -N 1 -n 1 -c 64 --mem 900G -t 100:00:00 -p platinum -q hcp-ddp302 -A ddp302 --pty bash`,
   with `NXF_OPTS='-Xms1g -Xmx4g'` (set by the run scripts).
2. **Scheduler settings, identical for both pipelines** (`config/cluster.config`, passed to both):
   SLURM, partition `platinum`, QoS `hcp-ddp302`, account `ddp302`, 100 jobs in the queue at once,
   one submission every 10 s, and a ceiling of 64 CPUs, 900 GB and 240 h for any single job
   (SomaticBunny also receives the ceiling through `--max_cpus/--max_memory/--max_time`).
3. **Resource requests.** Each pipeline uses its own defaults (SomaticBunny `conf/base.config`;
   Sarek `conf/base.config` of release 3.8.1). For Sarek, `config/sarek_resources.config` raises
   four memory requests and the retry count, each justified by the earlier traces (see the file).
   Tasks run on node-local scratch where the pipeline asks for it.
4. **Environments.** Conda, created on first use in each run's launch directory for both pipelines
   (that time is in wall-clock, not in task time).
5. **One launch directory per run**, holding the sample sheet (`sample.csv` for SomaticBunny, any
   name for Sarek) and nothing else before the run. A run is made exactly once, from scratch:
   `-resume` is refused by the run scripts, a directory that already holds a run is refused, and
   the metric script rejects traces with cached tasks. If a run fails, delete its launch directory
   and restart the dataset in a fresh one; note the restart in the commit message of its records.
6. **Launch** from that directory:

   ```bash
   # SomaticBunny (edit somaticbunny/paths.env or point PATHS_ENV at a filled-in copy)
   SOMATICBUNNY_DIR=/path/to/SomaticBunny-v1.0.0 bash /path/to/this/repo/somaticbunny/run_somaticbunny_wgs.sh   # or _wes.sh
   # Sarek (edit sarek/paths.env)
   bash /path/to/this/repo/sarek/run_sarek_wgs.sh /path/to/samplesheet.csv                                        # or _wes.sh
   ```

   Extra arguments are passed to `nextflow run` (`-resume` is refused).
7. **Records.** When the run has finished, from the same launch directory:

   ```bash
   bash /path/to/this/repo/scripts/collect_provenance.sh somaticbunny wgs_30x --db /path/to/SomaticBunny_database
   bash /path/to/this/repo/scripts/collect_provenance.sh sarek wgs_30x
   ```

   writes `runs/<pipeline>/<dataset>/` (command line and duration, trace, report, timeline,
   parameters, Nextflow and tool versions, disk usage, database hash check), to be committed.
   `work/` is deleted only after the disk measurement.

The SomaticBunny runs use `--publish recal_bam` and all optional tools (`--tool ascat,manta,delly,cnvkit`
for WGS; `ascat,manta,cnvkit` for WES, with the capture targets as `--callable_bed`). The Sarek runs
use `--tools mutect2,strelka,freebayes,muse --only_paired_variant_calling --snv_consensus_calling
--consensus_min_count 2 --normalize_vcfs` with `--wes` and the exome BED as `--intervals` for WES,
and the 20 WGS intervals of `sarek/intervals/` for WGS. See the run scripts for every option.

## Metrics and tables

Definitions are in [`METRICS.md`](METRICS.md). "CPU-hours" means CPU time actually used
(`realtime × %cpu`); reserved core-hours (`cpus × realtime`) are reported next to it; both are
computed identically for the two pipelines, overall and per stage (alignment/preprocessing,
SNV/indel calling, SV/CNV analysis, setup), because the workflows are not identical (FreeBayes vs
SAGE, SV/CNV tools only in SomaticBunny, different GRCh38 resource bundles).

```bash
python3 scripts/benchmark_metrics.py \
    --run SomaticBunny_WGS30x=runs/somaticbunny/wgs_30x --run Sarek_WGS30x=runs/sarek/wgs_30x \
    --run SomaticBunny_WES=runs/somaticbunny/wes       --run Sarek_WES=runs/sarek/wes \
    --out tables/metrics.tsv
```

### Figures 2 and 3

`plot_metrics.py` reads the same run records and draws the two figures per process and per sample:

```bash
python3 scripts/plot_metrics.py \
    --samples downsampling/samples.txt --samples WES=downsampling/samples_wes.txt \
    --run SomaticBunny_WES=runs/somaticbunny/wes       --run Sarek_WES=runs/sarek/wes \
    --run SomaticBunny_WGS30x=runs/somaticbunny/wgs_30x --run Sarek_WGS30x=runs/sarek/wgs_30x \
    --run SomaticBunny_WGS60x=runs/somaticbunny/wgs_60x --run Sarek_WGS60x=runs/sarek/wgs_60x \
    --run SomaticBunny_WGS90x=runs/somaticbunny/wgs_90x --run Sarek_WGS90x=runs/sarek/wgs_90x \
    --outdir figures
```

`--samples` takes the patient names as a comma list or a file with one name per line;
`--samples WES=...` sets them for one dataset only (defaults: `downsampling/samples.txt` for WGS,
`downsampling/samples_wes.txt` for WES). Every task is assigned
to a process group (BWA_MEM2, MKDUP, RECAL, CRAM_PROCESSING, QC, MUTECT2, STRELKA2, MuSE2, SAGE,
FREEBAYES, POST; SV/CNV tools are left out) and to a patient by finding the patient names in the
task's command, taken from the run's HTML report (`report*.html`, saved by `collect_provenance.sh`),
and in its Nextflow tag (Sarek tags its tasks). For BWA_MEM2, MKDUP, RECAL and CRAM_PROCESSING the
command also names the sample as `<patient>..._normal` or `<patient>..._tumor`; a task naming
neither, both, or no patient stops the script. Realtime and CPU time are summed per sample (those
four groups) or per tumor/normal pair (all other groups), memory is the largest single task, and
bars are the mean over the five patients with the standard deviation as error bar. Tasks naming no
patient (interval preparation, MULTIQC) are split equally among all patients, tasks naming several
(combined reports) among those. The per-patient values are written to
`figures/tables/per_sample_process_metrics.tsv` (the `tables/` folder inside `--outdir`), and every
value drawn in the figures to `figures/tables/fig2_values.tsv` (each bar: panel, metric, group, bar label, the runs it averages, n,
mean, error and the per-patient values) and `figures/tables/fig3_values.tsv` (each bar and stack segment:
panel, pipeline, dataset, component, value and unit, CPU-h or TB for panel D, and the per-patient
values); change the folder
with `--values-dir` and `--table`.

- `fig2_somaticbunny_resources`: SomaticBunny only, WES and WGS 30x, 60x and 90x. A: BWA_MEM2,
  MKDUP and RECAL with WES normal, WGS normal, WES tumor, and 30x, 60x and 90x tumor bars (the WGS
  normal bar merges the 30x and 40x normals of the three WGS runs: each patient's normal is
  averaged over the runs, then over patients), and QC per dataset; B: MUTECT2, STRELKA2, MuSE2, SAGE and POST per dataset. Rows:
  realtime (min), CPU hours (hr), memory (GB).
- `fig3_somaticbunny_vs_sarek`: WES, WGS 30x, 60x and 90x, SomaticBunny next to Sarek. A, mean
  CPU time per patient; B, the alignment groups stacked; C, the variant-calling groups stacked
  (A = B + C); D, work folder size, one line per dataset from SomaticBunny to Sarek.

Panel D (work folder size, WES in GB and WGS in TB) is drawn when work folder sizes are known.
For each run the script takes, in this order: a size entered by hand (`--work-size
LABEL=SIZE`); a size measured now with `du -s -B1` on the folder given by `--work-dir
LABEL=PATH`; or the `disk_usage.txt` that `collect_provenance.sh` saved in the run's records
(its exact byte count, otherwise its `du -sh` line). So runs collected with
`collect_provenance.sh` need no size input at all; for older runs whose work folders still exist:

```bash
python3 scripts/plot_metrics.py --run ... \
    --work-dir SomaticBunny_WES=/scratch/bench/somaticbunny_wes/work \
    --work-dir Sarek_WES=/scratch/bench/sarek_wes/work \
    --work-dir SomaticBunny_WGS30x=/scratch/bench/somaticbunny_wgs_30x/work \
    ...
    --outdir figures
```

Sizes are in binary units, like `du -sh` (1 TB = 1024 GB, so the numbers match `du`); use
`--size-units decimal` for 1000. The size and where it came from are printed while the script
runs and written to the panel D rows of `fig3_values.tsv`.

Figures are saved as PNG at 900 dpi (`--dpi`) and as vector PDF. Both figures show WES, WGS 30x, 60x and 90x (`--datasets` for Fig. 2, `--fig3-datasets` for
Fig. 3, default `WES,WGS30x,WGS60x,WGS90x` for both); a dataset without runs is left out.

Coverage labels default to 30x/30x, 30x/60x and 40x/90x (normal/tumor, see
`downsampling/README.md`); change them with `--coverage WGS90x=40x/90x`.

`scripts/resource_usage.py runs/somaticbunny/*` lists per-process peak memory, CPU use and
realtime from the run records (used to size SomaticBunny's resource requests).

## Panel-of-normals flag in the SomaticBunny consensus

SomaticBunny's scenario 6 keeps a variant that Mutect2 flagged `panel_of_normals` when two other
callers pass it (the veto, `--pon_veto true`, is off by default). The number of such variants in
each benchmark run, per sample and variant type, is reported with

```bash
python3 scripts/pon_flag_counts.py /path/to/launch_dir/RESULTS/POST --out tables/pon_flag_counts_<dataset>.tsv
```

## Figure 4: consensus scenarios

`figure4/make_figure4.py` draws Figure 4 from the `RESULTS/POST` folder of the SomaticBunny WGS 90x
run: the number of mutations and the tumor VAF distribution in each of the six consensus scenarios
(all samples), and for each sample the COSMIC SBS signatures assigned, the non-silent mutations in
OSCC driver genes and the SBS96 profile per scenario. It also draws two extended-data figures per
sample: the SBS96 profile of the low-VAF SNVs in each scenario and that of the SNVs dropped from
one scenario to the next.

```bash
python figure4/make_figure4.py --post-dir /path/to/POST --out-dir Fig4_output
```

Inputs, the preparation step (VAF table of scenario 1), environments, outputs and methods are in
[`figure4/README.md`](figure4/README.md).

## Datasets and sample sheets

`downsampling/samples.txt` and `downsampling/samples_wes.txt` list the WGS and WES patients;
`downsampling/README.md` states how each WGS dataset was produced with the exact commands and keeps
the `run_info.txt` and `manifest.tsv` of every downsampling under `downsampling/records/`. The sample
sheets used for the runs are committed under `somaticbunny/samplesheets/` and `sarek/samplesheets/`.

## Text for the Methods

SomaticBunny v1.0.1 and nf-core/sarek 3.8.1 were run on the UCSD TSCC cluster (SLURM, platinum
partition) on the same five tumor/normal WGS pairs at 30x, 60x and 90x and on five WES pairs, with
the same Nextflow version (25.10.2), identical scheduler settings (100 queued jobs, one submission
per 10 s, a per-job ceiling of 64 CPUs, 900 GB and 240 h) and conda environments built on first
use. Each pipeline used its own published per-process resource requests. For Sarek, four memory
requests were raised (FreeBayes 24 GB, bwa-mem2 64 GB, BaseRecalibrator 8 GB, CalculateContamination
24 GB, each scaled by the attempt number) and the retry limit was set to 3, because earlier runs
showed the released values insufficient for these data (peak RSS 15, 43, 7.4 and 18 GB). Every run
was executed once from an empty directory, without resumption. CPU time used was computed as the sum
over completed tasks of task runtime x measured CPU utilisation; reserved core-hours as the sum over
all attempts, failed ones included, of allocated CPUs x runtime; wall-clock time as the duration of
the Nextflow run. Failed-attempt counts are reported with both. Processes were assigned to stages
(alignment/preprocessing, SNV/indel calling, SV/CNV analysis, setup) by name.

## Earlier runs

`runs/archive/sarek-3.8.0-lab-config/` holds the records of the Sarek runs made in August 2026 with
a copied and modified Sarek configuration; they are superseded by the runs made with this protocol
and kept only for the record.

## License

Scripts in this repository are released under the BSD 2-Clause License, copyright The Regents of
the University of California. `downsampling/` and the run scripts were moved here from the
SomaticBunny repository. The archived `base.config` is modified from nf-core/sarek (MIT License).
