#!/usr/bin/env bash
#######################################################################
# SomaticBunny benchmark: nf-core/sarek 3.8.1 on WES, WITH copy-number and SV calling
#
# Same run as run_sarek_wes.sh plus `cnvkit,manta,ascat` in --tools, so that Sarek runs the SV/CNV
# stage that SomaticBunny runs. It is a SEPARATE benchmark arm, not a replacement:
#   * With manta in --tools, Sarek 3.8.1 passes Manta's candidate indels to Strelka (--indelCandidates,
#     subworkflows/local/bam_variant_calling_somatic_all/main.nf; no parameter turns it off). The Strelka
#     calls, and so the consensus, can differ from the run made without Manta.
#   * ASCAT needs the sex of every sample: the sample sheet must say XX or XY, not NA.
#   * Sarek has no Delly module, so SomaticBunny's WGS Delly step has no counterpart here.
# Records: scripts/collect_provenance.sh sarek <dataset>_svcnv (e.g. wgs_30x_svcnv, wes_svcnv).
#
# SV_CNV_TOOLS (default cnvkit,manta,ascat) selects the added tools, e.g. SV_CNV_TOOLS=cnvkit,manta.
#
# ASCAT on exomes: the ASCAT files that --genome GATK.GRCh38 supplies are made for WGS, and Sarek's
# documentation says they are not suited to WES (docs/usage.md, "How to run ASCAT with whole-exome
# sequencing data?"). Set in paths.env (or the environment) the on-target files made as described there:
#   ASCAT_WES_ALLELES, ASCAT_WES_LOCI           (zip; X.zip must contain X_chr<N>.txt)
#   ASCAT_WES_LOCI_GC, ASCAT_WES_LOCI_RT        (zip; all four are given together)
# To run ASCAT with the WGS files anyway, set ASCAT_WES_USE_WGS_FILES=1 (Sarek prints a warning).
#######################################################################

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BENCH_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"          # this repository
SAMPLESHEET="${1:-./samplesheet.csv}"
shift || true
CLUSTER_CONFIG="${BENCH_DIR}/config/cluster.config"            # scheduler settings, identical for both pipelines
SAREK_RESOURCES="${BENCH_DIR}/config/sarek_resources.config"  # the four memory overrides and the retry count
TRACE_CONFIG="${BENCH_DIR}/config/trace.config"           # trace/report/timeline, same for both pipelines
PATHS_ENV="${PATHS_ENV:-${SCRIPT_DIR}/paths.env}"

# ---- Nextflow environment (benchmark: conda env "env_nf") ----
if [[ -z "${CONDA_SH:-}" ]]; then
    CONDA_SH="$(conda info --base 2>/dev/null)/etc/profile.d/conda.sh"
fi

source "$CONDA_SH" || { echo "ERROR: cannot source conda: $CONDA_SH (set CONDA_SH=...)" >&2; exit 1; }
conda activate "${NF_CONDA_ENV:-env_nf}" || { echo "ERROR: cannot activate conda env ${NF_CONDA_ENV:-env_nf}" >&2; exit 1; }

set -euo pipefail

export NXF_OPTS='-Xms1g -Xmx4g'

# ---- reference paths (exports TMPDIR, as in the original session) ----
[[ -f "$PATHS_ENV" ]] || { echo "ERROR: paths file not found: $PATHS_ENV" >&2; exit 1; }
set -a
# shellcheck disable=SC1090
source "$PATHS_ENV"
set +a
# Every variable the run needs must come from the paths file. A PATHS_ENV left over from another
# pipeline's run, or a truncated file, is reported by name rather than as "unbound variable".
for v in DATABASE_PATH TMPDIR DBSNP_VCF DBSNP_TBI KNOWN_INDELS KNOWN_INDELS_TBI PON_VCF PON_TBI GERMLINE_RESOURCE GERMLINE_RESOURCE_TBI WES_INTERVALS; do
    [[ -n "${!v:-}" ]] || { echo "ERROR: $v is not set by $PATHS_ENV (PATHS_ENV must point at this pipeline's paths.env; unset it to use the default)" >&2; exit 1; }
done
mkdir -p "$TMPDIR" 2>/dev/null || { echo "ERROR: cannot create TMPDIR=${TMPDIR} (edit paths.env)" >&2; exit 1; }

missing=0
for f in "$SAMPLESHEET" "$CLUSTER_CONFIG" "$SAREK_RESOURCES" "$TRACE_CONFIG" \
         "$DBSNP_VCF" "$DBSNP_TBI" "$KNOWN_INDELS" "$KNOWN_INDELS_TBI" \
         "$PON_VCF" "$PON_TBI" "$GERMLINE_RESOURCE" "$GERMLINE_RESOURCE_TBI" \
         "$WES_INTERVALS"; do
    [[ -f "$f" ]] || { echo "ERROR: file not found: $f" >&2; missing=1; }
done
(( missing == 0 )) || exit 1

# ---- added tools, and what they need ----
SV_CNV_TOOLS="${SV_CNV_TOOLS:-cnvkit,manta,ascat}"
for t in ${SV_CNV_TOOLS//,/ }; do
    [[ "$t" == cnvkit || "$t" == manta || "$t" == ascat ]] || { echo "ERROR: SV_CNV_TOOLS may hold only cnvkit, manta, ascat (got: $t)" >&2; exit 1; }
done
ASCAT_ARGS=()
if [[ ",${SV_CNV_TOOLS}," == *,ascat,* ]]; then
    # Sarek stops when any row has sex NA and ascat is requested; report it here, before anything is submitted.
    sex_col=$(head -n1 "$SAMPLESHEET" | tr -d '\r' | tr ',' '\n' | grep -n -x 'sex' | cut -d: -f1 || true)
    [[ -n "$sex_col" ]] || { echo "ERROR: $SAMPLESHEET has no 'sex' column (ASCAT needs XX or XY for every sample)" >&2; exit 1; }
    bad=$(tail -n +2 "$SAMPLESHEET" | tr -d '\r' | awk -F, -v c="$sex_col" 'NF && $c != "XX" && $c != "XY" {print $1 " (" $c ")"}' | sort -u | tr '\n' ' ')
    [[ -z "$bad" ]] || { echo "ERROR: ASCAT needs sex XX or XY for every row of $SAMPLESHEET; not set for: $bad" >&2; exit 1; }
    if [[ -n "${ASCAT_WES_ALLELES:-}${ASCAT_WES_LOCI:-}${ASCAT_WES_LOCI_GC:-}${ASCAT_WES_LOCI_RT:-}" ]]; then
        # All four together: a missing one would be filled with the genome's WGS file.
        for v in ASCAT_WES_ALLELES ASCAT_WES_LOCI ASCAT_WES_LOCI_GC ASCAT_WES_LOCI_RT; do
            [[ -n "${!v:-}" && -f "${!v}" ]] || { echo "ERROR: $v must be set to an existing file (the four ASCAT_WES_* files are given together)" >&2; exit 1; }
        done
        ASCAT_ARGS+=(--ascat_alleles "$ASCAT_WES_ALLELES" --ascat_loci "$ASCAT_WES_LOCI"
                     --ascat_loci_gc "$ASCAT_WES_LOCI_GC" --ascat_loci_rt "$ASCAT_WES_LOCI_RT")
    elif [[ "${ASCAT_WES_USE_WGS_FILES:-0}" != 1 ]]; then
        echo "ERROR: ASCAT on WES needs on-target allele/loci files: set the four ASCAT_WES_* files (see the header)," >&2
        echo "       or ASCAT_WES_USE_WGS_FILES=1 to use the genome's WGS files, or SV_CNV_TOOLS=cnvkit,manta to leave ASCAT out" >&2
        exit 1
    fi
fi

command -v nextflow >/dev/null 2>&1 || { echo "ERROR: nextflow not on PATH" >&2; exit 1; }
nextflow -version 2>&1 | grep -i "version" | head -n1 > nextflow_version.txt || true

# Benchmark runs are made once, from scratch: no -resume, and a launch directory that has not run before.
for a in "$@"; do
    [[ "$a" == -resume* ]] && { echo "ERROR: -resume is not allowed for a benchmark run: restart the dataset from scratch in a fresh launch directory" >&2; exit 1; }
done
[[ -e .nextflow/history ]] && { echo "ERROR: $(pwd) already holds a Nextflow run; use a fresh launch directory" >&2; exit 1; }

nextflow run nf-core/sarek -r 3.8.1 -profile conda \
    --input "$SAMPLESHEET" --step mapping --outdir ./results \
    --aligner bwa-mem2 --genome GATK.GRCh38 \
    --tools "mutect2,strelka,freebayes,muse,${SV_CNV_TOOLS}" \
    -c "$CLUSTER_CONFIG" -c "$SAREK_RESOURCES" -c "$TRACE_CONFIG" \
    --dbsnp "$DBSNP_VCF" \
    --dbsnp_tbi "$DBSNP_TBI" \
    --known_indels "$KNOWN_INDELS" \
    --known_indels_tbi "$KNOWN_INDELS_TBI" \
    --pon "$PON_VCF" \
    --pon_tbi "$PON_TBI" \
    --germline_resource "$GERMLINE_RESOURCE" \
    --germline_resource_tbi "$GERMLINE_RESOURCE_TBI" \
    --wes \
    --intervals "$WES_INTERVALS" \
    --only_paired_variant_calling \
    --snv_consensus_calling \
    --consensus_min_count 2 \
    --normalize_vcfs \
    ${ASCAT_ARGS[@]+"${ASCAT_ARGS[@]}"} \
    "$@"
